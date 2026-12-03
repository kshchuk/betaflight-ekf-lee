/*
 * This file is part of Betaflight.
 *
 * Betaflight is free software. You can redistribute this software
 * and/or modify this software under the terms of the GNU General
 * Public License as published by the Free Software Foundation,
 * either version 3 of the License, or (at your option) any later
 * version.
 *
 * Betaflight is distributed in the hope that they will be
 * useful, but WITHOUT ANY WARRANTY; without even the implied
 * warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 * See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public
 * License along with this software.
 *
 * If not, see <http://www.gnu.org/licenses/>.
 */

/*
 * On-board geometric position loop (USE_POS_LOOP, needs USE_ALT_LOOP), Betaflight side: configuration, the 500 Hz
 * task, the horizontal accelerometer tap, the attitude hooks (pid.c: rate setpoints in RATE, angle targets in
 * pidLevel in ANGLE) and the host link (MSP2_POS_LOOP). The vertical channel keeps the throttle override, the take-off,
 * landing and failsafes; this loop hands it its thrust while flying.
 *
 * Engaged while: pos_loop_enable, armed, ANGLE (leaving it hands everything back), the vertical channel engaged, the
 * host's engage flag, and no stick deflection above pos_loop_stick_release (a deflection hands roll, pitch and yaw
 * back to the pilot until the host drops engage; the height stays held). Not localised (no xy fix within
 * pos_loop_fix_timeout, or no vision yaw yet) or on the floor: nothing is injected, ANGLE levels it, the vertical
 * channel lands blind after its own timeout. Host link lost: holds the last position while the vertical channel lands.
 *
 * MSP2_POS_LOOP (0x4811, host -> FC). Little endian. Request (empty = read the state only):
 *   u8 version (1)     u8 seq (echoed)     u8 flags     u8 fix count n (0..3)
 *     flags: bit0 engage (this loop and the vertical channel), bit1 land, bit2 quiet (over CRSF: no reply),
 *            bit3 a setpoint follows, bit4 reply wanted (over CRSF: reply even off the pos_loop_reply_div cadence)
 *   setpoint (22 bytes, when bit3), body (IMU) point, vision frame z up:
 *     i16 p[3] mm, i16 v[3] mm/s, i16 a[3] mm/s^2, i16 yaw 1e-4 rad, i16 yaw rate 1e-4 rad/s
 *   n x fix (13 bytes), the body (IMU) point:
 *     i16 x, y, z mm, i16 yaw 1e-4 rad (-32768 = none), u32 captureUs (FC clock, 0 = now - pos_loop_link_delay),
 *     u8 sigma mm (0 = pos_loop_fix_sigma)
 *   Length 4 + 22 (setpoint) + 13 n: a setpoint and two fixes are 52 bytes. One CRSF MSP push (pclink PUSH body
 *   <= 62 bytes: type, dest, origin, status, the 5-byte MSP v2 header) carries up to 53 bytes of payload. The z of the
 *   setpoint and the fixes also go to the vertical channel (as MSP2_ALT_LOOP's zRef, vzFf and fixes would).
 * Reply (48 bytes):
 *   u8 version, u8 seq, u8 mode, u8 flags, u8 vertical state, u8 vertical flags, u8 vertical failsafe causes (bit3 GUARD, bit4 POS),
 *   u8 the vertical guard's trip (altLoopGuard_e)
 *   u32 FC time us
 *   i16 x, y, z mm, i16 vx, vy, vz mm/s (estimates)
 *   i16 yaw 1e-4 rad (vision frame), i16 yaw offset 1e-4 rad
 *   i16 roll, pitch: the attitude error e_R x, y (RATE) or the angle targets (ANGLE), 0.1 deg
 *   i16 yaw rate setpoint 0.1 deg/s
 *   u16 throttle 1e-4, u16 hover 1e-4
 *   i16 accelerometer bias x, y mm/s^2
 *   u16 xy fixes fused, u16 fixes rejected (x and z)
 *   u16 last fix delay ms
 * Over CRSF the reply shares the downlink with the IMU telemetry: by default only every pos_loop_reply_div-th request
 * (or one with bit4) is answered.
 */

#pragma once

#include <stdbool.h>
#include <stdint.h>

#include "common/streambuf.h"
#include "common/time.h"
#include "pg/pg.h"

#define POS_LOOP_MSP_VERSION    1
#define POS_LOOP_REPLY_SIZE     48

typedef struct posLoopConfig_s {
    uint8_t enabled;            // pos_loop_enable
    uint8_t att;                // pos_loop_att: RATE (body rate setpoints from e_R) or ANGLE (angle targets)
    uint8_t kxXy;               // pos_loop_kx_xy: 0.1 1/s^2
    uint8_t kvXy;               // pos_loop_kv_xy: 0.1 1/s
    uint16_t kiXy;              // pos_loop_ki_xy: 0.01
    uint16_t kxZ;               // pos_loop_kx_z: 0.1 1/s^2
    uint8_t kvZ;                // pos_loop_kv_z: 0.1 1/s
    uint16_t kiZ;               // pos_loop_ki_z: 0.01
    uint8_t c1;                 // pos_loop_c1: 0.1 1/s (integrand c1 ex + ev)
    uint16_t iMaxXy;            // pos_loop_i_max_xy: 0.01 (integral state)
    uint16_t iMaxZ;             // pos_loop_i_max_z: 0.01
    uint8_t tiltMax;            // pos_loop_tilt_max: deg
    uint8_t accZMax;            // pos_loop_acc_z_max: 0.1 m/s^2 above and below g
    uint8_t kR;                 // pos_loop_kr: 0.1 1/s (RATE)
    uint16_t rateMax;           // pos_loop_rate_max: deg/s (RATE)
    uint8_t ff;                 // pos_loop_ff: % of the thrust direction's rate fed forward (RATE)
    uint8_t rateLpfHz;          // pos_loop_rate_lpf: Hz, smoothing of the setpoints at the PID rate
    uint8_t kYaw;               // pos_loop_kyaw: 0.1 1/s
    uint8_t yawRateMax;         // pos_loop_yaw_rate_max: deg/s
    uint16_t errMaxMm;          // pos_loop_err_max: horizontal position error limit
    uint16_t vMax;              // pos_loop_v_max: mm/s horizontal setpoint speed limit
    int16_t fenceXMin, fenceXMax, fenceYMin, fenceYMax;  // pos_loop_fence_*: cm, off while x_max <= x_min
    uint16_t fenceZMax;         // pos_loop_fence_z_max: cm, 0 = off
    uint16_t accNoise;          // pos_loop_acc_noise: 0.01 m/s^2/sqrt(Hz)
    uint16_t biasNoise;         // pos_loop_bias_noise: 0.001 m/s^2/sqrt(s)
    uint16_t biasMax;           // pos_loop_bias_max: 0.01 m/s^2
    uint16_t fixSigmaMm;        // pos_loop_fix_sigma
    uint8_t fixGate;            // pos_loop_fix_gate: sigmas
    uint8_t yawGain;            // pos_loop_yaw_gain: % per fix
    uint8_t yawGate;            // pos_loop_yaw_gate: deg
    uint16_t fixTimeoutMs;      // pos_loop_fix_timeout
    uint16_t cmdTimeoutMs;      // pos_loop_cmd_timeout
    uint16_t linkDelayMs;       // pos_loop_link_delay
    uint8_t stickRelease;       // pos_loop_stick_release: %
    uint8_t replyDiv;           // pos_loop_reply_div: over CRSF answer every n-th request (0: only when asked)
} posLoopConfig_t;

PG_DECLARE(posLoopConfig_t, posLoopConfig);

void posLoopInit(void);
void posLoopTask(timeUs_t currentTimeUs);
void posLoopAccSample(const float accADC[3], uint16_t acc1G);
bool posLoopOverridesAxis(int axis);                            // pid.c: this axis' rate setpoint is ours
float posLoopSetpointRate(int axis, float bfSetpoint, float dT); // deg/s, smoothed at the PID rate
float posLoopAngleTarget(int axis);                             // deg, ANGLE; 0 when not ours
int posLoopMspCommand(int16_t cmdMSP, sbuf_t *src, sbuf_t *dst);
bool posLoopTakeQuietReply(void);
struct posLoopCore_s *posLoopGetCore(void);      // the core, for the EKF's link (pos_loop_est = EKF)
