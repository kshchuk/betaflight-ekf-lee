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
 * Vertical channel on the flight controller (USE_ALT_LOOP), Betaflight side: configuration, the 500 Hz task, the
 * accelerometer tap, the throttle override and the host link (MSP2_ALT_LOOP).
 *
 * MSP2_ALT_LOOP (0x4810, host -> FC, replies with the state). Little endian. Request (empty = read the state only):
 *   u8  version (1)         u8  seq (echoed)        u8 flags: bit0 engage, bit1 land, bit2 quiet (over CRSF: no
 *                                                   reply, the downlink stays with the IMU telemetry)
 *   u8 fix count n (0..2)
 *   i16 zRef mm             i16 vzFf mm/s
 *   n x { i16 z mm, u32 captureUs (FC clock, 0 = unknown), u16 ageMs (at sending, used when captureUs is 0),
 *         u16 sigmaMm (0 = alt_loop_fix_sigma) }
 * Reply (36 bytes):
 *   u8 version, u8 seq, u8 state, u8 flags, u8 failsafe causes, u8 0
 *   u32 FC time us
 *   i16 z mm, i16 vz mm/s, i16 zRef mm, i16 vzSp mm/s
 *   u16 throttle 1e-4, u16 hover 1e-4
 *   i16 accelerometer bias mm/s^2, i16 last innovation mm
 *   u16 fixes fused, u16 fixes rejected
 *   u16 last fix delay ms, u16 mean motor rpm / 10
 *   u8 lift-offs, u8 touchdowns
 */

/*
 * Reserved for the next step, the whole geometric (SE(3)) position loop on board: MSP2_POS_LOOP (0x4811) will carry
 * a full trajectory setpoint (p, v, a, yaw) and time-stamped vision pose fixes. MSP2_ALT_LOOP keeps its version byte
 * so a v2 of this payload can coexist.
 */

#pragma once

#include <stdbool.h>
#include <stdint.h>

#include "common/streambuf.h"
#include "common/time.h"
#include "pg/pg.h"

#define MSP2_ALT_LOOP           0x4810
#define MSP2_POS_LOOP           0x4811  // reserved
#define ALT_LOOP_MSP_VERSION    1
#define ALT_LOOP_REPLY_SIZE     36

typedef struct altLoopConfig_s {
    uint8_t enabled;            // alt_loop_enable: the host may engage it (still needs ANGLE, arming and commands)
    uint16_t accNoise;          // alt_loop_acc_noise: 0.01 m/s^2/sqrt(Hz)
    uint16_t biasNoise;         // alt_loop_bias_noise: 0.001 m/s^2/sqrt(s)
    uint16_t fixSigmaMm;        // alt_loop_fix_sigma
    uint8_t fixGate;            // alt_loop_fix_gate: sigmas
    uint16_t accThrK;           // alt_loop_acc_thr_k: 0.01 m/s^2 the accelerometer reads low per unit throttle
    uint16_t accThrKnee;        // alt_loop_acc_thr_knee: 0.001 throttle
    uint16_t hover;             // alt_loop_hover: 0.001, first guess (learnt in flight)
    uint8_t thrExpo;            // alt_loop_thr_expo: 0.1
    uint8_t kpZ;                // alt_loop_kp_z: 0.1 1/s
    uint8_t kpVz;               // alt_loop_kp_vz: 0.1 1/s
    uint8_t kiVz;               // alt_loop_ki_vz: 0.1 1/s^2
    uint16_t vzMaxUp;           // alt_loop_vz_up: mm/s
    uint16_t vzMaxDown;         // alt_loop_vz_down: mm/s
    uint16_t thrMax;            // alt_loop_thr_max: 0.001
    uint16_t landVz;            // alt_loop_land_vz: mm/s
    uint16_t impactAcc;         // alt_loop_impact: 0.1 m/s^2
    uint16_t cmdTimeoutMs;      // alt_loop_cmd_timeout
    uint16_t fixTimeoutMs;      // alt_loop_fix_timeout
    uint16_t linkDelayMs;       // alt_loop_link_delay: assumed host -> FC delay for fixes sent with an age only
    uint8_t landDisarm;         // alt_loop_land_disarm: 0 never, 1 after a failsafe landing
    // appended (same PG version: a stored config keeps its values, these take their defaults); the first is 16 bit so
    // it starts past the old size's padding byte
    uint16_t ceilingCm;         // alt_loop_ceiling: the room's ceiling above the floor, 0 = unknown
    uint8_t accUp;              // alt_loop_acc_up: 0.1 m/s^2 climb authority (the position loop's too)
} altLoopConfig_t;

PG_DECLARE(altLoopConfig_t, altLoopConfig);

void altLoopInit(void);
void altLoopTask(timeUs_t currentTimeUs);
void altLoopAccSample(const float accADC[3], uint16_t acc1G);
bool altLoopIsActive(void);
float altLoopGetThrottle(void);
int altLoopMspCommand(int16_t cmdMSP, sbuf_t *src, sbuf_t *dst);
bool altLoopTakeQuietReply(void);   // the last MSP2_ALT_LOOP asked for no reply (MSP over CRSF)
struct altLoopCore_s *altLoopGetCore(void);    // the core, for the position loop (USE_POS_LOOP)
