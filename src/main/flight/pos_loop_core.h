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
 * On-board geometric (SE(3)) position loop (USE_POS_LOOP): the algorithms, free of Betaflight state so the host tests
 * (src/test/posloop) run them unchanged. Needs the vertical channel (alt_loop_core): its height estimator, hover thrust
 * model, take-off, landing and failsafes are shared, not duplicated.
 *
 * - Estimator: x and y each run the vertical channel's [p, v, accelerometer bias] filter with its history, so a vision
 *   fix is fused at its capture time; z is the vertical channel's. Heading: Betaflight's attitude plus a vision yaw
 *   offset (complementary filter on the fixes, at their capture time).
 * - Controller: the position part of Lee, Leok, McClamroch, "Geometric tracking control of a quadrotor UAV on SE(3)"
 *   (CDC 2010), ported from FDCL's uav_geometric_control (posLoopLee, see pos_loop_core.c for the MIT notice):
 *   F = -kx ex - kv ev - ki eI + m g e3 + m a_d, f = F . R e3, b3c = F / |F|, b1c from the heading, Rc = [b1c b2c b3c].
 *   The thrust direction is tilt-limited. The moment controller is not ported: Betaflight's own loops fly the attitude,
 *   in one of two ways (posLoopAtt_e):
 *     RATE  (default): body rate setpoints from the attitude error on SO(3), e_R = 1/2 vee(Rc' R - R' Rc), taken
 *           against Rc built with the present heading (same b3c), Omega = -kR e_R (+ feed-forward of b3c's rate); yaw
 *           from the decoupled heading loop (Gamagedara et al., ACC 2019): it never tilts the thrust the wrong way while
 *           a large heading change is still under way.
 *     ANGLE (fallback): b3c as ANGLE-mode roll and pitch targets about the present heading, plus the yaw rate.
 *   f goes to the throttle through the vertical channel's hover-thrust model (FLY only; take-off and landing stay the
 *   vertical channel's).
 *
 * Frames: the host's vision frame, z up (m); body FLU. Betaflight's earth frame is z up with its own heading; the yaw
 * offset turns it into the vision frame. Angles in rad, rates in rad/s (the glue converts).
 */

#pragma once

#include <stdbool.h>
#include <stdint.h>

#include "flight/alt_loop_core.h"

typedef enum {
    POS_ATT_RATE = 0,
    POS_ATT_ANGLE,
} posLoopAtt_e;

typedef enum {
    POS_MODE_OFF = 0,       // not engaged: nothing injected
    POS_MODE_LEVEL,         // engaged, but on the floor, blind or not yet localised: level attitude, no yaw rate
    POS_MODE_TRACK,         // flying the host's setpoint
    POS_MODE_HOLD,          // the host link is lost: hold the last setpoint's position while the vertical channel lands
    POS_MODE_BRAKE,         // the fixes stopped in flight: stop on the IMU's velocity, then hold the learned trim
} posLoopMode_e;

// telemetry flags
#define POS_FLAG_ENGAGED        (1 << 0)
#define POS_FLAG_FIX_OK         (1 << 1)    // an xy fix fused within fixTimeout
#define POS_FLAG_CMD_OK         (1 << 2)
#define POS_FLAG_YAW_OK         (1 << 3)    // the vision yaw offset is known
#define POS_FLAG_RELEASED       (1 << 4)    // the pilot took over with the sticks (latched until the host drops engage)
#define POS_FLAG_TILT_LIMIT     (1 << 5)    // thrust direction or vertical force at a limit
#define POS_FLAG_FENCE          (1 << 6)    // the setpoint was moved into the geofence or slowed to the speed limit
#define POS_FLAG_THRUST         (1 << 7)    // the vertical channel flies this loop's thrust

typedef struct posLoopGains_s {
    float m;                // kg; 1 = everything per unit mass (the firmware)
    float g;
    float kx[3], kv[3], ki[3];
    float c1;               // integrand c1 ex + ev (FDCL)
    float iSat[3];          // integral state saturation (FDCL: 1.8)
    float tiltMax;          // rad, 0 = no limit
    float fzMin, fzMax;     // vertical force bounds (N; m/s^2 per unit mass), 0/0 = none
} posLoopGains_t;

typedef struct posLoopParams_s {
    posLoopGains_t k;
    posLoopAtt_e att;
    float kR;               // 1/s: roll/pitch rate per rad of attitude error (RATE)
    float rateMax;          // rad/s: roll/pitch rate limit (RATE)
    float ffGain;           // b3c rate feed-forward (RATE), 0..1
    float ffTau;            // s: its low-pass
    float kYaw;             // 1/s
    float yawRateMax;       // rad/s
    float exMax;            // m: horizontal position error limit
    float vMax;             // m/s: horizontal setpoint speed limit
    float fence[5];         // xMin, xMax, yMin, yMax, zMax (m); off while xMax <= xMin
    // estimator (horizontal)
    float accNoise, biasNoise, biasMax, fixSigma, fixGate, zuptSigma;
    float yawGain;          // per fix
    float yawGate;          // rad
    // failsafe
    float fixTimeout;       // s without an xy fix: brake, then level
    float brakeTime;        // s after fixTimeout over which the brake's velocity term fades out (the trim stays)
    float brakeVMax;        // m/s: the largest velocity the brake acts on (the blind estimate's is not trusted more)
    uint8_t settleFixes;    // fused fixes after a reset before the estimate is flown
    float blindLand;        // s braking or level in the air (no fixes, or refused ones) before the landing (ALT_FS_POS)
    float cmdTimeout;       // s
    float stickRelease;     // stick deflection (0..1) that hands roll, pitch and yaw back to the pilot
} posLoopParams_t;

typedef struct posLoopSetpoint_s {
    float p[3], v[3], a[3];
    float yaw, yawRate;
} posLoopSetpoint_t;

typedef struct posLoopInput_s {
    float dt;
    uint32_t nowUs;
    float accE[2];          // m/s^2: mean horizontal specific force in Betaflight's earth frame over the period
    float R[3][3];          // Betaflight's attitude: body -> Betaflight earth (z up)
    float stick;            // largest roll, pitch, yaw stick deflection, 0..1
    bool armed;
    bool modeOk;            // ANGLE and enabled
} posLoopInput_t;

typedef struct posLoopInteg_s {
    float e[3];             // FDCL eIX.error
    float prev[3];          // FDCL eIX.integrand (trapezoid)
} posLoopInteg_t;

typedef struct posLoopLeeOut_s {
    float F[3];
    float f;
    float Rc[3][3];         // columns b1c, b2c, b3c
    bool limited;
} posLoopLeeOut_t;

typedef struct posLoopCore_s {
    posLoopParams_t p;
    altLoopParams_t estP;           // horizontal estimator, in the vertical channel's format
    altLoopEst_t est[2];            // x, y
    uint8_t settle[2];              // fixes fused since the axis was last reset
    float yawHist[ALT_LOOP_HIST_LEN];   // Betaflight heading (rad, CCW), alongside est[0]'s history
    float yawOffset;                // vision yaw = Betaflight yaw + offset
    bool yawInit;
    uint32_t lastYawFixUs;
    uint16_t yawFused, yawRejected;
    uint8_t yawRejectRun;
    // host
    posLoopSetpoint_t sp;
    bool cmdSeen, cmdEngage, cmdLand;
    uint32_t cmdRxUs;
    bool released;
    // controller
    posLoopInteg_t integ;
    posLoopSetpoint_t hold;         // HOLD target
    posLoopMode_e mode;
    uint8_t flags;
    float yaw;                      // present heading, vision frame
    float Rv[3][3];                 // present attitude, vision frame
    posLoopLeeOut_t lee;
    float b3cPrev[3];
    float b3cRate[3];               // filtered d(b3c)/dt
    bool b3cValid;
    // outputs
    float rate[3];                  // rad/s body (RATE)
    float angle[2];                 // rad roll, pitch targets (ANGLE)
    float yawRate;                  // rad/s CCW (both)
    float thrust;                   // throttle when POS_FLAG_THRUST
    float eR[3];
    float yawErr;
    float blindTime;                // s braking or level in the air
    // EKF mode (pos_loop_est = EKF, flight/pos_ekf_link.c): est[] mirrors the glue's estimator, the fixes go to extFix
    // (x, y, z and the vision yaw together) and the heading offset follows the estimator's heading extYaw
    void (*extFix)(void *ctx, altLoopCore_t *alt, const float pos[3], bool hasYaw, float yaw, uint32_t captureUs,
                   float sigma, uint32_t nowUs);
    void *extCtx;
    float extYaw;
} posLoopCore_t;

void posLoopParamsDefaults(posLoopParams_t *p);
void posLoopCoreInit(posLoopCore_t *c, const posLoopParams_t *p);

// host command now: engage, land, and a new setpoint (NULL: keep the last one)
void posLoopCoreCommand(posLoopCore_t *c, bool engage, bool land, const posLoopSetpoint_t *sp, uint32_t nowUs);
// the setpoint after the geofence and speed limit (also what the vertical channel is given)
void posLoopLimitSetpoint(const posLoopParams_t *p, posLoopSetpoint_t *sp, uint8_t *flags);
// vision pose fix of the body (IMU) point captured at captureUs (FC clock): x, y here, z to the vertical channel
// (alt NULL: not), yaw when hasYaw. sigma <= 0: defaults.
void posLoopCoreFix(posLoopCore_t *c, altLoopCore_t *alt, const float pos[3], bool hasYaw, float yaw,
                    uint32_t captureUs, float sigma, uint32_t nowUs);
// one control period (the vertical channel's thrust is handed over through altLoopCoreSetExternalThrust)
void posLoopCoreUpdate(posLoopCore_t *c, altLoopCore_t *alt, const posLoopInput_t *in);
bool posLoopCoreActive(const posLoopCore_t *c);

// the ported position controller (FDCL position_control's F, f, Rc), plus the tilt and vertical force limits
void posLoopLee(const posLoopGains_t *k, const float x[3], const float v[3], const float xd[3], const float vd[3],
                const float ad[3], const float b1d[3], float R[3][3], float dt, posLoopInteg_t *I,
                posLoopLeeOut_t *o);
// Rc from a thrust direction and a heading direction (Lee's b1c construction)
void posLoopRc(const float b3c[3], const float b1d[3], float Rc[3][3]);
// e_R = 1/2 vee(Rc' R - R' Rc)
void posLoopAttError(float Rc[3][3], float R[3][3], float eR[3]);
// ANGLE-mode targets: Betaflight roll (right down) and pitch (nose down) that point body z along b3c at heading yaw
void posLoopTiltAngles(const float b3c[3], float yaw, float *roll, float *pitch);
float posLoopWrapPi(float a);
