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
 * On-board error-state EKF for the position loop (USE_POS_LOOP): one 15-state filter in place of the per-axis
 * [p, v, bias] Kalman filters of alt_loop_core.c. Pure C, float only, no Betaflight includes, no allocation.
 *
 * Frames: W is the host's vision frame (z up, metres, gravity [0, 0, -9.80665]); body B is FLU (x forward, y left,
 * z up), the glue converts Betaflight's sensor axes. q is the unit quaternion body -> W (Hamilton, w first),
 * R = R(q). The heading is psi = atan2(R[1][0], R[0][0]), the body x axis seen from above (as pos_loop_core's yaw).
 * The accelerometer reads the specific force f = R^T (a - g_W): a level hover reads [0, 0, +9.8].
 *
 * Nominal state: p[3], v[3], q[4], ba[3] (accelerometer bias, body, m/s^2), bg[3] (gyro bias, body, rad/s).
 * Error state dx (15) = [dp, dv, dth, dba, dbg], truth = estimate "plus" error: R_true = Exp(dth) R_hat (dth is a
 * WORLD-frame rotation, so dth_z is the heading error, dth_x/dth_y the tilt errors), b_true = b_hat + db.
 *
 * Model per step (dTheta, dVel are the gyro and accelerometer integrals over dt, body frame):
 *   w dt = dTheta - bg dt;  f = dVel / dt - ba + accThrK max(0, u - knee) e3;  q1 = q (x) Exp(w dt);
 *   a = Ravg f + g_W with Ravg = (R(q) + R(q1)) / 2 (second-order in the rotation);
 *   p += v dt + a dt^2 / 2;  v += a dt.
 *   dv'  = dv - dt [Ravg f]x dth - dt Ravg dba
 *   dth' = dth - dt Ravg dbg
 *   dp'  = dp + dt (dv + dv') / 2          (consistent with the a dt^2 / 2 term of the nominal step; the spec's
 *                                           dp' = dp + dt dv drops dt^2 [Rf]x/2 terms, a 0.2 % effect at 4 ms)
 *   dba' = dba, dbg' = dbg
 * Vision fixes are fused at their capture time through the delayed-state Jacobian
 *   dp(tc) = dp - D dv - D^2/2 c,  c = [Rf]x dth + R dba,  dth(tc) = dth + D R dbg   (D = delay)
 * (the sign of the dbg term is + : the spec's "-D R_row_z" for the yaw row has the wrong sign, see the tests), and
 * the stored past is corrected with the same map afterwards.
 *
 * Differences from the written spec, each covered by a test in src/test/posekf/test_pos_ekf.c:
 *   - yaw measurement row: dpsi = dth_z - b_z (b_x dth_x + b_y dth_y) / (b_x^2 + b_y^2), b = R e1 (exact first
 *     order for a tilted body; the spec's e_dth_z holds for a level one); the dbg part is + D times that row of R.
 *   - the delay adds the process noise of the delay window to the position fix noise: accNoise^2 D^3 / 3 per axis
 *     (fixDelayNoise = 1; 0 gives the spec's plain R).
 *   - the on-ground gravity measurement includes the accelerometer bias (h = g R[2][i] + ba_i), so a tilt error and
 *     a bias are not mixed up: after the alignment they stay correlated and the drag update in flight corrects both.
 *   - corrections injected by the decimated updates (drag, zero velocity, ground alignment) are carried into the
 *     stored past too (lazily: a quadratic in the entry's age, flushed every POS_EKF_HIST_FLUSH steps).
 * Cost (counted in the .c), G473 @ 170 MHz: see the comment at the top of pos_ekf_core.c.
 */

#pragma once

#include <stdbool.h>
#include <stdint.h>

#define POS_EKF_N               15
#define POS_EKF_HIST_LEN        128     // power of two: 512 ms at 250 Hz (make it 256 at 500 Hz)
#define POS_EKF_HIST_FLUSH      16      // predicts between flushes of the lazy history correction

#define POS_EKF_FIX_XY          1
#define POS_EKF_FIX_Z           2
#define POS_EKF_FIX_YAW         4

typedef struct posEkfParams_s {
    float accNoise;             // m/s^2/sqrt(Hz)
    float gyroNoise;            // rad/s/sqrt(Hz)
    float accBiasNoise;         // m/s^2/sqrt(s)
    float gyroBiasNoise;        // rad/s/sqrt(s)
    float accBiasMax;           // m/s^2
    float gyroBiasMax;          // rad/s
    float accThrK;              // the accelerometer reads low along body z by accThrK per unit throttle ...
    float accThrKnee;           // ... above the knee
    float accThrKSigma;         // its uncertainty: the z bias moves with the slow throttle
    float fixSigma;             // m, default vision position noise
    float fixGate;              // sigmas
    float fixDelayNoise;        // 1: add accNoise^2 D^3 / 3 to the noise of a delayed position fix
    float yawSigma;             // rad
    float yawGate;              // rad, hard gate on the heading innovation
    float fixTimeout;           // s
    float gateVelXy, gateVelZ;  // m/s: strict-mode error budget growth
    float gateAcc;              // m/s^2
    float dvFixMax;             // m/s, strict: |dv| of one fix (0: no clamp)
    float dbFixMax;             // m/s^2, strict: |dba| of one fix (0: no clamp)
    float reanchorMax;          // m
    float reanchorSpread;       // m
    float dragK[2];             // 1/s: body x, y specific force = -dragK * body velocity
    float dragOff[2];           // m/s^2
    uint8_t dragScale;          // 0: dragK as it is, 1: dragK f_z / g, 2: dragK rpm / dragRpmRef (1 while rpm == 0)
    float dragRpmRef;           // rpm
    float dragSigma;            // m/s^2 (at the decimated averaging)
    float dragGate;             // sigmas
    float dragInnovMax;         // m/s^2: a drag innovation beyond this is refused whatever the sigmas say (0: off)
    float dragDvMax;            // m/s: |dv_x|, |dv_y| one drag update may apply (0: no clamp); |dba| by dbFixMax
    uint8_t dragDecim;          // predicts per drag update
    float dragRateMax;          // rad/s: no drag update while turning faster
    bool dragOn;
    float zuptSigma;            // m/s
    uint8_t zuptDecim;
    float gyroZeroSigma;        // rad/s
    float levelSigma;           // rad
    float initSigmaP, initSigmaV, initSigmaTilt, initSigmaYaw, initSigmaBa, initSigmaBg;
} posEkfParams_t;

typedef struct posEkfInput_s {
    float dt;                   // s
    uint32_t nowUs;             // FC clock at the end of the step
    float dTheta[3];            // rad, body: gyro integral over dt
    float dVel[3];              // m/s, body: accelerometer (specific force) integral over dt
    float throttle;             // mixer throttle 0..1
    float rpm;                  // mean motor rpm, 0 = unknown
    bool onGround;              // landed or disarmed: zero-velocity updates
    bool airborne;              // FLY / LAND: drag updates
    bool strict;                // XY channel: in flight with a settled estimate, conservative fix policy
    bool strictZ;               // the same for the Z channel
} posEkfInput_t;

typedef struct posEkfChan_s {
    bool initialised;
    uint16_t fused, rejected;
    uint8_t rejectRun;
    float runMin[3], runMax[3]; // the refused innovations of the run, per axis
    float gapAtRun;
    uint32_t lastFixUs, lastFixCapUs, lastRxUs;
    float lastInnov[3];
    float lastFixDelay;
    float lastNis;
} posEkfChan_t;

typedef struct posEkf_s {
    posEkfParams_t p;
    float pos[3], vel[3], q[4], ba[3], bg[3];
    float P[POS_EKF_N][POS_EKF_N];
    float R[3][3];              // body -> W, cached from q

    // history of the nominal position and heading (the state after each predict)
    uint32_t histUs[POS_EKF_HIST_LEN];
    float histP[POS_EKF_HIST_LEN][3];
    float histPsi[POS_EKF_HIST_LEN];
    uint16_t histHead, histCount;
    // lazy correction of the older entries: poly[k] = a0 + a1 s + a2 s^2 with s = age before histRefUs
    uint16_t histNew;           // entries stored since the last flush (their corrections are applied eagerly)
    bool histDirty;             // histPoly holds a pending correction
    uint32_t histRefUs;
    float histPoly[3][3];       // [coefficient][axis]
    float histPolyPsi;

    uint32_t lastUs;
    float rfMean[3];            // mean (~50 ms) of R f, the world-frame specific force (for the delayed Jacobian)
    float thrSlow, offPrev;
    bool strict, strictZ;       // of the last predict

    // decimation accumulators of the drag / ground updates
    uint8_t accMode, accCount;
    float accDt, accOff, accThrMax, accRpm;
    float accDVel[3], accDTheta[3];

    posEkfChan_t xy, z;
    bool yawInit;
    uint16_t yawFused, yawRejected;
    uint8_t yawRejectRun;
    uint32_t lastYawFixUs;
    float lastYawInnov;
    uint16_t dragFused, dragRejected;
    float dragInnov[2], dragNis;
    bool tiltInit;
    uint16_t staleFixes;
    uint8_t lastFixFlags;       // the bitmask the last posEkfFix returned
    uint32_t steps;
} posEkf_t;

void posEkfParamsDefaults(posEkfParams_t *p);
void posEkfInit(posEkf_t *e, const posEkfParams_t *p);
void posEkfSetQuat(posEkf_t *e, const float q[4]);              // attitude from the host's AHRS (tilt prior only)
void posEkfPredict(posEkf_t *e, const posEkfInput_t *in);       // propagate, then drag/zupt/ground updates
uint8_t posEkfFix(posEkf_t *e, const float pos[3], bool hasYaw, float yaw, uint32_t captureUs, float sigma,
                  uint32_t nowUs);                              // bitmask fused (1 xy, 2 z, 4 yaw); chanMask 3
// the same for the channels in chanMask (1 xy, 2 z) only: a masked-out channel keeps its counters and lastRxUs
uint8_t posEkfFixMask(posEkf_t *e, const float pos[3], uint8_t chanMask, bool hasYaw, float yaw,
                      uint32_t captureUs, float sigma, uint32_t nowUs);
float posEkfYaw(const posEkf_t *e);                             // heading psi, W
void posEkfRotation(const posEkf_t *e, float R[3][3]);          // body -> W
float posEkfBiasUp(const posEkf_t *e);                          // (R ba)_z: the vertical KF's "bias" equivalent
void posEkfResetXY(posEkf_t *e, const float pxy[2]);            // owner-side resets (e.g. a new origin)
void posEkfZeroHorizontalVelocity(posEkf_t *e);                 // brake / re-entry semantics
