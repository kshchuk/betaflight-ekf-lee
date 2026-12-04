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
 * The error-state EKF (pos_ekf_core) as the estimator of the vertical channel and the position loop
 * (pos_loop_est = EKF), free of Betaflight state so the host tests (src/test/posloop) run it unchanged.
 *
 * The EKF replaces only the ESTIMATOR. The loops keep their policy (take-off, lift-off, touchdown, guards, brake,
 * floor and ceiling refusals, settle counts, failsafes) and read the same fields as with the Kalman filters: after
 * every EKF step and every fix the link MIRRORS the EKF into alt->est (z, vz, up-bias) and pos->est[0..1] (x, v,
 * (R ba)_i) with their covariances and fix statistics, and the heading into pos->extYaw / yawInit. The filters' own
 * entry points return at once (altLoopEst_t.external).
 *
 * What the loops write into the estimator (the guard trip's climb rate and bias, the lift-off's height and climb-rate
 * correction and variance inflation) is found by comparing the mirror with what the link last wrote into it, and
 * applied to the EKF (posEkfSetVertical, posEkfInflate) before its next step. Nothing in the loops needs to know.
 *
 * Fixes: posLoopCoreFix hands the whole 3D fix to the link; the vertical channel's own pre-checks (guard latch, floor
 * and ceiling refusal, take-off bookkeeping) run first and decide whether z goes along (channel mask). A height-only
 * fix (MSP2_ALT_LOOP) goes the same way through altLoopCoreFix.
 *
 * Sensor axes: Betaflight's sensor frame IS the body FLU frame the EKF wants (x forward, y left, z up, right handed;
 * imu.c integrates the gyro as q <- q (x) (0, w) and builds rMat = R(q), the accelerometer reads +g along z at rest):
 * posEkfFromBetaflight() only scales (deg/s to rad/s) and carries the sign table that would change if that ever
 * stopped being true. The host test proves the convention against imu.c's own update.
 */

#pragma once

#include <stdbool.h>
#include <stdint.h>

#include "flight/alt_loop_core.h"
#include "flight/pos_ekf_core.h"
#include "flight/pos_loop_core.h"

// The firmware's settings of the EKF, scaled integers (pos_ekf_*): the units are in the comments. Parameters not listed
// keep the core's defaults. POS_EKF_SCALED_DEFAULTS is the one list of defaults (the settings' reset values), and a host
// test holds it to posEkfParamsDefaults().
typedef struct posEkfScaled_s {
    uint16_t accNoise;          // 0.01 m/s^2/sqrt(Hz)
    uint16_t gyroNoise;         // 1e-4 rad/s/sqrt(Hz)
    uint16_t accBiasNoise;      // 0.001 m/s^2/sqrt(s)
    uint16_t gyroBiasNoise;     // 1e-6 rad/s/sqrt(s)
    uint16_t accBiasMax;        // 0.01 m/s^2
    uint16_t gyroBiasMax;       // 0.001 rad/s
    uint16_t accThrK;           // 0.01 m/s^2 the accelerometer reads low per unit throttle
    uint16_t accThrKnee;        // 0.001 throttle
    uint16_t accThrKSigma;      // 0.01 m/s^2 per unit throttle
    uint16_t fixSigmaMm;
    uint8_t fixGate;            // sigmas, xy
    uint8_t fixGateZ;           // sigmas, z
    uint16_t yawSigma;          // 0.001 rad
    uint8_t yawGate;            // deg
    uint8_t gateVelXy;          // 0.01 m/s
    uint8_t gateVelZ;           // 0.01 m/s
    uint8_t gateAcc;            // 0.01 m/s^2
    uint8_t dvFixMax;           // 0.01 m/s (0 = no clamp)
    uint8_t dbFixMax;           // 0.001 m/s^2 (0 = no clamp)
    uint16_t reanchorMaxMm;
    uint16_t refusedGateXyMm;   // strict: a refused run never widens the gate past this
    uint16_t refusedGateZMm;
    uint16_t dragKx, dragKy;    // 0.001 1/s
    int16_t dragOffX, dragOffY; // 0.001 m/s^2
    uint8_t dragScale;          // 0 none, 1 f_z / g, 2 rpm / dragRpmRef
    uint16_t dragRpmRef;        // 100 rpm
    uint16_t dragSigma;         // 0.01 m/s^2
    uint8_t dragGate;           // sigmas
    uint16_t dragInnovMax;      // 0.01 m/s^2 (0 = no limit)
    uint16_t dragDvMax;         // 0.001 m/s (0 = no limit)
    uint8_t dragDecim;          // predicts per drag window
    uint8_t dragEvery;          // windows per drag update
    uint16_t dragRateMax;       // deg/s
    uint8_t dragOn;
    uint16_t zuptSigma;         // 0.001 m/s
    uint8_t zuptDecim;
    uint16_t gyroZeroSigma;     // 1e-4 rad/s
    uint16_t levelSigma;        // 0.001 rad
    uint16_t tiltRefEvery;      // predicts per Betaflight tilt anchor
    uint16_t tiltRefSigma;      // 0.001 rad
    uint8_t tiltResetMax;       // deg
} posEkfScaled_t;

#define POS_EKF_SCALED_DEFAULTS { \
    .accNoise = 10, .gyroNoise = 50, .accBiasNoise = 30, .gyroBiasNoise = 200, .accBiasMax = 50, .gyroBiasMax = 100, \
    .accThrK = 470, .accThrKnee = 290, .accThrKSigma = 150, .fixSigmaMm = 15, .fixGate = 5, .fixGateZ = 10, \
    .yawSigma = 50, .yawGate = 30, .gateVelXy = 8, .gateVelZ = 5, .gateAcc = 30, .dvFixMax = 10, .dbFixMax = 20, \
    .reanchorMaxMm = 150, .refusedGateXyMm = 350, .refusedGateZMm = 250, .dragKx = 750, .dragKy = 750, \
    .dragOffX = -80, .dragOffY = -85, .dragScale = 0, .dragRpmRef = 250, .dragSigma = 55, .dragGate = 5, \
    .dragInnovMax = 300, .dragDvMax = 50, .dragDecim = 5, .dragEvery = 2, .dragRateMax = 172, .dragOn = 1, \
    .zuptSigma = 20, .zuptDecim = 5, .gyroZeroSigma = 100, .levelSigma = 20, .tiltRefEvery = 250, .tiltRefSigma = 87, \
    .tiltResetMax = 15 }

// core defaults, then the scaled settings over them
void posEkfParamsFromScaled(posEkfParams_t *p, const posEkfScaled_t *s);

typedef struct posEkfLinkIn_s {
    float dt;               // s since the previous step
    uint32_t nowUs;
    float dTheta[3];        // rad, body FLU: gyro integral over dt
    float dVel[3];          // m/s, body FLU: specific force integral over dt
    float rpm;              // mean motor rpm, 0 = unknown
    bool armed;
    bool upValid;           // upBody is Betaflight's attitude (anchors the EKF's tilt, yaw-free)
    float upBody[3];        // Betaflight's earth-up unit vector in the body FLU frame: rMat's third row
    uint32_t t0Cycles, deadlineCycles;     // the task's start on the cycle counter and its deadline in cycles after it (0: none)
} posEkfLinkIn_t;

typedef struct posEkfLink_s {
    posEkf_t ekf;
    altLoopCore_t *alt;
    posLoopCore_t *pos;
    // what the mirror last held (the loops' writes are the differences)
    struct {
        float zx[3];
        float zP11, zP22;
        uint16_t zRej;
        uint8_t zRun;
    } mir;
    // fixes the vertical channel refused itself (floor, ceiling, guard): added to the EKF channel's counters
    uint16_t zExtraRej;
    uint8_t zExtraRun;
    uint16_t zFusedSeen;
    bool batch;             // inside posLoopCoreFix: the height's pre-check only notes that z may go along
    bool zPass;
    uint16_t fixSeqSeen;    // the EKF's completed fixes counted so far (settle counts)
    uint16_t pGenSeen;      // the EKF's pGen the covariance part of the mirror was last taken at
    uint16_t evGenSeen;     // the EKF's evGen the counters of the mirror were last taken at
    bool evDirty;           // the link changed what they hold (refusals of the vertical channel's own)
    uint8_t pMirDue;        // bits 0..2: the covariance parts (z, x, y) of the mirror still to be taken
    uint8_t yawAge;         // mirror steps since the heading was taken with atan2f (255: take it now)
    float yawPsi, yawC, yawS;   // the mirrored heading and the body x axis it came from
    uint32_t writes;        // loop writes carried into the EKF
    uint32_t lastStepUs;
    uint32_t lastCost;      // the cost model's total of the last step (the EKF's call and the link's own work), instructions
} posEkfLink_t;

// the link's own work per step (inputs, writes, mirror) on a Cortex-M4F, instructions (qemu/bench_link.c)
#define POS_EKF_LINK_COST   440

// Fixes are queued in the EKF (posEkfFixMask copies them; their stages run over the next predicts), so they cost the
// serial task next to nothing; the settle counts follow their completion.
// Takes over the estimator of both loops (alt and pos set up with their init functions, pos may be NULL).
void posEkfLinkInit(posEkfLink_t *l, const posEkfParams_t *p, altLoopCore_t *alt, posLoopCore_t *pos);
// One EKF period: the loops' writes, predict (with the ground and drag updates), mirror.
void posEkfLinkStep(posEkfLink_t *l, const posEkfLinkIn_t *in);
// The same as the loops see it: posEkfLinkInput() is what the step feeds the EKF.
void posEkfLinkInput(const posEkfLink_t *l, const posEkfLinkIn_t *in, posEkfInput_t *u);

// Betaflight sensor axes to body FLU: gyro deg/s -> rad/s, accelerometer m/s^2 (either may be NULL)
void posEkfFromBetaflight(const float gyroDps[3], const float accMs2[3], float w[3], float f[3]);
// angle between the EKF's up vector in the body and Betaflight's rMat (rad): tilt difference
float posEkfTiltDiff(const posEkf_t *e, float rMat[3][3]);
