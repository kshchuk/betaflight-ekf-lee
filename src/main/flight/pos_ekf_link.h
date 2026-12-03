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

// owner-side write-backs, in the section at the end of pos_ekf_core.c: the present state moves by dz, dvz (and the up-bias
// (R ba)_z by dbUp); variance floors for the world velocity error and for the bias error seen along each world axis
void posEkfSetVertical(posEkf_t *e, float dz, float dvz, float dbUp);
void posEkfInflate(posEkf_t *e, const float varV[3], const float varBaWorld[3]);

typedef struct posEkfLinkIn_s {
    float dt;               // s since the previous step
    uint32_t nowUs;
    float dTheta[3];        // rad, body FLU: gyro integral over dt
    float dVel[3];          // m/s, body FLU: specific force integral over dt
    float rpm;              // mean motor rpm, 0 = unknown
    bool armed;
} posEkfLinkIn_t;

typedef struct posEkfLinkFix_s {
    float pos[3];
    float yaw, sigma;
    uint32_t captureUs;
    uint8_t mask;           // POS_EKF_FIX_XY | POS_EKF_FIX_Z
    bool hasYaw;
} posEkfLinkFix_t;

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
    // fixes wait here for the EKF task's next step (a fix costs about as much as a PID period: never inside the serial
    // task); the capture time stays the fix's own
    posEkfLinkFix_t q[4];
    uint8_t qn;
    uint16_t qDropped;      // fixes that found the queue full (the oldest went)
    uint32_t writes;        // loop writes carried into the EKF
    uint32_t lastStepUs;
} posEkfLink_t;

// Fixes are queued and fused by posEkfLinkStep after its predict (at that step's time).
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
