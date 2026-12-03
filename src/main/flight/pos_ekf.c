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

#include <math.h>
#include <stdbool.h>
#include <stdint.h>

#include "platform.h"

#ifdef USE_POS_LOOP

#ifndef USE_ALT_LOOP
#error "USE_POS_LOOP needs USE_ALT_LOOP (the vertical channel)"
#endif

#include "build/debug.h"
#include "common/maths.h"
#include "common/utils.h"
#include "drivers/dshot.h"
#include "drivers/time.h"
#include "fc/runtime_config.h"
#include "flight/alt_loop.h"
#include "flight/alt_loop_core.h"
#include "flight/imu.h"
#include "flight/pos_ekf.h"
#include "flight/pos_ekf_link.h"
#include "flight/pos_loop.h"
#include "flight/pos_loop_core.h"
#include "pg/pg.h"
#include "pg/pg_ids.h"

PG_REGISTER_WITH_RESET_TEMPLATE(posEkfConfig_t, posEkfConfig, PG_POS_EKF_CONFIG, 0);

PG_RESET_TEMPLATE(posEkfConfig_t, posEkfConfig,
    .est = POS_EKF_EST_KF,
    .rateHz = 250,
    .accNoise = 10,
    .gyroNoise = 20,
    .accBiasNoise = 10,
    .gyroBiasNoise = 200,
    .accBiasMax = 100,
    .gyroBiasMax = 100,
    .accThrK = 470,
    .accThrKnee = 290,
    .accThrKSigma = 150,
    .fixSigmaMm = 15,
    .fixGate = 5,
    .yawSigma = 50,
    .yawGate = 30,
    .gateVelXy = 8,
    .gateVelZ = 5,
    .gateAcc = 30,
    .dvFixMax = 10,
    .dbFixMax = 20,
    .reanchorMaxMm = 150,
    .reanchorSpreadMm = 50,
    .dragKx = 600, .dragKy = 900,
    .dragOffX = -80, .dragOffY = -85,
    .dragScale = 0,
    .dragRpmRef = 0,
    .dragSigma = 40,
    .dragGate = 5,
    .dragDecim = 5,
    .dragRateMax = 172,
    .dragOn = 1,
    .zuptSigma = 20,
    .zuptDecim = 5,
    .gyroZeroSigma = 100,
    .levelSigma = 20,
);

static posEkfLink_t link;
static bool active;
static float gyroSum[3];
static float accSum[3];
static uint16_t gyroCount, accCount;
static float gyroLast[3], accLast[3];
static timeUs_t lastTaskUs;

static void paramsFromConfig(posEkfParams_t *p)
{
    const posEkfConfig_t *c = posEkfConfig();
    posEkfParamsDefaults(p);
    p->accNoise = c->accNoise * 0.01f;
    p->gyroNoise = c->gyroNoise * 1e-4f;
    p->accBiasNoise = c->accBiasNoise * 0.001f;
    p->gyroBiasNoise = c->gyroBiasNoise * 1e-6f;
    p->accBiasMax = c->accBiasMax * 0.01f;
    p->gyroBiasMax = c->gyroBiasMax * 0.001f;
    p->accThrK = c->accThrK * 0.01f;
    p->accThrKnee = c->accThrKnee * 0.001f;
    p->accThrKSigma = c->accThrKSigma * 0.01f;
    p->fixSigma = c->fixSigmaMm * 0.001f;
    p->fixGate = c->fixGate;
    p->yawSigma = c->yawSigma * 0.001f;
    p->yawGate = DEGREES_TO_RADIANS(c->yawGate);
    // the loops' own timing: the fix timeout is the position loop's (the settle counts and fixOk use it too)
    p->fixTimeout = posLoopConfig()->fixTimeoutMs * 0.001f;
    p->gateVelXy = c->gateVelXy * 0.01f;
    p->gateVelZ = c->gateVelZ * 0.01f;
    p->gateAcc = c->gateAcc * 0.01f;
    p->dvFixMax = c->dvFixMax * 0.01f;
    p->dbFixMax = c->dbFixMax * 0.001f;
    p->reanchorMax = c->reanchorMaxMm * 0.001f;
    p->reanchorSpread = c->reanchorSpreadMm * 0.001f;
    p->dragK[0] = c->dragKx * 0.001f;
    p->dragK[1] = c->dragKy * 0.001f;
    p->dragOff[0] = c->dragOffX * 0.001f;
    p->dragOff[1] = c->dragOffY * 0.001f;
    p->dragScale = c->dragScale;
    if (c->dragRpmRef) {
        p->dragRpmRef = c->dragRpmRef * 100.0f;
    }
    p->dragSigma = c->dragSigma * 0.01f;
    p->dragGate = c->dragGate;
    p->dragDecim = c->dragDecim;
    p->dragRateMax = DEGREES_TO_RADIANS(c->dragRateMax);
    p->dragOn = c->dragOn;
    p->zuptSigma = c->zuptSigma * 0.001f;
    p->zuptDecim = c->zuptDecim;
    p->gyroZeroSigma = c->gyroZeroSigma * 1e-4f;
    p->levelSigma = c->levelSigma * 0.001f;
}

void posEkfSetup(void)
{
    active = posEkfConfig()->est == POS_EKF_EST_EKF;
    if (!active) {
        return;
    }
    posEkfParams_t p;
    paramsFromConfig(&p);
    posEkfLinkInit(&link, &p, altLoopGetCore(), posLoopGetCore());
}

bool posEkfIsActive(void)
{
    return active;
}

uint16_t posEkfRateHz(void)
{
    return constrain(posEkfConfig()->rateHz, 50, 1000);
}

// every PID loop: the filtered gyro
void posEkfGyroSample(const float gyroDps[3])
{
    if (!active) {
        return;
    }
    gyroSum[0] += gyroDps[0];
    gyroSum[1] += gyroDps[1];
    gyroSum[2] += gyroDps[2];
    gyroCount++;
}

// every accelerometer sample (1 kHz): calibrated and aligned, before Betaflight's low-pass; m/s^2 in the sensor frame
void posEkfAccSample(const float accADC[3], uint16_t acc1G)
{
    if (!active) {
        return;
    }
    const float k = ALT_LOOP_GRAVITY / acc1G;
    accSum[0] += accADC[0] * k;
    accSum[1] += accADC[1] * k;
    accSum[2] += accADC[2] * k;
    accCount++;
}

void posEkfTask(timeUs_t currentTimeUs)
{
    if (!active) {
        return;
    }
    const float dt = lastTaskUs ? constrainf(cmpTimeUs(currentTimeUs, lastTaskUs) * 1e-6f, 0.0005f, 0.05f)
                                : 1.0f / posEkfRateHz();
    lastTaskUs = currentTimeUs;
    if (gyroCount) {
        for (int i = 0; i < 3; i++) {
            gyroLast[i] = gyroSum[i] / gyroCount;
            gyroSum[i] = 0.0f;
        }
        gyroCount = 0;
    }
    if (accCount) {
        for (int i = 0; i < 3; i++) {
            accLast[i] = accSum[i] / accCount;
            accSum[i] = 0.0f;
        }
        accCount = 0;
    }
    float rpm = 0.0f;
#ifdef USE_DSHOT_TELEMETRY
    if (isDshotTelemetryActive()) {
        rpm = getDshotRpmAverage();
    }
#endif
    // Betaflight's attitude anchors the EKF's tilt weakly (5 deg, reset at 15 deg): its earth-up in the body, rMat's third
    // row, while the quad is upright (and the attitude established)
    posEkfLinkIn_t in = { .dt = dt, .nowUs = currentTimeUs, .rpm = rpm, .armed = ARMING_FLAG(ARMED), .upValid = isUpright(),
                          .upBody = { rMat[2][0], rMat[2][1], rMat[2][2] } };
    float w[3], f[3];
    posEkfFromBetaflight(gyroLast, accLast, w, f);
    for (int i = 0; i < 3; i++) {
        in.dTheta[i] = w[i] * dt;
        in.dVel[i] = f[i] * dt;
    }
    posEkfLinkStep(&link, &in);

    const posEkf_t *e = &link.ekf;
    DEBUG_SET(DEBUG_POS_EKF, 0, lrintf(e->xy.lastInnov[0] * 1000.0f));
    DEBUG_SET(DEBUG_POS_EKF, 1, lrintf(e->xy.lastInnov[1] * 1000.0f));
    DEBUG_SET(DEBUG_POS_EKF, 2, lrintf(e->z.lastInnov[2] * 1000.0f));
    DEBUG_SET(DEBUG_POS_EKF, 3, lrintf(e->xy.lastNis * 100.0f));
    DEBUG_SET(DEBUG_POS_EKF, 4, lrintf(e->z.lastNis * 100.0f));
    DEBUG_SET(DEBUG_POS_EKF, 5, lrintf(e->dragInnov[0] * 100.0f));
    DEBUG_SET(DEBUG_POS_EKF, 6, lrintf(e->dragInnov[1] * 100.0f));
    DEBUG_SET(DEBUG_POS_EKF, 7, lrintf(RADIANS_TO_DEGREES(posEkfTiltDiff(e, rMat)) * 10.0f));
}

#endif // USE_POS_LOOP
