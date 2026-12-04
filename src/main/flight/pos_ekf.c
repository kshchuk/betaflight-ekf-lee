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
#include "scheduler/scheduler.h"

PG_REGISTER_WITH_RESET_TEMPLATE(posEkfConfig_t, posEkfConfig, PG_POS_EKF_CONFIG, 0);

PG_RESET_TEMPLATE(posEkfConfig_t, posEkfConfig,
    .est = POS_EKF_EST_KF,
    .rateHz = 250,
    .s = POS_EKF_SCALED_DEFAULTS,
);

static posEkfLink_t link;
static bool active;
static float gyroSum[3];
static float accSum[3];
static uint16_t gyroCount, accCount;
static float gyroLast[3], accLast[3];
static timeUs_t lastTaskUs;
// what one instruction of the EKF's cost model takes on this board, us (wait states, the gyro cycle's interrupts): learned
// from the calls, so the scheduler is told how long the next call will take (as the RX and OSD tasks do) instead of
// guessing it from the longest one it has seen
static float usPerInstr = 0.010f;

static void paramsFromConfig(posEkfParams_t *p)
{
    posEkfParamsFromScaled(p, &posEkfConfig()->s);
    // the loops' own timing: the fix timeout is the position loop's (the settle counts and fixOk use it too)
    p->fixTimeout = posLoopConfig()->fixTimeoutMs * 0.001f;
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
    const timeUs_t stepStartUs = micros();
    posEkfLinkStep(&link, &in);
    const float tookUs = (float)cmpTimeUs(micros(), stepStartUs);
    usPerInstr += (constrainf(tookUs / (float)link.lastCost, 0.004f, 0.02f) - usPerInstr) * 0.01f;
    schedulerSetNextStateTime(constrain(lrintf(usPerInstr * 1.1f * (float)posEkfLinkNextCost(&link)) + 2, 5, 250));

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
