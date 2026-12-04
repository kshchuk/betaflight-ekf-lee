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
#include <string.h>

#include "platform.h"

#ifdef USE_POS_LOOP

#ifndef USE_ALT_LOOP
#error "USE_POS_LOOP needs USE_ALT_LOOP (the vertical channel)"
#endif

#include "build/debug.h"
#include "common/maths.h"
#include "common/utils.h"
#include "drivers/dshot.h"
#include "drivers/system.h"
#include "drivers/time.h"
#include "fc/runtime_config.h"
#include "flight/alt_loop.h"
#include "flight/alt_loop_core.h"
#include "flight/imu.h"
#include "flight/pos_ekf.h"
#include "flight/pos_ekf_link.h"
#ifdef USE_POS_EKF_PROF
#include "flight/pos_ekf_prof.h"
#endif
#include "flight/pos_loop.h"
#include "flight/pos_loop_core.h"
#include "pg/pg.h"
#include "pg/pg_ids.h"

PG_REGISTER_WITH_RESET_TEMPLATE(posEkfConfig_t, posEkfConfig, PG_POS_EKF_CONFIG, 0);

PG_RESET_TEMPLATE(posEkfConfig_t, posEkfConfig,
    .est = POS_EKF_EST_KF,
    .rateHz = 1000,
    .s = POS_EKF_SCALED_DEFAULTS,
);

// the call's deadline: no work item is started that the model (cycles per instruction in pos_ekf_core.h) says would end later
// than this many us after the task's start; the rest of the work waits for the next call
#ifndef POS_EKF_DEADLINE_US
#define POS_EKF_DEADLINE_US     24
#endif

static posEkfLink_t link;
static bool active;
static float gyroSum[3];
static float accSum[3];
static uint16_t gyroCount, accCount;
static float gyroLast[3], accLast[3];
static timeUs_t lastTaskUs;

#ifdef USE_POS_EKF_PROF
posEkfProfSlot_t posEkfProf[POS_EKF_PROF_N];
uint32_t posEkfProfHist[POS_EKF_PROF_HIST_N];
uint16_t posEkfProfWorstItems;
uint32_t posEkfProfWorstCost;
uint32_t posEkfProfCuts, posEkfProfStale;
uint32_t posEkfProfT0;
bool posEkfProfInItem;

static const char *const profNames[POS_EKF_PROF_N] = {
    [POS_EKF_PROF_TASK] = "TASK", [POS_EKF_PROF_LINK_PRE] = "LINK_PRE", [POS_EKF_PROF_PRED] = "PRED",
    [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_COV1A] = "I_COV1A", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_COV1B] = "I_COV1B",
    [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_COV1C] = "I_COV1C", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_COV2A] = "I_COV2A",
    [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_COV2B] = "I_COV2B", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_PU1] = "I_PU1",
    [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_PU2] = "I_PU2", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_PU3] = "I_PU3", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_CORR] = "I_CORR",
    [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_IMPACT] = "I_IMPACT", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_FLUSH] = "I_FLUSH",
    [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_YAW1] = "I_YAW1", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_YAW2] = "I_YAW2", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_YAW3] = "I_YAW3",
    [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_XYG1] = "I_XYG1", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_XYG2] = "I_XYG2",
    [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_XYG3] = "I_XYG3", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_XYF1] = "I_XYF1",
    [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_XYF2] = "I_XYF2", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_XYF3] = "I_XYF3", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_XYF4] = "I_XYF4",
    [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_Z1] = "I_Z1", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_Z2] = "I_Z2",
    [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_Z3] = "I_Z3", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_TILT1] = "I_TILT1",
    [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_TILT2] = "I_TILT2", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_TILT3] = "I_TILT3",
    [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_DRAG1] = "I_DRAG1", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_DRAG2] = "I_DRAG2",
    [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_DRAG3] = "I_DRAG3", [POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_GROUND] = "I_GROUND",
    [POS_EKF_PROF_BUILDH] = "BUILDH", [POS_EKF_PROF_PHT] = "PHT", [POS_EKF_PROF_FUSE] = "FUSE",
    [POS_EKF_PROF_HISTCORR] = "HISTCORR", [POS_EKF_PROF_COVCLAMP] = "COVCLAMP", [POS_EKF_PROF_CAP] = "CAP",
    [POS_EKF_PROF_FIXQ] = "FIXQ", [POS_EKF_PROF_PFLUSH_EXT] = "PFLUSH_EXT", [POS_EKF_PROF_LINK_POST] = "LINK_POST",
};

const char *posEkfProfName(int slot)
{
    return slot >= 0 && slot < POS_EKF_PROF_N && profNames[slot] ? profNames[slot] : "?";
}

void posEkfProfReset(void)
{
    memset(posEkfProf, 0, sizeof(posEkfProf));
    memset(posEkfProfHist, 0, sizeof(posEkfProfHist));
    posEkfProfWorstItems = 0;
    posEkfProfWorstCost = 0;
}

static EKF_FAST_CODE void profTaskEnd(uint32_t t0, const posEkf_t *e)
{
    const uint32_t now = getCycleCounter();
    posEkfProfAdd(POS_EKF_PROF_LINK_POST, now - posEkfProfT0);
    posEkfProfCuts = e->deadlineCuts;
    posEkfProfStale = e->staleFixes;
    const uint32_t d = now - t0;
    const bool worst = d > posEkfProf[POS_EKF_PROF_TASK].max;
    posEkfProfAdd(POS_EKF_PROF_TASK, d);
    if (worst) {
        posEkfProfWorstItems = e->lastItems;
        posEkfProfWorstCost = e->lastCost;
    }
    static const uint8_t edgeUs[POS_EKF_PROF_HIST_N - 1] = { 20, 30, 40, 50, 75, 100, 150 };
    int b = 0;
    while (b < POS_EKF_PROF_HIST_N - 1 && d >= edgeUs[b] * POS_EKF_PROF_MHZ) {
        b++;
    }
    posEkfProfHist[b]++;
}
#endif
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

EKF_FAST_CODE uint16_t posEkfRateHz(void)
{
    return constrain(posEkfConfig()->rateHz, 50, 1000);
}

// every PID loop: the filtered gyro
EKF_FAST_CODE void posEkfGyroSample(const float gyroDps[3])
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
EKF_FAST_CODE void posEkfAccSample(const float accADC[3], uint16_t acc1G)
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

EKF_FAST_CODE void posEkfTask(timeUs_t currentTimeUs)
{
    if (!active) {
        return;
    }
    const uint32_t taskT0 = getCycleCounter();
#ifdef USE_POS_EKF_PROF
    const uint32_t profT0 = getCycleCounter();
    posEkfProfT0 = profT0;
#endif
    const float dt = lastTaskUs ? constrainf(cmpTimeUs(currentTimeUs, lastTaskUs) * 1e-6f, 0.0005f, 0.05f)
                                : 1.0f / posEkfRateHz();
    lastTaskUs = currentTimeUs;
    if (gyroCount) {
        const float k = 1.0f / gyroCount;
        for (int i = 0; i < 3; i++) {
            gyroLast[i] = gyroSum[i] * k;
            gyroSum[i] = 0.0f;
        }
        gyroCount = 0;
    }
    if (accCount) {
        const float k = 1.0f / accCount;
        for (int i = 0; i < 3; i++) {
            accLast[i] = accSum[i] * k;
            accSum[i] = 0.0f;
        }
        accCount = 0;
    }
    // (the motor rpm only feeds the rpm-scaled drag law, dragScale 2)
    float rpm = 0.0f;
#ifdef USE_DSHOT_TELEMETRY
    if (link.ekf.p.dragScale == 2 && isDshotTelemetryActive()) {
        rpm = getDshotRpmAverage();
    }
#endif
    // Betaflight's attitude anchors the EKF's tilt weakly (5 deg, reset at 15 deg): its earth-up in the body, rMat's third
    // row, while the quad is upright (and the attitude established)
    posEkfLinkIn_t in = { .dt = dt, .nowUs = currentTimeUs, .rpm = rpm, .armed = ARMING_FLAG(ARMED), .upValid = isUpright(),
                          .upBody = { rMat[2][0], rMat[2][1], rMat[2][2] }, .t0Cycles = taskT0,
                          .deadlineCycles = POS_EKF_DEADLINE_US * (SystemCoreClock / 1000000) };
    float w[3], f[3];
    posEkfFromBetaflight(gyroLast, accLast, w, f);
    for (int i = 0; i < 3; i++) {
        in.dTheta[i] = w[i] * dt;
        in.dVel[i] = f[i] * dt;
    }
    posEkfLinkStep(&link, &in);

    const posEkf_t *e = &link.ekf;
    if (debugMode == DEBUG_POS_EKF) {       // (the debug values cost an acosf: only when they are looked at)
        DEBUG_SET(DEBUG_POS_EKF, 0, lrintf(e->xy.lastInnov[0] * 1000.0f));
        DEBUG_SET(DEBUG_POS_EKF, 1, lrintf(e->xy.lastInnov[1] * 1000.0f));
        DEBUG_SET(DEBUG_POS_EKF, 2, lrintf(e->z.lastInnov[2] * 1000.0f));
        DEBUG_SET(DEBUG_POS_EKF, 3, lrintf(e->xy.lastNis * 100.0f));
        DEBUG_SET(DEBUG_POS_EKF, 4, lrintf(e->z.lastNis * 100.0f));
        DEBUG_SET(DEBUG_POS_EKF, 5, lrintf(e->dragInnov[0] * 100.0f));
        DEBUG_SET(DEBUG_POS_EKF, 6, lrintf(e->dragInnov[1] * 100.0f));
        DEBUG_SET(DEBUG_POS_EKF, 7, lrintf(RADIANS_TO_DEGREES(posEkfTiltDiff(e, rMat)) * 10.0f));
    }
#ifdef USE_POS_EKF_PROF
    profTaskEnd(profT0, e);
#endif
}

#endif // USE_POS_LOOP
