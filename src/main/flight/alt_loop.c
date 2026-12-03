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

#ifdef USE_ALT_LOOP

#include "build/debug.h"
#include "common/maths.h"
#include "common/utils.h"
#include "drivers/dshot.h"
#include "drivers/time.h"
#include "fc/core.h"
#include "fc/rc_controls.h"
#include "fc/runtime_config.h"
#include "flight/alt_loop.h"
#include "flight/alt_loop_core.h"
#include "flight/failsafe.h"
#include "flight/imu.h"
#include "msp/msp.h"
#include "pg/pg.h"
#include "pg/pg_ids.h"
#include "rx/rx.h"

PG_REGISTER_WITH_RESET_TEMPLATE(altLoopConfig_t, altLoopConfig, PG_ALT_LOOP_CONFIG, 0);

PG_RESET_TEMPLATE(altLoopConfig_t, altLoopConfig,
    .enabled = 1,
    .accNoise = 20,
    .biasNoise = 50,
    .fixSigmaMm = 15,
    .fixGate = 5,
    .accThrK = 720,
    .accThrKnee = 310,
    .hover = 400,
    .thrExpo = 10,
    .kpZ = 20,
    .kpVz = 50,
    .kiVz = 30,
    .vzMaxUp = 600,
    .vzMaxDown = 400,
    .thrMax = 850,
    .landVz = 250,
    .impactAcc = 40,
    .cmdTimeoutMs = 800,
    .fixTimeoutMs = 1500,
    .linkDelayMs = 40,
    .landDisarm = 1,
    .ceilingCm = 0,
    .accUp = 20,
);

static altLoopCore_t core;
static float accSum;
static uint16_t accCount;
static float accLast;
static float throttleOut;
static bool active;
static uint8_t lastSeq;
static bool quietReply;
static timeUs_t lastTaskUs;

static void paramsFromConfig(altLoopParams_t *p)
{
    const altLoopConfig_t *c = altLoopConfig();
    altLoopParamsDefaults(p);
    p->accNoise = c->accNoise * 0.01f;
    p->biasNoise = c->biasNoise * 0.001f;
    p->fixSigma = c->fixSigmaMm * 0.001f;
    p->fixGate = c->fixGate;
    p->accThrK = c->accThrK * 0.01f;
    p->accThrKnee = c->accThrKnee * 0.001f;
    p->hoverInit = c->hover * 0.001f;
    p->thrExpo = c->thrExpo * 0.1f;
    p->kpZ = c->kpZ * 0.1f;
    p->kpVz = c->kpVz * 0.1f;
    p->kiVz = c->kiVz * 0.1f;
    p->vzMaxUp = c->vzMaxUp * 0.001f;
    p->vzMaxDown = c->vzMaxDown * 0.001f;
    p->thrMax = c->thrMax * 0.001f;
    p->landVz = c->landVz * 0.001f;
    p->impactAcc = c->impactAcc * 0.1f;
    p->cmdTimeout = c->cmdTimeoutMs * 0.001f;
    p->fixTimeout = c->fixTimeoutMs * 0.001f;
    p->ceiling = c->ceilingCm * 0.01f;
    if (c->accUp) {
        p->accMaxUp = c->accUp * 0.1f;
    }
}

void altLoopInit(void)
{
    altLoopParams_t p;
    paramsFromConfig(&p);
    altLoopCoreInit(&core, &p);
}

// every accelerometer sample (1 kHz), calibrated and aligned but before Betaflight's low-pass filter
void altLoopAccSample(const float accADC[3], uint16_t acc1G)
{
    const float up = rMat[2][0] * accADC[0] + rMat[2][1] * accADC[1] + rMat[2][2] * accADC[2];
    accSum += up * (ALT_LOOP_GRAVITY / acc1G) - ALT_LOOP_GRAVITY;
    accCount++;
}

struct altLoopCore_s *altLoopGetCore(void)
{
    return &core;
}

bool altLoopIsActive(void)
{
    return active;
}

float altLoopGetThrottle(void)
{
    return throttleOut;
}

void altLoopTask(timeUs_t currentTimeUs)
{
    const float dt = lastTaskUs ? constrainf(cmpTimeUs(currentTimeUs, lastTaskUs) * 1e-6f, 0.0005f, 0.02f) : 0.002f;
    lastTaskUs = currentTimeUs;

    if (accCount) {
        accLast = accSum / accCount;
        accSum = 0.0f;
        accCount = 0;
    }
    float rpm = 0.0f;
#ifdef USE_DSHOT_TELEMETRY
    if (isDshotTelemetryActive()) {
        rpm = getDshotRpmAverage();
    }
#endif
    const altLoopInput_t in = {
        .dt = dt,
        .nowUs = currentTimeUs,
        .accUp = accLast,
        .cosTilt = getCosTiltAngle(),
        .throttleRx = constrainf((rcCommand[THROTTLE] - PWM_RANGE_MIN) / (float)(PWM_RANGE_MAX - PWM_RANGE_MIN), 0.0f, 1.0f),
        .rpm = rpm,
        .armed = ARMING_FLAG(ARMED),
        .modeOk = altLoopConfig()->enabled && FLIGHT_MODE(ANGLE_MODE),
        .rxFailsafe = failsafeIsActive(),
    };
    throttleOut = altLoopCoreUpdate(&core, &in);
    active = altLoopCoreActive(&core);

    if (core.disarmRequest) {
        core.disarmRequest = false;
        if (altLoopConfig()->landDisarm && ARMING_FLAG(ARMED)) {
            disarm(DISARM_REASON_FAILSAFE);
        }
    }

    DEBUG_SET(DEBUG_ALT_LOOP, 0, lrintf(core.est.x[0] * 1000.0f));
    DEBUG_SET(DEBUG_ALT_LOOP, 1, lrintf(core.est.x[1] * 1000.0f));
    DEBUG_SET(DEBUG_ALT_LOOP, 2, lrintf(core.zRef * 1000.0f));
    DEBUG_SET(DEBUG_ALT_LOOP, 3, lrintf(throttleOut * 1000.0f));
    DEBUG_SET(DEBUG_ALT_LOOP, 4, lrintf(core.hover.thr * 1000.0f));
    DEBUG_SET(DEBUG_ALT_LOOP, 5, lrintf(core.est.x[2] * 100.0f));
    DEBUG_SET(DEBUG_ALT_LOOP, 6, core.state * 1000 + core.flags);
    DEBUG_SET(DEBUG_ALT_LOOP, 7, lrintf(core.accCorr * 100.0f));
}

static int16_t clampI16(float v)
{
    return (int16_t)constrainf(lrintf(v), -32768, 32767);
}

static uint16_t clampU16(float v)
{
    return (uint16_t)constrainf(lrintf(v), 0, 65535);
}

bool altLoopTakeQuietReply(void)
{
    const bool q = quietReply;
    quietReply = false;
    return q;
}

int altLoopMspCommand(int16_t cmdMSP, sbuf_t *src, sbuf_t *dst)
{
    if (cmdMSP != MSP2_ALT_LOOP) {
        return MSP_RESULT_CMD_UNKNOWN;
    }
    const timeUs_t now = micros();
    const int len = sbufBytesRemaining(src);
    if (len > 0) {
        if (len < 8 || sbufReadU8(src) != ALT_LOOP_MSP_VERSION) {
            return MSP_RESULT_ERROR;
        }
        lastSeq = sbufReadU8(src);
        const uint8_t flags = sbufReadU8(src);
        quietReply = flags & 0x04;      // over CRSF: no reply (the downlink's slots stay with the IMU telemetry)
        const uint8_t n = sbufReadU8(src);
        const float zRef = (int16_t)sbufReadU16(src) * 0.001f;
        const float vzFf = (int16_t)sbufReadU16(src) * 0.001f;
        if (n > 2 || len != 8 + 10 * n) {
            return MSP_RESULT_ERROR;
        }
        if (altLoopConfig()->enabled) {
            altLoopCoreCommand(&core, flags & 0x01, flags & 0x02, zRef, vzFf, now);
        }
        for (int i = 0; i < n; i++) {
            const float z = (int16_t)sbufReadU16(src) * 0.001f;
            uint32_t captureUs = sbufReadU32(src);
            const uint16_t ageMs = sbufReadU16(src);
            const uint16_t sigmaMm = sbufReadU16(src);
            if (!captureUs) {
                captureUs = now - (ageMs + altLoopConfig()->linkDelayMs) * 1000;
            }
            if (altLoopConfig()->enabled) {
                altLoopCoreFix(&core, z, captureUs, sigmaMm * 0.001f, now);
            }
        }
    }

    sbufWriteU8(dst, ALT_LOOP_MSP_VERSION);
    sbufWriteU8(dst, lastSeq);
    sbufWriteU8(dst, core.state);
    sbufWriteU8(dst, core.flags);
    sbufWriteU8(dst, core.failsafe);
    sbufWriteU8(dst, 0);
    sbufWriteU32(dst, now);
    sbufWriteU16(dst, clampI16(core.est.x[0] * 1000.0f));
    sbufWriteU16(dst, clampI16(core.est.x[1] * 1000.0f));
    sbufWriteU16(dst, clampI16(core.zRef * 1000.0f));
    sbufWriteU16(dst, clampI16(core.vzSp * 1000.0f));
    sbufWriteU16(dst, clampU16(throttleOut * 10000.0f));
    sbufWriteU16(dst, clampU16(core.hover.thr * 10000.0f));
    sbufWriteU16(dst, clampI16(core.est.x[2] * 1000.0f));
    sbufWriteU16(dst, clampI16(core.est.lastInnov * 1000.0f));
    sbufWriteU16(dst, core.est.fused);
    sbufWriteU16(dst, core.est.rejected);
    sbufWriteU16(dst, clampU16(core.est.lastFixDelay * 1000.0f));
    float rpm = 0.0f;
#ifdef USE_DSHOT_TELEMETRY
    if (isDshotTelemetryActive()) {
        rpm = getDshotRpmAverage();
    }
#endif
    sbufWriteU16(dst, clampU16(rpm * 0.1f));
    sbufWriteU8(dst, core.liftoffs & 0xff);
    sbufWriteU8(dst, core.touchdowns & 0xff);
    return MSP_RESULT_ACK;
}

#endif // USE_ALT_LOOP
