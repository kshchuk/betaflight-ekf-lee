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
#include "common/axis.h"
#include "common/maths.h"
#include "common/utils.h"
#include "drivers/time.h"
#include "fc/rc_controls.h"
#include "fc/runtime_config.h"
#include "flight/alt_loop.h"
#include "flight/alt_loop_core.h"
#include "flight/imu.h"
#include "flight/pos_loop.h"
#include "flight/pos_loop_core.h"
#include "msp/msp.h"
#include "pg/pg.h"
#include "pg/pg_ids.h"

PG_REGISTER_WITH_RESET_TEMPLATE(posLoopConfig_t, posLoopConfig, PG_POS_LOOP_CONFIG, 0);

PG_RESET_TEMPLATE(posLoopConfig_t, posLoopConfig,
    .enabled = 1,
    .att = POS_ATT_RATE,
    .kxXy = 40,
    .kvXy = 25,
    .kiXy = 75,
    .kxZ = 100,
    .kvZ = 50,
    .kiZ = 300,
    .c1 = 20,
    .iMaxXy = 100,
    .iMaxZ = 100,
    .tiltMax = 25,
    .accZMax = 40,
    .kR = 50,
    .rateMax = 200,
    .ff = 0,
    .rateLpfHz = 60,
    .kYaw = 20,
    .yawRateMax = 30,
    .errMaxMm = 1000,
    .vMax = 1000,
    .fenceXMin = 0, .fenceXMax = 0, .fenceYMin = 0, .fenceYMax = 0,
    .fenceZMax = 0,
    .accNoise = 20,
    .biasNoise = 50,
    .biasMax = 100,
    .fixSigmaMm = 15,
    .fixGate = 5,
    .yawGain = 10,
    .yawGate = 30,
    .fixTimeoutMs = 700,
    .cmdTimeoutMs = 800,
    .linkDelayMs = 40,
    .stickRelease = 15,
    .replyDiv = 8,
);

static posLoopCore_t core;
static float accSum[2];
static uint16_t accCount;
static float accLast[2];
static timeUs_t lastTaskUs;
static uint8_t lastSeq;
static uint16_t requests;
static bool quietReply;
static float rateFilt[3];
static bool rateFiltOn[3];

static void paramsFromConfig(posLoopParams_t *p)
{
    const posLoopConfig_t *c = posLoopConfig();
    posLoopParamsDefaults(p);
    posLoopGains_t *k = &p->k;
    k->kx[0] = k->kx[1] = c->kxXy * 0.1f;
    k->kv[0] = k->kv[1] = c->kvXy * 0.1f;
    k->ki[0] = k->ki[1] = c->kiXy * 0.01f;
    k->kx[2] = c->kxZ * 0.1f;
    k->kv[2] = c->kvZ * 0.1f;
    k->ki[2] = c->kiZ * 0.01f;
    k->c1 = c->c1 * 0.1f;
    k->iSat[0] = k->iSat[1] = c->iMaxXy * 0.01f;
    k->iSat[2] = c->iMaxZ * 0.01f;
    k->tiltMax = DEGREES_TO_RADIANS(c->tiltMax);
    k->fzMin = ALT_LOOP_GRAVITY - c->accZMax * 0.1f;
    k->fzMax = ALT_LOOP_GRAVITY + c->accZMax * 0.1f;
    p->att = c->att ? POS_ATT_ANGLE : POS_ATT_RATE;
    p->kR = c->kR * 0.1f;
    p->rateMax = DEGREES_TO_RADIANS(c->rateMax);
    p->ffGain = c->ff * 0.01f;
    p->kYaw = c->kYaw * 0.1f;
    p->yawRateMax = DEGREES_TO_RADIANS(c->yawRateMax);
    p->exMax = c->errMaxMm * 0.001f;
    p->vMax = c->vMax * 0.001f;
    p->fence[0] = c->fenceXMin * 0.01f;
    p->fence[1] = c->fenceXMax * 0.01f;
    p->fence[2] = c->fenceYMin * 0.01f;
    p->fence[3] = c->fenceYMax * 0.01f;
    p->fence[4] = c->fenceZMax * 0.01f;
    p->accNoise = c->accNoise * 0.01f;
    p->biasNoise = c->biasNoise * 0.001f;
    p->biasMax = c->biasMax * 0.01f;
    p->fixSigma = c->fixSigmaMm * 0.001f;
    p->fixGate = c->fixGate;
    p->yawGain = c->yawGain * 0.01f;
    p->yawGate = DEGREES_TO_RADIANS(c->yawGate);
    p->fixTimeout = c->fixTimeoutMs * 0.001f;
    p->cmdTimeout = c->cmdTimeoutMs * 0.001f;
    p->stickRelease = c->stickRelease * 0.01f;
}

void posLoopInit(void)
{
    posLoopParams_t p;
    paramsFromConfig(&p);
    posLoopCoreInit(&core, &p);
}

// every accelerometer sample (1 kHz), calibrated and aligned, before Betaflight's low-pass: earth-frame horizontal
void posLoopAccSample(const float accADC[3], uint16_t acc1G)
{
    const float k = ALT_LOOP_GRAVITY / acc1G;
    for (int i = 0; i < 2; i++) {
        accSum[i] += (rMat[i][0] * accADC[0] + rMat[i][1] * accADC[1] + rMat[i][2] * accADC[2]) * k;
    }
    accCount++;
}

struct posLoopCore_s *posLoopGetCore(void)
{
    return &core;
}

void posLoopTask(timeUs_t currentTimeUs)
{
    const float dt = lastTaskUs ? constrainf(cmpTimeUs(currentTimeUs, lastTaskUs) * 1e-6f, 0.0005f, 0.02f) : 0.002f;
    lastTaskUs = currentTimeUs;
    if (accCount) {
        accLast[0] = accSum[0] / accCount;
        accLast[1] = accSum[1] / accCount;
        accSum[0] = accSum[1] = 0.0f;
        accCount = 0;
    }
    float stick = 0.0f;
    for (int axis = FD_ROLL; axis <= FD_YAW; axis++) {
        stick = MAX(stick, fabsf(rcCommand[axis]) / 500.0f);
    }
    posLoopInput_t in = {
        .dt = dt,
        .nowUs = currentTimeUs,
        .accE = { accLast[0], accLast[1] },
        .stick = stick,
        .armed = ARMING_FLAG(ARMED),
        .modeOk = posLoopConfig()->enabled && FLIGHT_MODE(ANGLE_MODE),
    };
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            in.R[i][j] = rMat[i][j];
        }
    }
    posLoopCoreUpdate(&core, altLoopGetCore(), &in);

    const bool angle = core.p.att == POS_ATT_ANGLE;
    DEBUG_SET(DEBUG_POS_LOOP, 0, lrintf(core.est[0].x[0] * 1000.0f));
    DEBUG_SET(DEBUG_POS_LOOP, 1, lrintf(core.est[1].x[0] * 1000.0f));
    DEBUG_SET(DEBUG_POS_LOOP, 2, lrintf((core.mode == POS_MODE_HOLD ? core.hold.p[0] : core.sp.p[0]) * 1000.0f));
    DEBUG_SET(DEBUG_POS_LOOP, 3, lrintf((core.mode == POS_MODE_HOLD ? core.hold.p[1] : core.sp.p[1]) * 1000.0f));
    DEBUG_SET(DEBUG_POS_LOOP, 4, lrintf(RADIANS_TO_DEGREES(angle ? core.angle[0] : core.rate[0]) * 10.0f));
    DEBUG_SET(DEBUG_POS_LOOP, 5, lrintf(RADIANS_TO_DEGREES(angle ? core.angle[1] : core.rate[1]) * 10.0f));
    DEBUG_SET(DEBUG_POS_LOOP, 6, lrintf(RADIANS_TO_DEGREES(core.yawErr) * 10.0f));
    DEBUG_SET(DEBUG_POS_LOOP, 7, core.mode * 1000 + core.flags);
}

bool posLoopOverridesAxis(int axis)
{
    const bool on = posLoopCoreActive(&core) && (core.p.att == POS_ATT_RATE || axis == FD_YAW);
    if (!on && axis >= 0 && axis < 3) {
        rateFiltOn[axis] = false;
    }
    return on;
}

float posLoopSetpointRate(int axis, float bfSetpoint, float dT)
{
    const float target = RADIANS_TO_DEGREES(axis == FD_YAW ? core.yawRate : core.rate[axis]);
    if (!rateFiltOn[axis]) {
        rateFilt[axis] = bfSetpoint;    // from Betaflight's own setpoint: no step at the hand-over
        rateFiltOn[axis] = true;
    }
    // the loop's 500 Hz steps smoothed at the PID rate (Betaflight's rate P and I-term relax see a smooth setpoint)
    const float rc = 1.0f / (2.0f * M_PIf * MAX(posLoopConfig()->rateLpfHz, 1));
    rateFilt[axis] += (target - rateFilt[axis]) * dT / (rc + dT);
    return rateFilt[axis];
}

float posLoopAngleTarget(int axis)
{
    if (!posLoopCoreActive(&core) || core.p.att != POS_ATT_ANGLE || axis > FD_PITCH) {
        return 0.0f;
    }
    return RADIANS_TO_DEGREES(core.angle[axis]);
}

static int16_t clampI16(float v)
{
    return (int16_t)constrainf(lrintf(v), -32768, 32767);
}

static uint16_t clampU16(float v)
{
    return (uint16_t)constrainf(lrintf(v), 0, 65535);
}

bool posLoopTakeQuietReply(void)
{
    const bool q = quietReply;
    quietReply = false;
    return q;
}

int posLoopMspCommand(int16_t cmdMSP, sbuf_t *src, sbuf_t *dst)
{
    if (cmdMSP != MSP2_POS_LOOP) {
        return MSP_RESULT_CMD_UNKNOWN;
    }
    const timeUs_t now = micros();
    const int len = sbufBytesRemaining(src);
    altLoopCore_t *alt = altLoopGetCore();
    if (len > 0) {
        if (len < 4 || sbufReadU8(src) != POS_LOOP_MSP_VERSION) {
            return MSP_RESULT_ERROR;
        }
        lastSeq = sbufReadU8(src);
        const uint8_t flags = sbufReadU8(src);
        const uint8_t n = sbufReadU8(src);
        const bool hasSp = flags & 0x08;
        if (n > 3 || len != 4 + (hasSp ? 22 : 0) + 13 * n) {
            return MSP_RESULT_ERROR;
        }
        // over CRSF the downlink belongs to the IMU telemetry: answer every reply_div-th request or when asked
        const uint8_t div = posLoopConfig()->replyDiv;
        requests++;
        quietReply = (flags & 0x04) || (!(flags & 0x10) && (div == 0 || requests % div));
        const bool enabled = posLoopConfig()->enabled;
        const bool engage = flags & 0x01, land = flags & 0x02;
        if (hasSp) {
            posLoopSetpoint_t sp;
            for (int i = 0; i < 3; i++) {
                sp.p[i] = (int16_t)sbufReadU16(src) * 0.001f;
            }
            for (int i = 0; i < 3; i++) {
                sp.v[i] = (int16_t)sbufReadU16(src) * 0.001f;
            }
            for (int i = 0; i < 3; i++) {
                sp.a[i] = (int16_t)sbufReadU16(src) * 0.001f;
            }
            sp.yaw = (int16_t)sbufReadU16(src) * 1e-4f;
            sp.yawRate = (int16_t)sbufReadU16(src) * 1e-4f;
            if (enabled) {
                posLoopCoreCommand(&core, engage, land, &sp, now);
                if (altLoopConfig()->enabled) {
                    // the vertical channel gets the (fenced) height setpoint
                    altLoopCoreCommand(alt, engage, land, core.sp.p[2], core.sp.v[2], now);
                }
            }
        } else if (enabled) {
            posLoopCoreCommand(&core, engage, land, NULL, now);
            if (!engage && altLoopConfig()->enabled) {
                // the host streams engage 0 without a setpoint while it is not flying: the vertical channel must see
                // it let go too, or the latch of the last disengage refuses the next engage
                altLoopCoreCommand(alt, false, land, alt->cmdZRef, 0.0f, now);
            }
        }
        for (int i = 0; i < n; i++) {
            float pos[3];
            for (int j = 0; j < 3; j++) {
                pos[j] = (int16_t)sbufReadU16(src) * 0.001f;
            }
            const int16_t yawRaw = (int16_t)sbufReadU16(src);
            uint32_t captureUs = sbufReadU32(src);
            const uint8_t sigmaMm = sbufReadU8(src);
            if (!captureUs) {
                captureUs = now - posLoopConfig()->linkDelayMs * 1000;
            }
            if (enabled) {
                posLoopCoreFix(&core, altLoopConfig()->enabled ? alt : NULL, pos, yawRaw != -32768, yawRaw * 1e-4f,
                               captureUs, sigmaMm * 0.001f, now);
            }
        }
    }

    const bool angle = core.p.att == POS_ATT_ANGLE;
    sbufWriteU8(dst, POS_LOOP_MSP_VERSION);
    sbufWriteU8(dst, lastSeq);
    sbufWriteU8(dst, core.mode);
    sbufWriteU8(dst, core.flags);
    sbufWriteU8(dst, alt->state);
    sbufWriteU8(dst, alt->flags);
    sbufWriteU8(dst, alt->failsafe);
    sbufWriteU8(dst, alt->guard);
    sbufWriteU32(dst, now);
    sbufWriteU16(dst, clampI16(core.est[0].x[0] * 1000.0f));
    sbufWriteU16(dst, clampI16(core.est[1].x[0] * 1000.0f));
    sbufWriteU16(dst, clampI16(alt->est.x[0] * 1000.0f));
    sbufWriteU16(dst, clampI16(core.est[0].x[1] * 1000.0f));
    sbufWriteU16(dst, clampI16(core.est[1].x[1] * 1000.0f));
    sbufWriteU16(dst, clampI16(alt->est.x[1] * 1000.0f));
    sbufWriteU16(dst, clampI16(core.yaw * 1e4f));
    sbufWriteU16(dst, clampI16(core.yawOffset * 1e4f));
    sbufWriteU16(dst, clampI16(RADIANS_TO_DEGREES(angle ? core.angle[0] : core.eR[0]) * 10.0f));
    sbufWriteU16(dst, clampI16(RADIANS_TO_DEGREES(angle ? core.angle[1] : core.eR[1]) * 10.0f));
    sbufWriteU16(dst, clampI16(RADIANS_TO_DEGREES(core.yawRate) * 10.0f));
    sbufWriteU16(dst, clampU16(altLoopGetThrottle() * 10000.0f));
    sbufWriteU16(dst, clampU16(alt->hover.thr * 10000.0f));
    sbufWriteU16(dst, clampI16(core.est[0].x[2] * 1000.0f));
    sbufWriteU16(dst, clampI16(core.est[1].x[2] * 1000.0f));
    sbufWriteU16(dst, core.est[0].fused);
    sbufWriteU16(dst, core.est[0].rejected + alt->est.rejected);    // x and z
    sbufWriteU16(dst, clampU16(core.est[0].lastFixDelay * 1000.0f));
    return MSP_RESULT_ACK;
}

#endif // USE_POS_LOOP
