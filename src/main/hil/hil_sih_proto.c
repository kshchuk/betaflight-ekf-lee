/*
 * This file is part of Betaflight.
 *
 * Betaflight is free software. You can redistribute this software
 * and/or modify this software under the terms of the GNU General
 * Public License as published by the Free Software Foundation,
 * either version 3 of the License, or (at your option) any later
 * version.
 *
 * Betaflight is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 *
 * See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public
 * License along with this software.
 *
 * If not, see <http://www.gnu.org/licenses/>.
 */

// HIL-SIH MSP v2 payloads: byte layouts in hil_sih_proto.h and HIL_STATE_SPEC.md

#include <string.h>

#include "hil/hil_sih_proto.h"

typedef struct {
    uint8_t *p;
    uint8_t *end;
    bool overflow;
} writer_t;

static void putU8(writer_t *w, uint8_t v)
{
    if (w->p < w->end) {
        *w->p++ = v;
    } else {
        w->overflow = true;
    }
}

static void putU16(writer_t *w, uint16_t v)
{
    putU8(w, v & 0xff);
    putU8(w, v >> 8);
}

static void putU32(writer_t *w, uint32_t v)
{
    putU16(w, v & 0xffff);
    putU16(w, v >> 16);
}

static void putF32(writer_t *w, float f)
{
    uint32_t v;
    memcpy(&v, &f, sizeof(v));
    putU32(w, v);
}

static uint16_t getU16(const uint8_t *p)
{
    return (uint16_t)(p[0] | (p[1] << 8));
}

static float getF32(const uint8_t *p)
{
    const uint32_t v = (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
    float f;
    memcpy(&f, &v, sizeof(f));
    return f;
}

static bool isFiniteBits(float x)
{
    // bit test behind an optimisation barrier: -ffast-math lets the compiler assume floats are finite
    uint32_t u;
    memcpy(&u, &x, sizeof(u));
    __asm__ volatile ("" : "+r" (u));
    return (u & 0x7f800000u) != 0x7f800000u;
}

uint16_t hilSihProtoScale1e4(float x)
{
    // 0..6.5535 in 1e-4 steps, saturating; NaN and negatives give 0 (bit test: the firmware has -ffast-math)
    if (!isFiniteBits(x) || !(x > 0.0f)) {
        return 0;
    }
    const float v = x * 10000.0f + 0.5f;
    return v >= 65535.0f ? 65535 : (uint16_t)v;
}

int hilSihProtoWriteState(uint8_t *buf, int size, const hilSihStateMsg_t *m)
{
    writer_t w = { buf, buf + size, false };
    putU8(&w, HIL_STATE_VERSION);
    putU8(&w, m->flags);
    putU16(&w, m->seq);
    putU32(&w, m->tFcUs);
    putU32(&w, m->tSimUs);
    for (int k = 0; k < 3; k++) {
        putF32(&w, m->pos[k]);
    }
    for (int k = 0; k < 3; k++) {
        putF32(&w, m->vel[k]);
    }
    for (int k = 0; k < 4; k++) {
        putF32(&w, m->q[k]);
    }
    for (int k = 0; k < 3; k++) {
        putF32(&w, m->rate[k]);
    }
    for (int k = 0; k < 3; k++) {
        putF32(&w, m->specificForce[k]);
    }
    for (int k = 0; k < 4; k++) {
        putU16(&w, m->motorCmd[k]);
    }
    for (int k = 0; k < 4; k++) {
        putU16(&w, m->motorOut[k]);
    }
    putU16(&w, m->vbatMv);
    putU16(&w, m->ibatCa);
    putU16(&w, m->vbatRealMv);
    putU16(&w, m->soc);
    putU8(&w, m->faults);
    putU8(&w, (uint8_t)m->coreTempC);
    putU32(&w, m->armingDisableFlags);
    putU16(&w, m->overruns);
    return w.overflow ? -1 : (int)(w.p - buf);
}

int hilSihProtoWriteInfo(uint8_t *buf, int size, const hilSihInfoMsg_t *m)
{
    writer_t w = { buf, buf + size, false };
    putU8(&w, HIL_INFO_VERSION);
    putU8(&w, HIL_STATE_VERSION);
    putU16(&w, m->modelRateHz);
    putU16(&w, m->gyroRateHz);
    putU16(&w, m->streamRateHz);
    putU8(&w, m->motorCount);
    putU8(&w, m->flags);
    putF32(&w, m->mass);
    putF32(&w, m->arm);
    for (int k = 0; k < 3; k++) {
        putF32(&w, m->inertia[k]);
    }
    putF32(&w, m->thrustMax);
    putF32(&w, m->torqueRatio);
    putF32(&w, m->motorTau);
    putF32(&w, m->dragLin);
    putF32(&w, m->dragRot);
    putF32(&w, m->cgHeight);
    putF32(&w, m->kvRpm);
    putF32(&w, m->vRefCell);
    return w.overflow ? -1 : (int)(w.p - buf);
}

static bool allFinite(const float *v, int n)
{
    for (int k = 0; k < n; k++) {
        if (!isFiniteBits(v[k])) {
            return false;
        }
    }
    return true;
}

hilSihCmdStatus_e hilSihProtoParseCmd(const uint8_t *buf, int len, hilSihCmd_t *cmd)
{
    memset(cmd, 0, sizeof(*cmd));
    if (len < 1) {
        return HIL_CMD_ERR_LENGTH;
    }
    cmd->op = buf[0];
    const uint8_t *a = buf + 1;
    const int n = len - 1;

    switch (cmd->op) {
    case HIL_CMD_PING:
        return n == 0 ? HIL_CMD_OK : HIL_CMD_ERR_LENGTH;

    case HIL_CMD_RESET:
        if (n != 25) {
            return HIL_CMD_ERR_LENGTH;
        }
        for (int k = 0; k < 3; k++) {
            cmd->u.reset.pos[k] = getF32(a + 4 * k);
        }
        cmd->u.reset.roll = getF32(a + 12);
        cmd->u.reset.pitch = getF32(a + 16);
        cmd->u.reset.yaw = getF32(a + 20);
        cmd->u.reset.flags = a[24];
        {
            const float check[6] = { cmd->u.reset.pos[0], cmd->u.reset.pos[1], cmd->u.reset.pos[2],
                cmd->u.reset.roll, cmd->u.reset.pitch, cmd->u.reset.yaw };
            if (!allFinite(check, 6)) {
                return HIL_CMD_ERR_ARG;
            }
            for (int k = 0; k < 3; k++) {
                if (check[k] > 1000.0f || check[k] < -1000.0f) {
                    return HIL_CMD_ERR_ARG;
                }
            }
        }
        return HIL_CMD_OK;

    case HIL_CMD_FREEZE:
        if (n != 1) {
            return HIL_CMD_ERR_LENGTH;
        }
        if (a[0] > 1) {
            return HIL_CMD_ERR_ARG;
        }
        cmd->u.freeze.on = a[0] == 1;
        return HIL_CMD_OK;

    case HIL_CMD_GUST:
        if (n != 26) {
            return HIL_CMD_ERR_LENGTH;
        }
        for (int k = 0; k < 3; k++) {
            cmd->u.gust.force[k] = getF32(a + 4 * k);
            cmd->u.gust.torque[k] = getF32(a + 12 + 4 * k);
        }
        cmd->u.gust.durationMs = getU16(a + 24);
        if (!allFinite(cmd->u.gust.force, 3) || !allFinite(cmd->u.gust.torque, 3)) {
            return HIL_CMD_ERR_ARG;
        }
        for (int k = 0; k < 3; k++) {
            // at most ~3 g on a whoop and a torque well above what its motors make
            if (cmd->u.gust.force[k] > 1.0f || cmd->u.gust.force[k] < -1.0f
                || cmd->u.gust.torque[k] > 0.05f || cmd->u.gust.torque[k] < -0.05f) {
                return HIL_CMD_ERR_ARG;
            }
        }
        return HIL_CMD_OK;

    case HIL_CMD_WIND:
        if (n != 12) {
            return HIL_CMD_ERR_LENGTH;
        }
        for (int k = 0; k < 3; k++) {
            cmd->u.wind.wind[k] = getF32(a + 4 * k);
        }
        if (!allFinite(cmd->u.wind.wind, 3)) {
            return HIL_CMD_ERR_ARG;
        }
        for (int k = 0; k < 3; k++) {
            if (cmd->u.wind.wind[k] > 20.0f || cmd->u.wind.wind[k] < -20.0f) {
                return HIL_CMD_ERR_ARG;
            }
        }
        return HIL_CMD_OK;

    case HIL_CMD_MOTOR:
        if (n != 2) {
            return HIL_CMD_ERR_LENGTH;
        }
        cmd->u.motor.mask = a[0];
        cmd->u.motor.thrustPercent = a[1];
        if ((a[0] & 0x0f) == 0 || (a[0] & 0xf0) || a[1] > 100) {
            return HIL_CMD_ERR_ARG;
        }
        return HIL_CMD_OK;

    case HIL_CMD_STREAM:
        if (n != 4) {
            return HIL_CMD_ERR_LENGTH;
        }
        cmd->u.stream.rateHz = getU16(a);
        cmd->u.stream.leaseMs = getU16(a + 2);
        if (cmd->u.stream.rateHz > 1000) {
            return HIL_CMD_ERR_ARG;
        }
        return HIL_CMD_OK;

    case HIL_CMD_BATTERY:
        if (n != 2) {
            return HIL_CMD_ERR_LENGTH;
        }
        cmd->u.battery.soc = getU16(a);
        if (cmd->u.battery.soc > 10000) {
            return HIL_CMD_ERR_ARG;
        }
        return HIL_CMD_OK;

    default:
        return HIL_CMD_ERR_OP;
    }
}
