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
 * posLoopLee, posLoopRc and posLoopAttError are ported from FDCL's uav_geometric_control
 * (https://github.com/fdcl-gwu/uav_geometric_control, commit f5fcb51, cpp/src/fdcl_control.cpp position_control() and
 * attitude_control(), cpp/include/fdcl/integral_utils.hpp), under the MIT license:
 *
 *   Copyright (c) 2020 Flight Dynamics and Control Lab
 *
 *   Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
 *   documentation files (the "Software"), to deal in the Software without restriction, including without limitation
 *   the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and
 *   to permit persons to whom the Software is furnished to do so, subject to the following conditions:
 *
 *   The above copyright notice and this permission notice shall be included in all copies or substantial portions of
 *   the Software.
 *
 *   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO
 *   THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *   AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF
 *   CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS
 *   IN THE SOFTWARE.
 *
 * Changes from FDCL: C, float, z-up world and FLU body (FDCL: NED, FRD; D = diag(1, -1, -1) maps one to the other),
 * per-axis integral gain and saturation, tilt and vertical force limits after the force law, no derivatives of Rc
 * (Betaflight's attitude and rate loops replace FDCL's moment controller), a guard for b3c parallel to b1d.
 */

#include <math.h>
#include <string.h>

#include "pos_loop_core.h"

#define G                   ALT_LOOP_GRAVITY
#define HIST_MASK           (ALT_LOOP_HIST_LEN - 1)
#define YAW_REJECT_RESET    8
#define POS_REJECT_RESET    8           // alt_loop_core's REJECT_RUN_RESET: the next fix resets the axis
#define POS_REJECT_LEVEL    3           // consecutive gated fixes on an axis: the estimate is not trusted, level
#define DEG                 0.017453293f

static float sq(float x) { return x * x; }
static float clampf(float x, float lo, float hi) { return x < lo ? lo : (x > hi ? hi : x); }
static float maxf(float a, float b) { return a > b ? a : b; }
static float minf(float a, float b) { return a < b ? a : b; }
static float dot3(const float a[3], const float b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static void cross3(const float a[3], const float b[3], float o[3])
{
    o[0] = a[1] * b[2] - a[2] * b[1];
    o[1] = a[2] * b[0] - a[0] * b[2];
    o[2] = a[0] * b[1] - a[1] * b[0];
}
static float norm3(const float a[3]) { return sqrtf(dot3(a, a)); }
static void col(float M[3][3], int j, float o[3]) { o[0] = M[0][j]; o[1] = M[1][j]; o[2] = M[2][j]; }

float posLoopWrapPi(float a)
{
    while (a > (float)M_PI) {
        a -= 2.0f * (float)M_PI;
    }
    while (a < -(float)M_PI) {
        a += 2.0f * (float)M_PI;
    }
    return a;
}

void posLoopParamsDefaults(posLoopParams_t *p)
{
    memset(p, 0, sizeof(*p));
    posLoopGains_t *k = &p->k;
    k->m = 1.0f;
    k->g = G;
    k->kx[0] = k->kx[1] = 4.0f;     // softer than the Mac's outer loop (5, 3.5): on-board fixes hold 3 cm, not 8 (SITL sweep)
    k->kv[0] = k->kv[1] = 2.5f;
    k->ki[0] = k->ki[1] = 0.75f;    // with c1 2: 1.5 /s^2 on the position error's integral, as the Mac's ki_xy
    k->kx[2] = 10.0f;               // the vertical channel's cascade: kpVz kpZ, kpVz, kiVz (c1 = kpZ)
    k->kv[2] = 5.0f;
    k->ki[2] = 3.0f;
    k->c1 = 2.0f;
    k->iSat[0] = k->iSat[1] = 1.0f;
    k->iSat[2] = 1.0f;
    k->tiltMax = 25.0f * DEG;
    k->fzMin = G - 4.0f;
    k->fzMax = G + 4.0f;
    p->att = POS_ATT_RATE;
    p->kR = 5.0f;
    p->rateMax = 200.0f * DEG;
    p->ffGain = 0.0f;
    p->ffTau = 0.03f;
    p->kYaw = 2.0f;
    p->yawRateMax = 30.0f * DEG;
    p->exMax = 1.0f;
    p->vMax = 1.0f;
    p->accNoise = 0.2f;
    p->biasNoise = 0.05f;
    p->biasMax = 1.0f;           // as the vertical channel's: a VIO scale error must not limit-cycle through it
    p->fixSigma = 0.015f;
    p->fixGate = 5.0f;
    p->zuptSigma = 0.02f;
    p->yawGain = 0.1f;
    p->yawGate = 30.0f * DEG;
    p->fixTimeout = 0.7f;           // a stalled host (0.2-0.4 s) plus a lost frame rides through on the IMU
    // then stop on the IMU's velocity and keep the tilt the integral learned: levelled at once (ANGLE on Betaflight's
    // own attitude, whose few degrees of error the integral had flown out) the quad drifted on for 4-6 s and hit the
    // walls after every loss of the fixes (the first real flights, 20261203_015608_fly)
    p->brakeTime = 1.0f;
    p->brakeVMax = 0.5f;
    p->settleFixes = 4;
    // braking or level in the air this long (the fixes gone, or refused): land. The brake's trim held the 20261203
    // flights for seconds while they drifted sideways
    p->blindLand = 2.5f;
    p->cmdTimeout = 0.8f;
    p->stickRelease = 0.15f;
}

void posLoopCoreInit(posLoopCore_t *c, const posLoopParams_t *p)
{
    memset(c, 0, sizeof(*c));
    c->p = *p;
    altLoopParamsDefaults(&c->estP);
    c->estP.accNoise = p->accNoise;
    c->estP.biasNoise = p->biasNoise;
    c->estP.biasMax = p->biasMax;
    c->estP.fixSigma = p->fixSigma;
    c->estP.fixGate = p->fixGate;
    c->estP.zuptSigma = p->zuptSigma;
    c->estP.accThrK = 0.0f;         // no throttle-dependent offset across the body
    c->estP.accThrKSigma = 0.0f;
    c->estP.gateVel = 0.08f;        // horizontally a few degrees of attitude error are unmodelled acceleration
    c->estP.gateAcc = 0.5f;
    c->estP.reanchorMax = 0.2f;
    for (int i = 0; i < 2; i++) {
        altLoopEstInit(&c->est[i], &c->estP, 0.0f);
    }
    c->mode = POS_MODE_OFF;
}

/* ------------------------------------------------------------ FDCL port */

void posLoopRc(const float b3c[3], const float b1d[3], float Rc[3][3])
{
    // FDCL: A2 = -hat(b1d) b3c = b3c x b1d, b2c = A2 / |A2|, b1c = hat(b2c) b3c
    float b2c[3], b1c[3];
    cross3(b3c, b1d, b2c);
    float n = norm3(b2c);
    if (n < 1e-6f) {
        // heading along the thrust (never within the tilt limit): any heading will do
        const float alt[3] = { 1.0f, 0.0f, 0.0f };
        const float alt2[3] = { 0.0f, 1.0f, 0.0f };
        cross3(b3c, fabsf(b3c[0]) < 0.9f ? alt : alt2, b2c);
        n = norm3(b2c);
    }
    for (int i = 0; i < 3; i++) {
        b2c[i] /= n;
    }
    cross3(b2c, b3c, b1c);
    for (int i = 0; i < 3; i++) {
        Rc[i][0] = b1c[i];
        Rc[i][1] = b2c[i];
        Rc[i][2] = b3c[i];
    }
}

void posLoopAttError(float Rc[3][3], float R[3][3], float eR[3])
{
    // FDCL attitude_control(): eR = 1/2 vee(Rd' R - R' Rd); vee(S) = (S32, S13, S21)
    float M[3][3];
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            M[i][j] = Rc[0][i] * R[0][j] + Rc[1][i] * R[1][j] + Rc[2][i] * R[2][j];
        }
    }
    eR[0] = 0.5f * (M[2][1] - M[1][2]);
    eR[1] = 0.5f * (M[0][2] - M[2][0]);
    eR[2] = 0.5f * (M[1][0] - M[0][1]);
}

// limits, then f = F . b3 and Rc
static void leeFinish(const posLoopGains_t *k, const float b1d[3], float R[3][3], posLoopLeeOut_t *o)
{
    float *F = o->F;
    o->limited = false;
    if (k->fzMax > k->fzMin) {
        const float fz = clampf(F[2], k->m * k->fzMin, k->m * k->fzMax);
        o->limited = fz != F[2];
        F[2] = fz;
    }
    if (k->tiltMax > 0.0f) {
        const float h = sqrtf(sq(F[0]) + sq(F[1]));
        const float hMax = maxf(F[2], 0.0f) * tanf(k->tiltMax);
        if (h > hMax) {
            const float s = h > 1e-9f ? hMax / h : 0.0f;
            F[0] *= s;
            F[1] *= s;
            o->limited = true;
        }
    }
    float b3[3], b3c[3];
    col(R, 2, b3);
    o->f = dot3(F, b3);
    const float n = norm3(F);
    for (int i = 0; i < 3; i++) {
        b3c[i] = n > 1e-9f ? F[i] / n : (i == 2 ? 1.0f : 0.0f);
    }
    posLoopRc(b3c, b1d, o->Rc);
}

void posLoopLee(const posLoopGains_t *k, const float x[3], const float v[3], const float xd[3], const float vd[3],
                const float ad[3], const float b1d[3], float R[3][3], float dt, posLoopInteg_t *I,
                posLoopLeeOut_t *o)
{
    for (int i = 0; i < 3; i++) {
        const float ex = x[i] - xd[i];          // eq (11)
        const float ev = v[i] - vd[i];          // eq (12)
        // eq (13), FDCL's trapezoid integral, then its saturation
        const float integrand = k->c1 * ex + ev;
        I->e[i] += (I->prev[i] + integrand) * dt * 0.5f;
        I->prev[i] = integrand;
        I->e[i] = clampf(I->e[i], -k->iSat[i], k->iSat[i]);
        // eq (14): F = -A (z up)
        o->F[i] = -k->kx[i] * ex - k->kv[i] * ev - k->ki[i] * I->e[i] + k->m * ad[i];
    }
    o->F[2] += k->m * k->g;
    leeFinish(k, b1d, R, o);
}

void posLoopTiltAngles(const float b3c[3], float yaw, float *roll, float *pitch)
{
    // R e3 = Rz(yaw) Ry(pitch) Rx(roll) e3 = Rz(yaw) (sin(pitch) cos(roll), -sin(roll), cos(pitch) cos(roll))
    const float cy = cosf(yaw), sy = sinf(yaw);
    const float bx = cy * b3c[0] + sy * b3c[1];
    const float by = -sy * b3c[0] + cy * b3c[1];
    const float bz = b3c[2];
    *pitch = atan2f(bx, bz);
    *roll = atan2f(-by, sqrtf(sq(bx) + sq(bz)));
}

/* ------------------------------------------------------------ host side */

void posLoopLimitSetpoint(const posLoopParams_t *p, posLoopSetpoint_t *sp, uint8_t *flags)
{
    bool hit = false;
    if (p->fence[1] > p->fence[0] && p->fence[3] > p->fence[2]) {
        for (int i = 0; i < 2; i++) {
            const float lo = p->fence[2 * i], hi = p->fence[2 * i + 1];
            if (sp->p[i] < lo || sp->p[i] > hi) {
                sp->p[i] = clampf(sp->p[i], lo, hi);
                sp->v[i] = sp->a[i] = 0.0f;
                hit = true;
            }
        }
    }
    if (p->fence[4] > 0.0f && sp->p[2] > p->fence[4]) {
        sp->p[2] = p->fence[4];
        sp->v[2] = sp->a[2] = 0.0f;
        hit = true;
    }
    const float vh = sqrtf(sq(sp->v[0]) + sq(sp->v[1]));
    if (p->vMax > 0.0f && vh > p->vMax) {
        sp->v[0] *= p->vMax / vh;
        sp->v[1] *= p->vMax / vh;
        hit = true;
    }
    if (hit && flags) {
        *flags |= POS_FLAG_FENCE;
    }
}

void posLoopCoreCommand(posLoopCore_t *c, bool engage, bool land, const posLoopSetpoint_t *sp, uint32_t nowUs)
{
    c->cmdEngage = engage;
    c->cmdLand = land;
    if (!engage) {
        c->released = false;        // the host let go: the next engage starts afresh
    }
    if (sp) {
        c->sp = *sp;
        c->sp.yaw = posLoopWrapPi(c->sp.yaw);
        uint8_t f = 0;
        posLoopLimitSetpoint(&c->p, &c->sp, &f);
        c->flags = (c->flags & ~POS_FLAG_FENCE) | f;
        c->cmdRxUs = nowUs;
        c->cmdSeen = true;
    }
}

// newest entry of est[0]'s history at or before t (the yaw history shares it)
static int histFind(const altLoopEst_t *e, uint32_t t)
{
    for (int i = 0; i < e->count; i++) {
        const int k = (e->head - i) & HIST_MASK;
        if ((int32_t)(e->histUs[k] - t) <= 0) {
            return k;
        }
    }
    return -1;
}

void posLoopCoreFix(posLoopCore_t *c, altLoopCore_t *alt, const float pos[3], bool hasYaw, float yaw,
                    uint32_t captureUs, float sigma, uint32_t nowUs)
{
    const posLoopParams_t *p = &c->p;
    if (c->extFix) {
        c->extFix(c->extCtx, alt, pos, hasYaw, yaw, captureUs, sigma, nowUs);
        return;
    }
    const int32_t gapUs = (int32_t)(p->fixTimeout * 1e6f);
    for (int i = 0; i < 2; i++) {
        altLoopEst_t *e = &c->est[i];
        if (e->initialised && (int32_t)(nowUs - e->lastRxUs) > gapUs) {
            // back after a gap the controller flew blind: start the velocity from rest. The dead-reckoned one is no
            // better than none (20261203_015608_fly: 1.05 m/s after 4.8 s blind, flown at once as an 18.5 deg lunge);
            // the next fixes give it back (settleFixes before it is flown). On the ground the fix is taken as it is;
            // in the air only within the gate the blind time opened (estFix): a vision back elsewhere is refused
            if (!e->strict) {
                e->initialised = false;
            }
            e->x[1] = 0.0f;
            e->P[1][1] = maxf(e->P[1][1], sq(0.5f));
            c->settle[i] = 0;
        }
        if (e->rejectRun >= POS_REJECT_RESET && !e->strict) {
            // the fixes have disagreed for a while: the reset takes the fix's position; let the velocity and the bias
            // follow the next fixes too (a reset with a wrong velocity would run off again)
            e->P[1][1] = maxf(e->P[1][1], sq(0.5f));
            e->P[2][2] = maxf(e->P[2][2], sq(0.5f));
        }
        if (altLoopEstFuse(e, &c->estP, pos[i], captureUs, sigma, nowUs) && c->settle[i] < UINT8_MAX) {
            c->settle[i]++;
        }
    }
    if (alt) {
        altLoopCoreFix(alt, pos[2], captureUs, sigma, nowUs);
    }
    if (!hasYaw) {
        return;
    }
    const int j = histFind(&c->est[0], captureUs);
    if (j < 0) {
        c->yawRejected++;
        return;
    }
    const float meas = posLoopWrapPi(yaw - c->yawHist[j]);
    if (!c->yawInit || (int32_t)(nowUs - c->lastYawFixUs) > 2 * gapUs || c->yawRejectRun >= YAW_REJECT_RESET) {
        c->yawOffset = meas;
        c->yawInit = true;
    } else {
        const float innov = posLoopWrapPi(meas - c->yawOffset);
        if (fabsf(innov) > p->yawGate) {
            c->yawRejected++;
            c->yawRejectRun++;
            return;
        }
        c->yawOffset = posLoopWrapPi(c->yawOffset + p->yawGain * innov);
    }
    c->yawRejectRun = 0;
    c->lastYawFixUs = nowUs;
    c->yawFused++;
}

bool posLoopCoreActive(const posLoopCore_t *c)
{
    return c->mode == POS_MODE_TRACK || c->mode == POS_MODE_HOLD || c->mode == POS_MODE_BRAKE;
}

// the vertical force the vertical channel makes now; Lee's z integral follows it while that channel flies the thrust
static float verticalForceNow(const posLoopCore_t *c, const altLoopCore_t *alt)
{
    return c->p.k.m * altLoopSpecificForceForThrust(alt, alt->thrOut) * c->Rv[2][2];
}

static void followZ(posLoopCore_t *c, float ez, float evz, float adz, float fzNow)
{
    const posLoopGains_t *k = &c->p.k;
    if (k->ki[2] > 0.0f) {
        const float e = (-k->kx[2] * ez - k->kv[2] * evz + k->m * adz + k->m * k->g - fzNow) / k->ki[2];
        c->integ.e[2] = clampf(e, -k->iSat[2], k->iSat[2]);
    }
    c->integ.prev[2] = k->c1 * ez + evz;
}

void posLoopCoreUpdate(posLoopCore_t *c, altLoopCore_t *alt, const posLoopInput_t *in)
{
    const posLoopParams_t *p = &c->p;
    const posLoopGains_t *k = &p->k;
    const float dt = in->dt;

    // heading and attitude in the vision frame
    const float yawBf = atan2f(in->R[1][0], in->R[0][0]);
    if (c->extFix && c->yawInit) {
        c->yawOffset = posLoopWrapPi(c->extYaw - yawBf);    // the estimator's heading (vision frame)
    }
    const float co = cosf(c->yawOffset), so = sinf(c->yawOffset);
    for (int j = 0; j < 3; j++) {
        c->Rv[0][j] = co * in->R[0][j] - so * in->R[1][j];
        c->Rv[1][j] = so * in->R[0][j] + co * in->R[1][j];
        c->Rv[2][j] = in->R[2][j];
    }
    c->yaw = posLoopWrapPi(yawBf + c->yawOffset);

    // horizontal estimator
    const float ax = co * in->accE[0] - so * in->accE[1];
    const float ay = so * in->accE[0] + co * in->accE[1];
    altLoopEstPredict(&c->est[0], &c->estP, ax, 0.0f, dt, in->nowUs);
    altLoopEstPredict(&c->est[1], &c->estP, ay, 0.0f, dt, in->nowUs);
    c->yawHist[c->est[0].head] = yawBf;
    const bool onFloor = !in->armed || alt->state == ALT_STATE_GROUND || alt->state == ALT_STATE_TAKEOFF;
    for (int i = 0; i < 2; i++) {
        c->est[i].strict = !onFloor && alt->est.strict && c->settle[i] >= p->settleFixes;
    }
    if (onFloor) {
        altLoopEstZeroVelocity(&c->est[0], &c->estP);
        altLoopEstZeroVelocity(&c->est[1], &c->estP);
    }

    // engagement
    const bool cmdOk = c->cmdSeen && (int32_t)(in->nowUs - c->cmdRxUs) < (int32_t)(p->cmdTimeout * 1e6f);
    // an estimate the fixes keep rejecting is not flown on (ANGLE levels it until the fixes reset it)
    const bool settled = c->est[0].initialised && c->est[1].initialised &&
                         c->settle[0] >= p->settleFixes && c->settle[1] >= p->settleFixes;
    const int32_t sinceFix = (int32_t)(in->nowUs - c->est[0].lastFixUs);
    const bool fixOk = settled && sinceFix < (int32_t)(p->fixTimeout * 1e6f) &&
                       c->est[0].rejectRun < POS_REJECT_LEVEL && c->est[1].rejectRun < POS_REJECT_LEVEL;
    // the fixes stopped or keep disagreeing in flight: the IMU's velocity is still good for a while, stop on it
    const bool brakeOk = settled;
    // no take-off into a flight this loop would not fly (level, no position hold): the horizontal estimate settled on
    // fresh fixes, finite, and the heading known
    bool xyFinite = true;
    for (int i = 0; i < 2; i++) {
        uint32_t u[2];
        memcpy(u, c->est[i].x, sizeof(u));      // (the bits: the compiler's fast-math knows no NaN)
        xyFinite = xyFinite && (u[0] & 0x7f800000u) != 0x7f800000u && (u[1] & 0x7f800000u) != 0x7f800000u;
    }
    alt->takeoffHold = c->cmdEngage && !(fixOk && c->yawInit && xyFinite);
    bool engaged = c->cmdEngage && in->armed && in->modeOk && altLoopCoreActive(alt) && !c->released;
    if (engaged && in->stick > p->stickRelease) {
        c->released = true;         // the pilot's sticks: roll, pitch and yaw are theirs until the host re-engages
        engaged = false;
    }
    const bool airborne = alt->state == ALT_STATE_FLY || alt->state == ALT_STATE_LAND;
    const posLoopMode_e prev = c->mode;
    posLoopMode_e mode;
    if (!engaged) {
        mode = POS_MODE_OFF;
    } else if (!airborne || !c->yawInit) {
        mode = POS_MODE_LEVEL;      // nothing injected: ANGLE with centred sticks levels it
    } else if (!fixOk) {
        mode = brakeOk && (prev == POS_MODE_TRACK || prev == POS_MODE_HOLD || prev == POS_MODE_BRAKE) ? POS_MODE_BRAKE
                                                                                                    : POS_MODE_LEVEL;
    } else if (cmdOk && !(alt->failsafe & ALT_FS_CMD)) {
        mode = POS_MODE_TRACK;
    } else {
        mode = POS_MODE_HOLD;
    }
    if (mode == POS_MODE_HOLD && prev != POS_MODE_HOLD) {
        memset(&c->hold, 0, sizeof(c->hold));
        const bool fromTrack = prev == POS_MODE_TRACK;
        c->hold.p[0] = fromTrack ? c->sp.p[0] : c->est[0].x[0];
        c->hold.p[1] = fromTrack ? c->sp.p[1] : c->est[1].x[0];
        c->hold.p[2] = alt->est.x[0];
        c->hold.yaw = fromTrack ? c->sp.yaw : c->yaw;
    }
    c->mode = mode;
    // blind in the air (braking, or level after it) for long: land. No recovery (the vertical channel's ALT_FS_POS)
    const bool blindAir = airborne && engaged && (mode == POS_MODE_BRAKE || (mode == POS_MODE_LEVEL && c->blindTime > 0.0f));
    c->blindTime = blindAir ? c->blindTime + dt : 0.0f;
    if (p->blindLand > 0.0f && c->blindTime > p->blindLand) {
        alt->failsafe |= ALT_FS_POS;
    }

    const float x[3] = { c->est[0].x[0], c->est[1].x[0], alt->est.x[0] };
    const float v[3] = { c->est[0].x[1], c->est[1].x[1], alt->est.x[1] };
    const bool thrustHere = alt->state == ALT_STATE_FLY;
    bool thrustOn = false;

    if (posLoopCoreActive(c)) {
        const posLoopSetpoint_t *s = mode == POS_MODE_HOLD ? &c->hold : &c->sp;
        const bool brake = mode == POS_MODE_BRAKE;
        // between and across late host frames (a stalled host, lost frames) the setpoint coasts on its velocity
        const float age = mode == POS_MODE_TRACK ? clampf((int32_t)(in->nowUs - c->cmdRxUs) * 1e-6f, 0.0f, p->cmdTimeout)
                                                 : 0.0f;
        const float aKeep = age < 0.1f ? 1.0f : 0.0f;
        float xd[3], vd[3], ad[3];
        for (int i = 0; i < 3; i++) {
            xd[i] = s->p[i] + s->v[i] * age;
            vd[i] = s->v[i];
            ad[i] = s->a[i] * aKeep;
        }
        float vb[3] = { v[0], v[1], v[2] };
        if (brake) {
            // no position to go to: zero velocity where it is, a velocity term that fades as the blind estimate
            // ages, and the integral's trim; the height as it was asked
            const float blind = sinceFix * 1e-6f - p->fixTimeout;
            const float w = p->brakeTime > 0.0f ? clampf(1.0f - blind / p->brakeTime, 0.0f, 1.0f) : 0.0f;
            for (int i = 0; i < 2; i++) {
                xd[i] = x[i];
                vd[i] = ad[i] = 0.0f;
                vb[i] = w * clampf(v[i], -p->brakeVMax, p->brakeVMax);
            }
            vd[2] = ad[2] = 0.0f;
            xd[2] = s->p[2];
        }
        const float yawD = s->yaw + (mode == POS_MODE_TRACK ? s->yawRate * age : 0.0f);
        // position error limits: the force law never sees more than exMax across or the climb a z step would make
        const float ex = x[0] - xd[0], ey = x[1] - xd[1];
        const float eh = sqrtf(sq(ex) + sq(ey));
        if (p->exMax > 0.0f && eh > p->exMax) {
            xd[0] = x[0] - ex * p->exMax / eh;
            xd[1] = x[1] - ey * p->exMax / eh;
        }
        if (!thrustHere) {
            // landing (or HOLD): the vertical channel flies the height; z here only for the thrust direction
            xd[2] = x[2];
            vd[2] = v[2];
            ad[2] = 0.0f;
        } else if (k->kx[2] > 0.0f) {
            // the height error is never worth more than the vertical channel's climb and descent rates (kx / kv is its
            // kpZ): an estimate far under the setpoint asks for 0.6 m/s, not the full thrust (20261203_030646, 29.2 s)
            const float ez = x[2] - xd[2], r = k->kv[2] / k->kx[2];
            xd[2] = x[2] - clampf(ez, -alt->p.vzMaxUp * r, alt->p.vzMaxDown * r);
        }
        const float b1d[3] = { cosf(yawD), sinf(yawD), 0.0f };
        const posLoopInteg_t integKeep = c->integ;
        // the climb authority is the vertical channel's (accMaxUp, none near the ceiling)
        posLoopGains_t kk = *k;
        kk.fzMax = minf(kk.fzMax > kk.fzMin ? kk.fzMax : 1e3f, k->g + alt->accUpCap);
        if (kk.fzMin >= kk.fzMax) {
            kk.fzMin = 0.0f;
        }
        posLoopLee(&kk, x, vb, xd, vd, ad, b1d, c->Rv, dt, &c->integ, &c->lee);
        if (brake) {
            // the blind estimate winds no horizontal integral
            for (int i = 0; i < 2; i++) {
                c->integ.e[i] = integKeep.e[i];
                c->integ.prev[i] = integKeep.prev[i];
            }
        }
        if (!thrustHere) {
            const float fz = verticalForceNow(c, alt);
            followZ(c, 0.0f, 0.0f, 0.0f, fz);
            c->lee.F[2] = fz;
            leeFinish(&kk, b1d, c->Rv, &c->lee);
        } else {
            thrustOn = true;
            c->thrust = altLoopThrustForSpecificForce(alt, c->lee.f / k->m);
        }
        if (c->lee.limited) {
            c->flags |= POS_FLAG_TILT_LIMIT;
        }

        float b3c[3], b1c[3], b1[3], b2[3];
        col(c->lee.Rc, 2, b3c);
        col(c->lee.Rc, 0, b1c);
        col(c->Rv, 0, b1);
        col(c->Rv, 1, b2);

        // decoupled yaw: the heading of b1c seen in the body, any size, rate limited
        c->yawErr = atan2f(dot3(b2, b1c), dot3(b1, b1c));
        const float yawFf = mode == POS_MODE_TRACK ? s->yawRate : 0.0f;     // BRAKE: no turning on
        c->yawRate = clampf(yawFf + p->kYaw * c->yawErr, -p->yawRateMax, p->yawRateMax);

        if (p->att == POS_ATT_RATE) {
            // the attitude error against Rc with the present heading (the same b3c): roll and pitch rates only move
            // the thrust direction, whatever the heading error
            float Rch[3][3];
            posLoopRc(b3c, b1, Rch);
            posLoopAttError(Rch, c->Rv, c->eR);
            // feed-forward: the thrust direction's own rotation, w = b3c x d(b3c)/dt, in the body
            float wff[3] = { 0.0f, 0.0f, 0.0f };
            if (c->b3cValid && p->ffGain > 0.0f) {
                const float a = dt / (p->ffTau + dt);
                for (int i = 0; i < 3; i++) {
                    c->b3cRate[i] += a * ((b3c[i] - c->b3cPrev[i]) / dt - c->b3cRate[i]);
                }
                float w[3];
                cross3(b3c, c->b3cRate, w);
                for (int i = 0; i < 3; i++) {
                    wff[i] = p->ffGain * (c->Rv[0][i] * w[0] + c->Rv[1][i] * w[1] + c->Rv[2][i] * w[2]);
                }
            }
            for (int i = 0; i < 2; i++) {
                c->rate[i] = clampf(-p->kR * c->eR[i] + wff[i], -p->rateMax, p->rateMax);
            }
            c->rate[2] = c->yawRate;
        } else {
            posLoopTiltAngles(b3c, c->yaw, &c->angle[0], &c->angle[1]);
        }
        memcpy(c->b3cPrev, b3c, sizeof(c->b3cPrev));
        c->b3cValid = true;
    } else {
        // not flying the position: no integral wind-up, and Lee's z integral follows the vertical channel's thrust
        c->integ.e[0] = c->integ.e[1] = c->integ.prev[0] = c->integ.prev[1] = 0.0f;
        const float ez = x[2] - c->sp.p[2], evz = v[2] - c->sp.v[2];
        followZ(c, ez, evz, c->sp.a[2], verticalForceNow(c, alt));
        c->b3cValid = false;
        c->rate[0] = c->rate[1] = c->rate[2] = 0.0f;
        c->angle[0] = c->angle[1] = 0.0f;
        c->yawRate = 0.0f;
        memset(c->b3cRate, 0, sizeof(c->b3cRate));
    }
    altLoopCoreSetExternalThrust(alt, thrustOn, c->thrust, in->nowUs);

    c->flags &= POS_FLAG_FENCE | POS_FLAG_TILT_LIMIT;
    if (!posLoopCoreActive(c)) {
        c->flags &= ~POS_FLAG_TILT_LIMIT;
    }
    if (engaged) {
        c->flags |= POS_FLAG_ENGAGED;
    }
    if (fixOk) {
        c->flags |= POS_FLAG_FIX_OK;
    }
    if (cmdOk) {
        c->flags |= POS_FLAG_CMD_OK;
    }
    if (c->yawInit) {
        c->flags |= POS_FLAG_YAW_OK;
    }
    if (c->released) {
        c->flags |= POS_FLAG_RELEASED;
    }
    if (thrustOn) {
        c->flags |= POS_FLAG_THRUST;
    }
}
