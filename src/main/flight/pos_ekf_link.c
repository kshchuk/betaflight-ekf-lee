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
#include <string.h>

#include "flight/pos_ekf_link.h"

#define DEG2RAD     0.017453292519943295f

// Betaflight sensor frame to body FLU (see the header): the signs, per axis
static const float GYRO_SIGN[3] = { 1.0f, 1.0f, 1.0f };
static const float ACC_SIGN[3] = { 1.0f, 1.0f, 1.0f };

static float maxf(float a, float b) { return a > b ? a : b; }

void posEkfFromBetaflight(const float gyroDps[3], const float accMs2[3], float w[3], float f[3])
{
    for (int i = 0; i < 3; i++) {
        if (w && gyroDps) {
            w[i] = GYRO_SIGN[i] * gyroDps[i] * DEG2RAD;
        }
        if (f && accMs2) {
            f[i] = ACC_SIGN[i] * accMs2[i];
        }
    }
}

float posEkfTiltDiff(const posEkf_t *e, float rMat[3][3])
{
    float R[3][3];
    posEkfRotation(e, R);
    // the world's up in the body: the third row of body -> world
    const float d = R[2][0] * rMat[2][0] + R[2][1] * rMat[2][1] + R[2][2] * rMat[2][2];
    return acosf(d > 1.0f ? 1.0f : (d < -1.0f ? -1.0f : d));
}

/* ------------------------------------------------------------------ mirror */

// u' P_ba u and e_row' P u over the bias block (indices 9..11)
static float biasVar(const posEkf_t *e, const float u[3])
{
    float s = 0.0f;
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            s += u[i] * e->P[9 + i][9 + j] * u[j];
        }
    }
    return s;
}

static float biasCov(const posEkf_t *e, int row, const float u[3])
{
    return u[0] * e->P[row][9] + u[1] * e->P[row][10] + u[2] * e->P[row][11];
}

static uint8_t sat8(int v)
{
    return (uint8_t)(v > 255 ? 255 : v);
}

static void mirror(posEkfLink_t *l)
{
    const posEkf_t *e = &l->ekf;
    float R[3][3];
    posEkfRotation(e, R);

    // vertical channel: z, vz and the up-bias (R ba)_z
    altLoopEst_t *z = &l->alt->est;
    z->x[0] = e->pos[2];
    z->x[1] = e->vel[2];
    z->x[2] = R[2][0] * e->ba[0] + R[2][1] * e->ba[1] + R[2][2] * e->ba[2];
    z->P[0][0] = e->P[2][2];
    z->P[0][1] = z->P[1][0] = e->P[2][5];
    z->P[1][1] = e->P[5][5];
    z->P[2][2] = biasVar(e, R[2]);
    z->P[0][2] = z->P[2][0] = biasCov(e, 2, R[2]);
    z->P[1][2] = z->P[2][1] = biasCov(e, 5, R[2]);
    z->initialised = e->z.initialised;
    z->lastFixUs = e->z.lastFixUs;
    z->lastFixCapUs = e->z.lastFixCapUs;
    z->lastRxUs = e->z.lastRxUs;
    z->lastInnov = e->z.lastInnov[2];
    z->lastFixDelay = e->z.lastFixDelay;
    z->fused = e->z.fused;
    z->rejected = (uint16_t)(e->z.rejected + l->zExtraRej);
    z->rejectRun = sat8(e->z.rejectRun + l->zExtraRun);
    z->runMin = e->z.runMin[2];
    z->runMax = e->z.runMax[2];
    z->gapAtRun = e->z.gapAtRun;
    z->histZ[0] = z->x[0];
    l->mir.zx[0] = z->x[0];
    l->mir.zx[1] = z->x[1];
    l->mir.zx[2] = z->x[2];
    l->mir.zP11 = z->P[1][1];
    l->mir.zP22 = z->P[2][2];
    l->mir.zRej = z->rejected;
    l->mir.zRun = z->rejectRun;

    // horizontal estimator and the heading
    posLoopCore_t *pc = l->pos;
    if (!pc) {
        return;
    }
    for (int i = 0; i < 2; i++) {
        altLoopEst_t *x = &pc->est[i];
        x->x[0] = e->pos[i];
        x->x[1] = e->vel[i];
        x->x[2] = R[i][0] * e->ba[0] + R[i][1] * e->ba[1] + R[i][2] * e->ba[2];
        x->P[0][0] = e->P[i][i];
        x->P[0][1] = x->P[1][0] = e->P[i][3 + i];
        x->P[1][1] = e->P[3 + i][3 + i];
        x->P[2][2] = biasVar(e, R[i]);
        x->P[0][2] = x->P[2][0] = biasCov(e, i, R[i]);
        x->P[1][2] = x->P[2][1] = biasCov(e, 3 + i, R[i]);
        x->initialised = e->xy.initialised;
        x->lastFixUs = e->xy.lastFixUs;
        x->lastFixCapUs = e->xy.lastFixCapUs;
        x->lastRxUs = e->xy.lastRxUs;
        x->lastInnov = e->xy.lastInnov[i];
        x->lastFixDelay = e->xy.lastFixDelay;
        x->fused = e->xy.fused;
        x->rejected = e->xy.rejected;
        x->rejectRun = e->xy.rejectRun;
        x->runMin = e->xy.runMin[i];
        x->runMax = e->xy.runMax[i];
        x->gapAtRun = e->xy.gapAtRun;
    }
    pc->extYaw = posEkfYaw(e);
    pc->yawInit = e->yawInit;
    pc->yawFused = e->yawFused;
    pc->yawRejected = e->yawRejected;
    pc->yawRejectRun = e->yawRejectRun;
    pc->lastYawFixUs = e->lastYawFixUs;
}

/* ------------------------------------------------------- the loops' writes */

// the vertical channel's own refusals (its pre-checks book them on the mirror): the EKF channel never saw those fixes
static void absorbRefusals(posEkfLink_t *l)
{
    const altLoopEst_t *z = &l->alt->est;
    const uint16_t dRej = (uint16_t)(z->rejected - l->mir.zRej);
    const int dRun = (int)z->rejectRun - (int)l->mir.zRun;
    l->zExtraRej = (uint16_t)(l->zExtraRej + dRej);
    if (dRun > 0) {
        l->zExtraRun = sat8(l->zExtraRun + dRun);
    }
    l->mir.zRej = z->rejected;
    l->mir.zRun = z->rejectRun;
}

static void syncWrites(posEkfLink_t *l)
{
    const altLoopEst_t *z = &l->alt->est;
    const float dz = z->x[0] - l->mir.zx[0];
    const float dvz = z->x[1] - l->mir.zx[1];
    const float db = z->x[2] - l->mir.zx[2];
    if (dz != 0.0f || dvz != 0.0f || db != 0.0f) {
        posEkfSetVertical(&l->ekf, dz, dvz, db);
        l->writes++;
    }
    // the loops only ever raise a variance (max): the new value is a floor
    float varV[3] = { 0.0f, 0.0f, 0.0f }, varB[3] = { 0.0f, 0.0f, 0.0f };
    if (z->P[1][1] > l->mir.zP11) {
        varV[2] = z->P[1][1];
    }
    if (z->P[2][2] > l->mir.zP22) {
        varB[2] = z->P[2][2];
    }
    if (varV[2] > 0.0f || varB[2] > 0.0f) {
        posEkfInflate(&l->ekf, varV, varB);
        l->writes++;
    }
    l->mir.zx[0] = z->x[0];
    l->mir.zx[1] = z->x[1];
    l->mir.zx[2] = z->x[2];
    l->mir.zP11 = z->P[1][1];
    l->mir.zP22 = z->P[2][2];
    absorbRefusals(l);
    if (l->ekf.z.fused != l->zFusedSeen) {
        l->zFusedSeen = l->ekf.z.fused;
        l->zExtraRun = 0;       // a fused fix ends the run of refused ones
    }
}

/* ------------------------------------------------------------------- fixes */

static void enqueue(posEkfLink_t *l, const float pos[3], uint8_t mask, bool hasYaw, float yaw, uint32_t captureUs,
                    float sigma)
{
    if (l->qn >= sizeof(l->q) / sizeof(l->q[0])) {
        memmove(&l->q[0], &l->q[1], sizeof(l->q[0]) * (l->qn - 1));
        l->qn--;
        l->qDropped++;
    }
    posEkfLinkFix_t *f = &l->q[l->qn++];
    memcpy(f->pos, pos, sizeof(f->pos));
    f->mask = mask;
    f->hasYaw = hasYaw;
    f->yaw = yaw;
    f->sigma = sigma;
    f->captureUs = captureUs;
}

// the vertical pre-checks ran in altLoopCoreFix: from posLoopCoreFix only note that z may go along; a height-only
// fix (MSP2_ALT_LOOP) is queued as it is
static bool zFix(void *ctx, float zMeas, uint32_t captureUs, float sigma, uint32_t nowUs)
{
    posEkfLink_t *l = ctx;
    (void)nowUs;
    if (l->batch) {
        l->zPass = true;
        return false;
    }
    syncWrites(l);
    const float p[3] = { 0.0f, 0.0f, zMeas };
    enqueue(l, p, POS_EKF_FIX_Z, false, 0.0f, captureUs, sigma);
    return false;
}

static void posFix(void *ctx, altLoopCore_t *alt, const float pos[3], bool hasYaw, float yaw, uint32_t captureUs,
                   float sigma, uint32_t nowUs)
{
    posEkfLink_t *l = ctx;
    syncWrites(l);
    bool zOk = false;
    if (alt) {
        l->batch = true;
        l->zPass = false;
        altLoopCoreFix(alt, pos[2], captureUs, sigma, nowUs);
        l->batch = false;
        zOk = l->zPass;
        absorbRefusals(l);
    }
    enqueue(l, pos, (uint8_t)(POS_EKF_FIX_XY | (zOk ? POS_EKF_FIX_Z : 0)), hasYaw, yaw, captureUs, sigma);
}

// the queued fixes, at the EKF's present time
static void drainFixes(posEkfLink_t *l, uint32_t nowUs)
{
    posLoopCore_t *pc = l->pos;
    for (int i = 0; i < l->qn; i++) {
        posEkfLinkFix_t *f = &l->q[i];
        if (pc && (f->mask & POS_EKF_FIX_XY)) {
            // the settle counts restart after a gap, as posLoopCoreFix does (the EKF restarts the velocity itself)
            const int32_t gapUs = (int32_t)(pc->p.fixTimeout * 1e6f);
            if (l->ekf.xy.initialised && (int32_t)(nowUs - l->ekf.xy.lastRxUs) > gapUs) {
                pc->settle[0] = pc->settle[1] = 0;
            }
        }
        const uint8_t r = posEkfFixMask(&l->ekf, f->pos, f->mask, f->hasYaw, f->yaw, f->captureUs, f->sigma, nowUs);
        if (pc && (r & POS_EKF_FIX_XY)) {
            for (int a = 0; a < 2; a++) {
                if (pc->settle[a] < UINT8_MAX) {
                    pc->settle[a]++;
                }
            }
        }
    }
    l->qn = 0;
    if (l->ekf.z.fused != l->zFusedSeen) {
        l->zFusedSeen = l->ekf.z.fused;
        l->zExtraRun = 0;       // a fused fix ends the run of refused ones
    }
}

/* -------------------------------------------------------------------- step */

void posEkfLinkInput(const posEkfLink_t *l, const posEkfLinkIn_t *in, posEkfInput_t *u)
{
    const altLoopCore_t *a = l->alt;
    const posLoopCore_t *pc = l->pos;
    memset(u, 0, sizeof(*u));
    u->dt = in->dt;
    u->nowUs = in->nowUs;
    for (int i = 0; i < 3; i++) {
        u->dTheta[i] = in->dTheta[i];
        u->dVel[i] = in->dVel[i];
    }
    u->rpm = in->rpm;
    // on the floor: disarmed, waiting (GROUND), spooling up (TAKEOFF until the lift-off), or not engaged and idle
    // with the accelerometer reading 1 g (the vertical channel's own idleOnFloor)
    const bool idle = a->state == ALT_STATE_OFF && a->thrLag < 0.3f * a->hover.thr && fabsf(a->accCorr) < 2.0f;
    u->onGround = !in->armed || a->state == ALT_STATE_GROUND || a->state == ALT_STATE_TAKEOFF || idle;
    u->airborne = a->state == ALT_STATE_FLY || a->state == ALT_STATE_LAND;
    // the vibration offset's throttle; at most 0.001 only disarmed (the EKF aligns tilt and gyro zero on the ground
    // with the motors off, never armed)
    u->throttle = in->armed ? maxf(a->thrLag, 2e-3f) : 0.0f;
    // conservative fix policy in flight with a settled estimate (as the loops set est[i].strict)
    const bool settled = !pc || !l->ekf.xy.initialised ||
                         (pc->settle[0] >= pc->p.settleFixes && pc->settle[1] >= pc->p.settleFixes);
    u->strictZ = a->est.strict;
    u->strict = a->est.strict && settled && !u->onGround;
}

void posEkfLinkStep(posEkfLink_t *l, const posEkfLinkIn_t *in)
{
    posEkfInput_t u;
    syncWrites(l);
    posEkfLinkInput(l, in, &u);
    posEkfPredict(&l->ekf, &u);
    l->lastStepUs = in->nowUs;
    drainFixes(l, in->nowUs);
    mirror(l);
}

void posEkfLinkInit(posEkfLink_t *l, const posEkfParams_t *p, altLoopCore_t *alt, posLoopCore_t *pos)
{
    memset(l, 0, sizeof(*l));
    posEkfInit(&l->ekf, p);
    l->alt = alt;
    l->pos = pos;
    alt->est.external = true;
    alt->est.extFix = zFix;
    alt->est.extCtx = l;
    if (pos) {
        for (int i = 0; i < 2; i++) {
            pos->est[i].external = true;
        }
        pos->extFix = posFix;
        pos->extCtx = l;
    }
    mirror(l);
}
