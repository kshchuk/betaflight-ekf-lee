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
#ifdef USE_POS_EKF_PROF
#include "flight/pos_ekf_prof.h"
#endif

#define DEG2RAD     0.017453292519943295f

// Betaflight sensor frame to body FLU (see the header): the signs, per axis
static const float GYRO_SIGN[3] = { 1.0f, 1.0f, 1.0f };
static const float ACC_SIGN[3] = { 1.0f, 1.0f, 1.0f };

static float maxf(float a, float b) { return a > b ? a : b; }

EKF_FAST_CODE void posEkfFromBetaflight(const float gyroDps[3], const float accMs2[3], float w[3], float f[3])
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

void posEkfParamsFromScaled(posEkfParams_t *p, const posEkfScaled_t *c)
{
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
    p->fixGateZ = c->fixGateZ;
    p->yawSigma = c->yawSigma * 0.001f;
    p->yawGate = c->yawGate * DEG2RAD;
    p->gateVelXy = c->gateVelXy * 0.01f;
    p->gateVelZ = c->gateVelZ * 0.01f;
    p->gateAcc = c->gateAcc * 0.01f;
    p->dvFixMax = c->dvFixMax * 0.01f;
    p->dbFixMax = c->dbFixMax * 0.001f;
    p->reanchorMax = c->reanchorMaxMm * 0.001f;
    p->refusedGateMaxXy = c->refusedGateXyMm * 0.001f;
    p->refusedGateMaxZ = c->refusedGateZMm * 0.001f;
    p->dragK[0] = c->dragKx * 0.001f;
    p->dragK[1] = c->dragKy * 0.001f;
    p->dragOff[0] = c->dragOffX * 0.001f;
    p->dragOff[1] = c->dragOffY * 0.001f;
    p->dragScale = c->dragScale;
    p->dragRpmRef = c->dragRpmRef * 100.0f;
    p->dragSigma = c->dragSigma * 0.01f;
    p->dragGate = c->dragGate;
    p->dragInnovMax = c->dragInnovMax * 0.01f;
    p->dragDvMax = c->dragDvMax * 0.001f;
    p->dragDecim = c->dragDecim;
    p->dragEvery = c->dragEvery;
    p->dragRateMax = c->dragRateMax * DEG2RAD;
    p->dragOn = c->dragOn != 0;
    p->zuptSigma = c->zuptSigma * 0.001f;
    p->zuptDecim = c->zuptDecim;
    p->gyroZeroSigma = c->gyroZeroSigma * 1e-4f;
    p->levelSigma = c->levelSigma * 0.001f;
    p->tiltRefEvery = c->tiltRefEvery;
    p->tiltRefSigma = c->tiltRefSigma * 0.001f;
    p->tiltResetMax = c->tiltResetMax * DEG2RAD;
}

/* ------------------------------------------------------------------ mirror */

// What the loops read of the estimator, computed only as often as it changes: the state, the counters and the fix timing
// are copied every step (~100 instructions); the variances and covariances that come from P (the bias seen along an
// axis: u' P_ba u) once after P has changed and is whole (a covariance step or update in progress is not read), one of
// the three estimators per step; the heading by its increment from the last one (one division, no atan2f).

// u' P_ba u and e_row' P u over the bias block (indices 9..11)
static EKF_FAST_CODE float biasVar(const posEkf_t *e, const float u[3])
{
    const float a = e->P[9][9], b = e->P[10][10], c = e->P[11][11];
    return u[0] * u[0] * a + u[1] * u[1] * b + u[2] * u[2] * c +
           2.0f * (u[0] * u[1] * e->P[9][10] + u[0] * u[2] * e->P[9][11] + u[1] * u[2] * e->P[10][11]);
}

static EKF_FAST_CODE float biasCov(const posEkf_t *e, int row, const float u[3])
{
    return u[0] * e->P[row][9] + u[1] * e->P[row][10] + u[2] * e->P[row][11];
}

static EKF_FAST_CODE uint8_t sat8(int v)
{
    return (uint8_t)(v > 255 ? 255 : v);
}

// the heading psi = atan2(R10, R00): from the last one by the angle between the two body x axes, a series for the small
// step; atan2f again at the start, after a jump (a heading reset) and every 256 steps (no drift builds up)
static EKF_FAST_CODE float mirrorYaw(posEkfLink_t *l)
{
    const float c = l->ekf.R[0][0], s = l->ekf.R[1][0];
    float psi = l->yawPsi;
    if (l->yawAge < 255) {
        const float cr = l->yawC * s - l->yawS * c, dt = l->yawC * c + l->yawS * s;
        if (dt > 0.2f && fabsf(cr) < 0.05f * dt) {
            const float t = cr / dt, t2 = t * t;
            psi += t * (1.0f - t2 * (1.0f / 3.0f) + t2 * t2 * 0.2f);
            if (psi > 3.14159265f) {
                psi -= 6.2831853f;
            } else if (psi < -3.14159265f) {
                psi += 6.2831853f;
            }
            l->yawAge++;
            goto done;
        }
    }
    psi = atan2f(s, c);
    l->yawAge = 0;
done:
    l->yawPsi = psi;
    l->yawC = c;
    l->yawS = s;
    return psi;
}

// part 0: the vertical channel's variances, 1 and 2: those of x and y
static EKF_FAST_CODE void mirrorP(posEkfLink_t *l, int part)
{
    const posEkf_t *e = &l->ekf;
    if (part == 0) {
        altLoopEst_t *z = &l->alt->est;
        const float *Rz = e->R[2];
        z->P[0][0] = e->P[2][2];
        z->P[0][1] = z->P[1][0] = e->P[2][5];
        z->P[1][1] = e->P[5][5];
        z->P[2][2] = biasVar(e, Rz);
        z->P[0][2] = z->P[2][0] = biasCov(e, 2, Rz);
        z->P[1][2] = z->P[2][1] = biasCov(e, 5, Rz);
        l->mir.zP11 = z->P[1][1];
        l->mir.zP22 = z->P[2][2];
        return;
    }
    posLoopCore_t *pc = l->pos;
    if (!pc) {
        return;
    }
    const int i = part - 1;
    altLoopEst_t *x = &pc->est[i];
    x->P[0][0] = e->P[i][i];
    x->P[0][1] = x->P[1][0] = e->P[i][3 + i];
    x->P[1][1] = e->P[3 + i][3 + i];
    x->P[2][2] = biasVar(e, e->R[i]);
    x->P[0][2] = x->P[2][0] = biasCov(e, i, e->R[i]);
    x->P[1][2] = x->P[2][1] = biasCov(e, 3 + i, e->R[i]);
}

// the counters, flags and timestamps of the fix channels and of the heading: they change when a fix stage or an impact has run
// (the EKF's evGen) or when the link has booked a refusal of the vertical channel's own
static EKF_FAST_CODE void mirrorEvents(posEkfLink_t *l)
{
    const posEkf_t *e = &l->ekf;
    altLoopEst_t *z = &l->alt->est;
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
    l->mir.zRej = z->rejected;
    l->mir.zRun = z->rejectRun;
    posLoopCore_t *pc = l->pos;
    if (!pc) {
        return;
    }
    for (int i = 0; i < 2; i++) {
        altLoopEst_t *x = &pc->est[i];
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
    pc->yawInit = e->yawInit;
    pc->yawFused = e->yawFused;
    pc->yawRejected = e->yawRejected;
    pc->yawRejectRun = e->yawRejectRun;
    pc->lastYawFixUs = e->lastYawFixUs;
}

static EKF_FAST_CODE void mirror(posEkfLink_t *l)
{
    const posEkf_t *e = &l->ekf;

    // vertical channel: z, vz and the up-bias (R ba)_z
    altLoopEst_t *z = &l->alt->est;
    z->x[0] = e->pos[2];
    z->x[1] = e->vel[2];
    z->x[2] = e->R[2][0] * e->ba[0] + e->R[2][1] * e->ba[1] + e->R[2][2] * e->ba[2];
    z->histZ[0] = z->x[0];
    l->mir.zx[0] = z->x[0];
    l->mir.zx[1] = z->x[1];
    l->mir.zx[2] = z->x[2];

    // horizontal estimator and the heading
    posLoopCore_t *pc = l->pos;
    if (pc) {
        for (int i = 0; i < 2; i++) {
            altLoopEst_t *x = &pc->est[i];
            x->x[0] = e->pos[i];
            x->x[1] = e->vel[i];
            x->x[2] = e->R[i][0] * e->ba[0] + e->R[i][1] * e->ba[1] + e->R[i][2] * e->ba[2];
        }
        pc->extYaw = mirrorYaw(l);
    }

    if (e->evGen != l->evGenSeen || l->evDirty) {
        l->evGenSeen = e->evGen;
        l->evDirty = false;
        mirrorEvents(l);
    }
    // the covariance's share: due after a change of P, one part per step once P is whole
    if (e->pGen != l->pGenSeen && posEkfPSettled(e)) {
        l->pGenSeen = e->pGen;
        l->pMirDue = 7;
    }
    if (l->pMirDue) {
        const int part = (l->pMirDue & 1) ? 0 : ((l->pMirDue & 2) ? 1 : 2);
        l->pMirDue = (uint8_t)(l->pMirDue & ~(1u << part));
        mirrorP(l, part);
    }
}

/* ------------------------------------------------------- the loops' writes */

// the vertical channel's own refusals (its pre-checks book them on the mirror): the EKF channel never saw those fixes
static EKF_FAST_CODE void absorbRefusals(posEkfLink_t *l)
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
    l->evDirty = true;
}

static EKF_FAST_CODE void syncWrites(posEkfLink_t *l)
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
        posEkfInflate(&l->ekf, varV, varB, l->ekf.z.lastFixDelay);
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
        l->evDirty = true;
    }
}

/* ------------------------------------------------------------------- fixes */

// the vertical pre-checks ran in altLoopCoreFix: from posLoopCoreFix only note that z may go along; a height-only
// fix (MSP2_ALT_LOOP) goes into the EKF's queue as it is (its result arrives within a few steps)
static EKF_COLD bool zFix(void *ctx, float zMeas, uint32_t captureUs, float sigma, uint32_t nowUs)
{
    posEkfLink_t *l = ctx;
    if (l->batch) {
        l->zPass = true;
        return false;
    }
    syncWrites(l);
    const float p[3] = { 0.0f, 0.0f, zMeas };
    posEkfFixMask(&l->ekf, p, POS_EKF_FIX_Z, false, 0.0f, captureUs, sigma, nowUs);
    return false;
}

static EKF_COLD void posFix(void *ctx, altLoopCore_t *alt, const float pos[3], bool hasYaw, float yaw, uint32_t captureUs,
                   float sigma, uint32_t nowUs)
{
    posEkfLink_t *l = ctx;
    posLoopCore_t *pc = l->pos;
    syncWrites(l);
    // the settle counts restart after a gap, as posLoopCoreFix does (the EKF restarts the velocity itself)
    const int32_t gapUs = (int32_t)(pc->p.fixTimeout * 1e6f);
    if (l->ekf.xy.initialised && (int32_t)(nowUs - l->ekf.xy.lastRxUs) > gapUs) {
        pc->settle[0] = pc->settle[1] = 0;
    }
    bool zOk = false;
    if (alt) {
        l->batch = true;
        l->zPass = false;
        altLoopCoreFix(alt, pos[2], captureUs, sigma, nowUs);
        l->batch = false;
        zOk = l->zPass;
        absorbRefusals(l);
    }
    posEkfFixMask(&l->ekf, pos, (uint8_t)(POS_EKF_FIX_XY | (zOk ? POS_EKF_FIX_Z : 0)), hasYaw, yaw, captureUs, sigma,
                  nowUs);
}

/* -------------------------------------------------------------------- step */

EKF_FAST_CODE void posEkfLinkInput(const posEkfLink_t *l, const posEkfLinkIn_t *in, posEkfInput_t *u)
{
    const altLoopCore_t *a = l->alt;
    const posLoopCore_t *pc = l->pos;
    // (every field is set below: no memset, newlib's is a byte loop of ~400 instructions for this struct)
    u->dt = in->dt;
    u->nowUs = in->nowUs;
    for (int i = 0; i < 3; i++) {
        u->dTheta[i] = in->dTheta[i];
        u->dVel[i] = in->dVel[i];
    }
    u->rpm = in->rpm;
    u->upValid = in->upValid;
    u->t0Cycles = in->t0Cycles;
    u->deadlineCycles = in->deadlineCycles;
    for (int i = 0; i < 3; i++) {
        u->upBody[i] = in->upBody[i];
    }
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
    // taking off near hover thrust the quad may already rise before the loop has seen it: the zero-velocity update must
    // not turn that climb into bias (the vertical filter's estZupt freezeBias)
    u->zuptKeepBias = a->state == ALT_STATE_TAKEOFF && a->thrOut > a->p.zuptBiasFrac * a->hover.thr;
}

EKF_FAST_CODE void posEkfLinkStep(posEkfLink_t *l, const posEkfLinkIn_t *in)
{
    posEkfInput_t u;
    syncWrites(l);
    posEkfLinkInput(l, in, &u);
#ifdef USE_POS_EKF_PROF
    posEkfProfAdd(POS_EKF_PROF_LINK_PRE, getCycleCounter() - posEkfProfT0);
#endif
    posEkfPredict(&l->ekf, &u);
#ifdef USE_POS_EKF_PROF
    posEkfProfT0 = getCycleCounter();
#endif
    l->lastStepUs = in->nowUs;
    l->lastCost = l->ekf.lastCost + POS_EKF_LINK_COST;
    if (l->ekf.fixSeq != l->fixSeqSeen) {
        // fixes completed (one per step in practice; the last one's flags): their xy part settles the horizontal estimate
        const uint16_t done = (uint16_t)(l->ekf.fixSeq - l->fixSeqSeen);
        l->fixSeqSeen = l->ekf.fixSeq;
        if (l->pos && (l->ekf.lastFixFlags & POS_EKF_FIX_XY)) {
            for (int a = 0; a < 2; a++) {
                l->pos->settle[a] = (uint8_t)(l->pos->settle[a] + done > UINT8_MAX ? UINT8_MAX : l->pos->settle[a] + done);
            }
        }
    }
    if (l->ekf.z.fused != l->zFusedSeen) {
        l->zFusedSeen = l->ekf.z.fused;
        l->zExtraRun = 0;       // a fused fix ends the run of refused ones
        l->evDirty = true;
    }
    l->yawAge = 255;            // (atan2f at the first mirror)
    l->evDirty = true;
    mirror(l);
    for (int part = 0; part < 3; part++) {
        mirrorP(l, part);
    }
    l->pGenSeen = l->ekf.pGen;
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
    l->yawAge = 255;            // (atan2f at the first mirror)
    l->evDirty = true;
    mirror(l);
    for (int part = 0; part < 3; part++) {
        mirrorP(l, part);
    }
    l->pGenSeen = l->ekf.pGen;
}
