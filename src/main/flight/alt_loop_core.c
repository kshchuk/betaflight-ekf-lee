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
 * The hover thrust filter (altLoopHoverFuse) follows PX4's ZeroOrderHoverThrustEkf
 * (src/modules/mc_hover_thrust_estimator), Copyright (c) 2020 PX4 Development Team, BSD-3-Clause:
 * redistribution and use permitted provided the copyright notice, the conditions and the disclaimer are retained.
 * Changes: up-positive frame, thrust exponent, float-only, no status struct.
 */

#include <math.h>
#include <string.h>

#include "alt_loop_core.h"

#define HIST_MASK               (ALT_LOOP_HIST_LEN - 1)
#define G                       ALT_LOOP_GRAVITY
#define HOVER_DECIMATION        10          // hover filter at 1/10 of the task rate
#define HOVER_GATE              3.0f
#define HOVER_NOISE_TAU         2.0f        // s: measurement noise learning
#define HOVER_LPF_TAU           1.0f        // s: residual and test ratio low-pass
#define REJECT_RUN_RESET        8           // consecutive gated fixes that reset the height to the fix
#define IMPACT_WINDOW_S         0.25f
#define IMPACT_STILL_S          0.08f
#define SUPPORT_TRIP_S          1.0f        // s held up by the floor in flight before the guard trips
// a take-off needs an estimate the fixes agree with (20261211_083544: taken off blind on z = -32 m, vz = -28 m/s, the
// fixes refused): the last fix and the floor the fixes showed within EST_VALID_DZ of it, at rest within EST_VALID_VZ
#define EST_VALID_DZ            0.10f       // m
#define EST_VALID_VZ            0.30f       // m/s
#define EST_VALID_Z             30.0f       // m: beyond it the estimate is not one
#define EST_VALID_VZ_AIR        3.0f        // m/s: engaging in the air
// the lift-off is the camera's to call: fixes this far above the floor (20261211_083544 on a weak battery: the
// accelerometer and 0.31-0.38 thrust called it with the skids 14 mm up, and the thrust was cut under what lifts it)
#define LIFTOFF_FIX_DZ          0.035f      // m
#define LIFTOFF_FIXES           3           // ... in a row
#define GROUND_FIXES            3           // fixes in a row the estimate agrees with, engaged on the floor, to take off
#define LIFTOFF_CONFIRM_S       1.0f        // s the accelerometer's lift-off waits for the camera's (fixes up to 0.25 s old)
// A lift-off the camera has not confirmed is flown near the thrust the floor last carried it at, whatever the estimate
// asks for: the camera may be late, and the estimate is then held on the floor through a climb (HIL 20261211 fix2a
// turn1: the VO 0.5 s behind, the lift-off taken back at 0.5 m, a hover guess learnt in the climb, the ceiling at
// 1.2 m/s). The accelerometer alone showing a climb: under that thrust, and the camera is given longer
#define UNSURE_THR_UP           1.12f       // of the lift-off thrust
#define UNSURE_THR_DOWN         0.97f       // ... once the accelerometer shows it up
#define UNSURE_THR_VZ           0.80f       // ... less per m/s of the accelerometer's own climb rate
#define UNSURE_THR_MIN          0.82f
#define UNSURE_DZ               0.15f       // m: by the accelerometer alone since the lift-off
#define LIFTOFF_CONFIRM_MAX_S   2.0f        // s for the camera once the accelerometer shows it LIFTOFF_CONFIRM_DZ up
#define LIFTOFF_CONFIRM_DZ      0.05f       // m
#define TAKEBACK_VZ             0.10f       // m/s: no lift-off is taken back while the estimate climbs
// taken back, the ramp goes on by the camera alone, and only while the accelerometer shows no upward acceleration
// that came with the thrust (band-pass: its offset moves with the thrust too, slowly)
#define CAM_RAMP_TAU            0.5f        // s: leak of the accelerometer's climb rate
#define CAM_RAMP_REF_TAU        1.0f        // s: what it takes for its offset
#define CAM_RAMP_VZ             0.10f       // m/s: the ramp waits above it
#define TAKEOFF_NOLIFT_S        0.5f        // s at the take-off's thrust ceiling without a lift-off: stop
#define HOVER_CUT_FRAC          0.75f       // the lift-off never cuts the hover guess below this fraction of hoverInit
#define LIFTOFF_THR_BACK        0.15f       // ... nor further below the thrust at the confirmation than this (of hoverInit)

static float sq(float x) { return x * x; }
static float clampf(float x, float lo, float hi) { return x < lo ? lo : (x > hi ? hi : x); }
static float maxf(float a, float b) { return a > b ? a : b; }
static float minf(float a, float b) { return a < b ? a : b; }

void altLoopParamsDefaults(altLoopParams_t *p)
{
    memset(p, 0, sizeof(*p));
    p->accNoise = 0.2f;
    p->biasNoise = 0.05f;
    p->biasTakeoffSigma = 0.3f;
    p->fixSigma = 0.015f;
    p->fixGate = 5.0f;
    p->zuptSigma = 0.02f;
    p->accThrK = 7.2f;
    p->accThrKnee = 0.31f;
    p->biasMax = 1.0f;
    p->hoverInit = 0.40f;
    p->hoverMin = 0.15f;
    p->hoverMax = 0.75f;
    p->hoverNoise = 0.0036f;
    p->thrExpo = 1.0f;
    p->motorTau = 0.03f;
    p->kpZ = 2.0f;
    p->kpVz = 5.0f;
    p->kiVz = 3.0f;
    p->vzMaxUp = 0.6f;
    p->vzMaxDown = 0.4f;
    // climb authority: 2 m/s^2 (hover x 1.2). 4 let a wrong estimate (20261203_030646_fly, 29.2 s: under the floor
    // after bad fixes) fly hover x 1.41 for 0.8 s, 1.4 m/s into the ceiling
    p->accMaxUp = 2.0f;
    p->accMaxDown = 4.0f;
    p->thrMin = 0.15f;
    p->thrMax = 0.85f;
    p->takeoffDz = 0.08f;
    p->takeoffRamp = 0.6f;
    p->takeoffStart = 0.6f;
    p->takeoffRampSlow = 0.15f;
    p->takeoffSlowFrac = 0.9f;
    p->liftoffThrFrac = 0.7f;
    p->zuptBiasFrac = 0.9f;
    p->accThrKSigma = 1.5f;
    p->liftoffDz = 0.02f;
    p->liftoffVz = 0.15f;
    p->landVz = 0.25f;
    p->landThrFrac = 0.8f;
    p->landVzTol = 0.08f;
    p->landTime = 0.3f;
    p->impactAcc = 4.0f;
    p->rpmLiftFrac = 0.8f;
    p->blindThrMin = 0.85f;
    p->blindThrMax = 0.92f;
    p->cmdTimeout = 0.8f;           // a stalled host (0.2-0.4 s) plus a lost frame must not land it
    p->fixTimeout = 1.5f;
    p->takeoffFixTimeout = 0.3f;
    p->takeoffSettle = 2.0f;
    p->cmdRecover = 2.0f;
    p->gateVel = 0.05f;
    p->gateAcc = 0.3f;
    p->dvFixMax = 0.1f;             // 3 m/s^2 at 30 fixes/s: more than any real climb-rate error needs
    p->dbFixMax = 0.02f;            // 0.6 m/s^2 per s at 30 fixes/s: a bias drifts slower; a zigzag must not whip it
    p->biasSigmaMax = 0.3f;
    p->reanchorMax = 0.15f;
    p->reanchorSpread = 0.05f;
    p->floorMargin = 0.2f;
    p->ceiling = 0.0f;
    p->ceilingMargin = 0.3f;
    p->guardVz = 1.0f;              // the take-off's climb is 0.6 m/s at most
    p->guardDv = 0.45f;
    p->guardTau = 2.0f;
    p->dvTau = 2.0f;
    p->biasTau = 2.0f;
    // the disagreement trips only with the thrust asking for the same way the accelerometer's surplus goes. On the real
    // good holds (030646 holds 2 and 3, 201850 engagement 1) |dvLeak| peaks at 0.92 m/s with the thrust at hover: 7
    // false trips at 0.45. With 0.5 m/s^2 of the 1 s mean command none trips and the joint peak min(|dv| / 0.45, |cmd|
    // / 0.5) is 0.68 of a trip. The sign runaway of the host sim (sign 0.5 and 1.5) pushes the climb thrust: caught at
    // 1.3-2.3 s with the true height at most 1.07 m (8 seeds). 0.8 lets it reach 1.5 m, 0.4 leaves
    // 0.83 of a trip on the holds
    p->guardCmdTau = 1.0f;
    p->guardDvAcc = 0.5f;
    p->guardThrAcc = 1.0f;
    p->guardLowDz = 0.15f;
    p->guardTime = 0.5f;
    p->blindLandMax = 6.0f;
}

/* ---------------------------------------------------------------- estimator */

float altLoopAccOffset(const altLoopParams_t *p, float throttle)
{
    // the accelerometer reads below 1 g with the motors on: add back what it misses
    return p->accThrK * maxf(0.0f, throttle - p->accThrKnee);
}

static void estReset(altLoopEst_t *e, float z, const altLoopParams_t *p)
{
    e->x[0] = z;
    e->x[1] = 0.0f;
    memset(e->P, 0, sizeof(e->P));
    e->P[0][0] = sq(p->fixSigma);
    e->P[1][1] = sq(0.2f);
    e->P[2][2] = sq(0.5f);
    for (int i = 0; i < ALT_LOOP_HIST_LEN; i++) {
        e->histZ[i] = z;
    }
}

void altLoopEstPredict(altLoopEst_t *e, const altLoopParams_t *p, float accUp, float throttle, float dt, uint32_t nowUs)
{
    if (e->external) {
        return;
    }
    const float a = accUp + altLoopAccOffset(p, throttle) - e->x[2];
    e->x[0] += e->x[1] * dt + 0.5f * a * dt * dt;
    e->x[1] += a * dt;

    // P = F P F' + Q, F = [1 dt -dt^2/2; 0 1 -dt; 0 0 1]
    const float h = -0.5f * dt * dt;
    float FP[3][3];
    for (int j = 0; j < 3; j++) {
        FP[0][j] = e->P[0][j] + dt * e->P[1][j] + h * e->P[2][j];
        FP[1][j] = e->P[1][j] - dt * e->P[2][j];
        FP[2][j] = e->P[2][j];
    }
    for (int i = 0; i < 3; i++) {
        e->P[i][0] = FP[i][0] + dt * FP[i][1] + h * FP[i][2];
        e->P[i][1] = FP[i][1] - dt * FP[i][2];
        e->P[i][2] = FP[i][2];
    }
    const float qa = sq(p->accNoise);
    e->P[0][0] += qa * dt * dt * dt / 3.0f;
    e->P[0][1] += qa * dt * dt * 0.5f;
    e->P[1][0] += qa * dt * dt * 0.5f;
    e->P[1][1] += qa * dt;
    e->P[2][2] += sq(p->biasNoise) * dt;
    // the offset model is only so good: the bias wanders with the (slow) throttle above the knee
    e->thrSlow += (throttle - e->thrSlow) * dt / (0.3f + dt);
    const float off = maxf(0.0f, e->thrSlow - p->accThrKnee);
    e->P[2][2] += sq(p->accThrKSigma) * fabsf(off - e->offPrev);
    e->offPrev = off;
    if (p->biasSigmaMax > 0.0f && e->P[2][2] > sq(p->biasSigmaMax)) {
        // a throttle swing must not make the bias (and through it the climb rate) a free variable of the next fix
        const float k = p->biasSigmaMax / sqrtf(e->P[2][2]);
        e->P[2][2] = sq(p->biasSigmaMax);
        e->P[0][2] *= k; e->P[2][0] *= k;
        e->P[1][2] *= k; e->P[2][1] *= k;
    }

    e->head = (e->head + 1) & HIST_MASK;
    e->histZ[e->head] = e->x[0];
    e->histUs[e->head] = nowUs;
    if (e->count < ALT_LOOP_HIST_LEN) {
        e->count++;
    }
}

// newest history entry at or before t; -1 when t is older than the history
static int estFind(const altLoopEst_t *e, uint32_t t)
{
    for (int i = 0; i < e->count; i++) {
        const int k = (e->head - i) & HIST_MASK;
        if ((int32_t)(e->histUs[k] - t) <= 0) {
            return k;
        }
    }
    return -1;
}

// apply a correction dx made at history entry j: carried through the model to every later entry and the present
static void estCorrect(altLoopEst_t *e, const float dx[3], int j)
{
    const uint32_t tj = e->histUs[j];
    for (int k = j;; k = (k + 1) & HIST_MASK) {
        const float T = (int32_t)(e->histUs[k] - tj) * 1e-6f;
        e->histZ[k] += dx[0] + T * dx[1] - 0.5f * T * T * dx[2];
        if (k == e->head) {
            break;
        }
    }
    const float T = (int32_t)(e->histUs[e->head] - tj) * 1e-6f;
    e->x[0] += dx[0] + T * dx[1] - 0.5f * T * T * dx[2];
    e->x[1] += dx[1] - T * dx[2];
    e->x[2] += dx[2];
}

// scalar update of component m; returns false when gated out (gate <= 0: no gate)
// (freezeBias: the bias is left alone, a consider-style update)
static bool estUpdate(altLoopEst_t *e, int m, float innov, float R, float gate, bool freezeBias, float dx[3])
{
    const float S = e->P[m][m] + R;
    if (gate > 0.0f && sq(innov) > sq(gate) * S) {
        return false;
    }
    float K[3], Pm[3];
    for (int i = 0; i < 3; i++) {
        K[i] = e->P[i][m] / S;
        Pm[i] = e->P[m][i];
    }
    if (freezeBias) {
        K[2] = 0.0f;
    }
    for (int i = 0; i < 3; i++) {
        dx[i] = K[i] * innov;
        for (int j = 0; j < 3; j++) {
            e->P[i][j] -= K[i] * Pm[j];
        }
    }
    if (freezeBias) {
        e->P[2][0] = e->P[0][2];
        e->P[2][1] = e->P[1][2];
    }
    return true;
}

static void estClampBias(altLoopEst_t *e, const altLoopParams_t *p)
{
    e->x[2] = clampf(e->x[2], -p->biasMax, p->biasMax);
}

// the error budget of the IMU's prediction T s after the last fused fix (altLoopParams_t gateVel)
static float fixBudget(const altLoopParams_t *p, float T)
{
    return sq(p->fixSigma) + sq(p->gateVel * T) + sq(0.5f * p->gateAcc * T * T);
}

static void estRefuse(altLoopEst_t *e, float innov, float gap)
{
    if (e->rejectRun == 0) {
        e->runMin = e->runMax = innov;
        e->gapAtRun = gap;
    } else {
        e->runMin = minf(e->runMin, innov);
        e->runMax = maxf(e->runMax, innov);
    }
    e->rejected++;
    if (e->rejectRun < UINT8_MAX) {
        e->rejectRun++;
    }
}

// a fix at history entry j. On the ground (and for the first fix) as before: a gate on the filter's P, and a run of
// refused fixes resets the axis to the fix. In flight (e->strict), the 20261203_030646 lessons: a VIO zigzag of 5-16 cm
// per frame went through a gate on a P that throttle swings had inflated, whipped the bias between its limits and the
// climb rate 2-3 m/s off the accelerometer's; a run of refused fixes would have moved the quad wherever the vision
// said. So the gate's variance is capped by the IMU's error budget (fixBudget), which stops opening while fixes are
// being refused (the vision is there and disagrees: no reason to believe it more); one fix moves the climb rate and
// the bias by little; a run of refused fixes is a new position only when they agree and the step is small. Otherwise
// they stay refused, the fixes time out and the loops brake and land without them.
static bool estFix(altLoopEst_t *e, const altLoopParams_t *p, float z, int j, float R, uint32_t captureUs,
                   uint32_t nowUs)
{
    if (e->external) {
        return false;
    }
    const float innov = z - e->histZ[j];
    e->lastInnov = innov;
    e->lastRxUs = nowUs;
    float dx[3] = { innov, 0.0f, 0.0f };
    const bool strict = e->strict && e->initialised && p->gateVel > 0.0f;
    const float gap = clampf((int32_t)(captureUs - e->lastFixCapUs) * 1e-6f, 0.0f, 2.0f);
    bool reset = !e->initialised;
    if (!reset && e->rejectRun >= REJECT_RUN_RESET) {
        reset = !strict || (fabsf(innov) <= p->reanchorMax &&
                            maxf(e->runMax, innov) - minf(e->runMin, innov) <= p->reanchorSpread);
    }
    if (reset) {
        // first fix, or the fixes disagree with the filter for long: take the fix's position
        estCorrect(e, dx, j);
        e->P[0][0] = R;
        e->P[0][1] = e->P[1][0] = 0.0f;
        e->P[0][2] = e->P[2][0] = 0.0f;
        e->initialised = true;
        e->rejectRun = 0;
        e->lastFixUs = nowUs;
        e->lastFixCapUs = captureUs;
        e->fused++;
        return true;
    }
    float S = e->P[0][0] + R;
    if (strict) {
        S = minf(e->P[0][0], fixBudget(p, e->rejectRun ? e->gapAtRun : gap)) + R;
    }
    if (p->fixGate > 0.0f && sq(innov) > sq(p->fixGate) * S) {
        estRefuse(e, innov, gap);
        return false;
    }
    estUpdate(e, 0, innov, R, 0.0f, false, dx);
    if (strict) {
        dx[1] = clampf(dx[1], -p->dvFixMax, p->dvFixMax);
        dx[2] = clampf(dx[2], -p->dbFixMax, p->dbFixMax);
    }
    estCorrect(e, dx, j);
    estClampBias(e, p);
    e->rejectRun = 0;
    e->lastFixUs = nowUs;
    e->lastFixCapUs = captureUs;
    e->fused++;
    return true;
}

static void estZupt(altLoopEst_t *e, const altLoopParams_t *p, bool freezeBias)
{
    float dx[3];
    if (e->external) {
        return;
    }
    if (e->count && estUpdate(e, 1, -e->x[1], sq(p->zuptSigma), 0.0f, freezeBias, dx)) {
        estCorrect(e, dx, e->head);
        estClampBias(e, p);
    }
}

/* ------------------------------------------------------------ hover thrust */

float altLoopHoverPredictAcc(const altLoopParams_t *p, float hover, float thrust)
{
    return G * (powf(maxf(thrust, 0.0f) / hover, p->thrExpo) - 1.0f);
}

void altLoopHoverFuse(altLoopHover_t *h, const altLoopParams_t *p, float acc, float thrust, float dt)
{
    h->var += sq(p->hoverNoise) * dt * dt;

    const float rp = powf(maxf(thrust, 0.0f) / h->thr, p->thrExpo);
    const float H = -G * p->thrExpo * rp / h->thr;
    const float innovVar = H * H * h->var + h->accVar;
    const float innov = acc - G * (rp - 1.0f);
    const float K = h->var * H / innovVar;
    const float ratio = sq(innov) / (sq(HOVER_GATE) * innovVar);

    float residual = innov;
    if (ratio < 1.0f) {
        h->thr = clampf(h->thr + K * innov, p->hoverMin, p->hoverMax);
        h->var = clampf((1.0f - K * H) * h->var, 1e-10f, 1.0f);
        residual = acc - altLoopHoverPredictAcc(p, h->thr, thrust);
    } else if (fabsf(h->ratioLpf) > 0.2f) {
        // a large offset (hover far from the guess): let it converge instead of rejecting everything
        h->var += 1e3f * sq(p->hoverNoise) * dt * dt;
    }

    const float aLpf = dt / (HOVER_LPF_TAU + dt);
    const float signedRatio = clampf(innov >= 0.0f ? ratio : -ratio, -10.0f, 10.0f);
    h->ratioLpf += aLpf * (signedRatio - h->ratioLpf);
    h->residualLpf += aLpf * (residual - h->residualLpf);

    const float aNoise = dt / (HOVER_NOISE_TAU + dt);
    const float resNoBias = residual - h->residualLpf;
    h->accVar = clampf((1.0f - aNoise) * h->accVar + aNoise * (sq(resNoBias) + H * H * h->var), 1.0f, 400.0f);
}

/* -------------------------------------------------------------- controller */

static float thrustForAcc(const altLoopCore_t *c, float accSp, float cosTilt)
{
    const float base = maxf(1.0f + accSp / G, 0.05f);
    const float vertical = c->hover.thr * powf(base, 1.0f / c->p.thrExpo);
    return vertical / maxf(cosTilt, 0.7f);
}

static float accForThrust(const altLoopCore_t *c, float thrust, float cosTilt)
{
    return altLoopHoverPredictAcc(&c->p, c->hover.thr, thrust * maxf(cosTilt, 0.7f));
}

// climb-rate loop: vzSp in, throttle out
static float controlVz(altLoopCore_t *c, float vzSp, float cosTilt, float dt)
{
    const altLoopParams_t *p = &c->p;
    c->vzSp = vzSp;
    const float err = vzSp - c->est.x[1];
    const float accSp = p->kpVz * err + c->integ;
    const float accSpC = clampf(accSp, -p->accMaxDown, c->accUpCap);
    const float thr = thrustForAcc(c, accSpC, cosTilt);
    const float thrC = clampf(thr, p->thrMin, p->thrMax);
    const bool saturated = thrC != thr || accSpC != accSp;
    if (saturated) {
        c->flags |= ALT_FLAG_SATURATED;
    }
    // anti-windup: no integration further into a limit
    if (!(saturated && ((err > 0.0f) == (accSp > 0.0f)))) {
        c->integ = clampf(c->integ + p->kiVz * err * dt, -p->accMaxDown, c->accUpCap);
    }
    return thrC;
}

static float vzForZ(const altLoopCore_t *c, float zRef, float vzFf)
{
    return clampf(c->p.kpZ * (zRef - c->est.x[0]) + vzFf, -c->p.vzMaxDown, c->p.vzMaxUp);
}

// start flying at the present thrust: the integrator takes whatever the hover estimate misses
static void bumpless(altLoopCore_t *c, float thrust, float cosTilt, float vzSp)
{
    c->integ = clampf(accForThrust(c, thrust, cosTilt) - c->p.kpVz * (vzSp - c->est.x[1]),
                      -c->p.accMaxDown, c->p.accMaxUp);
}

/* -------------------------------------------------------------------- core */

void altLoopCoreInit(altLoopCore_t *c, const altLoopParams_t *p)
{
    memset(c, 0, sizeof(*c));
    c->p = *p;
    estReset(&c->est, 0.0f, p);
    c->hover.thr = p->hoverInit;
    c->hover.var = sq(0.1f);
    c->hover.accVar = 5.0f;
    c->state = ALT_STATE_OFF;
    c->accUpCap = p->accMaxUp;
}

void altLoopCoreCommand(altLoopCore_t *c, bool engage, bool land, float zRef, float vzFf, uint32_t nowUs)
{
    c->cmdEngage = engage;
    c->cmdLand = land;
    c->cmdZRef = zRef;
    c->cmdVzFf = vzFf;
    c->cmdRxUs = nowUs;
    c->cmdSeen = true;
    if (!engage) {
        c->engageLatch = false;     // the host let go: a new engage may start again
    }
}

// |x| < lim, false for NaN and infinity whatever the compiler's fast-math assumes (lim > 0)
static bool within(float x, float lim)
{
    uint32_t u, l;
    memcpy(&u, &x, sizeof(u));
    memcpy(&l, &lim, sizeof(l));
    return (u & 0x7fffffffu) < l;
}

bool altLoopCoreFix(altLoopCore_t *c, float z, uint32_t captureUs, float sigma, uint32_t nowUs)
{
    altLoopEst_t *e = &c->est;
    const altLoopParams_t *p = &c->p;
    const float R = sq(sigma > 0.0f ? sigma : p->fixSigma);
    if (!e->count && !e->external) {
        return false;
    }
    const int j = e->external ? 0 : estFind(e, captureUs);
    if (j < 0) {
        e->rejected++;
        return false;
    }
    e->lastFixDelay = (int32_t)(nowUs - captureUs) * 1e-6f;
    // the floor as the camera sees it, and lift-off evidence from the camera itself (the estimate is held on the floor
    // until lift-off)
    if (c->state == ALT_STATE_GROUND) {
        c->zFloorFix += (z - c->zFloorFix) * 0.2f;
        // (fixAbove on the floor: the fixes in a row, since it is engaged, that the estimate agrees with)
        c->fixAbove = !within(z - e->x[0], EST_VALID_DZ) ? 0 : (c->fixAbove < UINT8_MAX ? c->fixAbove + 1 : UINT8_MAX);
    } else if ((c->state == ALT_STATE_TAKEOFF || (c->state == ALT_STATE_FLY && c->takeoffUnsure)) &&
               z - maxf(c->zFloorFix, c->zGround) > LIFTOFF_FIX_DZ) {
        // (the floor: the higher of the camera's and the estimate's, which has seen more fixes)
        c->fixAbove++;
    } else {
        c->fixAbove = 0;
    }
    if (c->failsafe & ALT_FS_GUARD) {
        e->rejected++;      // the estimate was caught out by the physics: the vision is not trusted again this flight
        return false;
    }
    if (e->strict && e->initialised) {
        // a height the room does not have: the floor (as the camera saw it before the take-off) and the ceiling
        const bool under = z < c->zGround - p->floorMargin;
        const bool over = p->ceiling > 0.0f && z > c->zGround + p->ceiling + 0.1f;
        if (under || over) {
            e->lastRxUs = nowUs;
            estRefuse(e, z - (e->external ? e->x[0] : e->histZ[j]), clampf((int32_t)(captureUs - e->lastFixCapUs) * 1e-6f, 0.0f, 2.0f));
            e->runMin = -1e3f;  // never a re-anchor
            return false;
        }
    }
    if (e->external) {
        // the checks above are the loop's policy; the estimator is the glue's
        return e->extFix ? e->extFix(e->extCtx, z, captureUs, sigma, nowUs) : false;
    }
    return estFix(e, p, z, j, R, captureUs, nowUs);
}

// the estimate is one the fixes agree with: fused lately, none refused since, the last one near it
static bool estValid(const altLoopCore_t *c, bool fixOk, float vzMax)
{
    const altLoopEst_t *e = &c->est;
    return fixOk && e->rejectRun == 0 && within(e->x[0], EST_VALID_Z) && within(e->x[1], vzMax) &&
           within(e->x[2], 2.0f * c->p.biasMax + 1.0f) && within(e->lastInnov, EST_VALID_DZ);
}

bool altLoopCoreActive(const altLoopCore_t *c)
{
    return c->state != ALT_STATE_OFF;
}

static void setState(altLoopCore_t *c, altLoopState_e s)
{
    c->state = s;
    c->takeoffUnsure = false;
    c->stateTime = 0.0f;
    c->contactTime = 0.0f;
    c->fixAbove = 0;
    c->impactTime = 0.0f;
    c->vzFree = c->zFree = 0.0f;
    c->blindTime = 0.0f;
}

static void disengage(altLoopCore_t *c)
{
    setState(c, ALT_STATE_OFF);
    c->failsafe = 0;
    c->guard = ALT_GUARD_NONE;
    c->engageLatch = true;
    c->integ = 0.0f;
    c->takeoffWindow = c->takeoffAbort = c->takeoffUnsure = false;
}

// touchdown while descending: thrust below hover without descent for landTime, or an impact near the floor followed
// by stillness (blind: the impact alone, the climb rate is dead reckoning)
static bool touchdown(altLoopCore_t *c, float cosTilt, bool nearFloor, bool blind, float dt)
{
    const altLoopParams_t *p = &c->p;
    const float vz = c->est.x[1];
    // commanded down with thrust well below hover, yet not descending: the floor holds it
    const bool lowThrust = c->thrOut * maxf(cosTilt, 0.7f) <= p->landThrFrac * c->hover.thr;
    const bool notDescending = vz > -p->landVzTol;
    // the floor carries it: below hover thrust the air would pull it down (pred < 0), the floor holds the
    // acceleration near zero. Needs no climb rate, so it also works on a blind (vision lost) landing.
    const float pred = altLoopHoverPredictAcc(p, c->hover.thr, c->thrLag * maxf(cosTilt, 0.7f));
    const bool floorPush = nearFloor && pred < -0.3f && c->accFloorLpf - pred > maxf(0.3f, -0.5f * pred);
    if (c->accImpactLpf > p->impactAcc && c->vzSlow < -0.1f && nearFloor) {
        c->impactTime = IMPACT_WINDOW_S;
    }
    if (c->impactTime > 0.0f) {
        c->impactTime -= dt;
        // blind, the climb rate is dead reckoning: 20261203_201850 engagement 3 hit the floor at 161.66 s with the
        // estimate still at -1 m/s (-0.15..-0.27 after the spike), never called it down, and ran the motors at 92 %
        // of hover on the floor for 2.6 s
        if (blind || fabsf(vz) < 2.0f * p->landVzTol) {
            c->contactTime += dt * (p->landTime / IMPACT_STILL_S);
        }
    } else if ((lowThrust && notDescending && nearFloor) || floorPush) {
        // (near the floor only: at the top of an overshoot the loop also asks for little thrust and the climb rate
        // passes zero; a touchdown there stops the motors in the air - HIL 20261203)
        c->contactTime += dt;
    } else {
        c->contactTime = maxf(0.0f, c->contactTime - 2.0f * dt);
    }
    if (c->contactTime > 0.0f) {
        c->flags |= ALT_FLAG_CONTACT;
    }
    return c->contactTime >= p->landTime;
}

// the estimate was caught out by the physics: land blind on the accelerometer's own climb rate, never trusting this
// flight's vision again (ALT_FS_GUARD is latched: no recovery from the landing)
static void guardTrip(altLoopCore_t *c, altLoopGuard_e why)
{
    c->failsafe |= ALT_FS_GUARD;
    c->guard = why;
    // the climb rate: never less than the accelerometer's, or than the estimate's without what the fixes did to it
    // lately (a climb under-read is what flies into the ceiling; an over-read lands it sooner, in the blind band)
    c->est.x[1] = maxf(c->est.x[1], maxf(c->est.x[1] + c->dvLeak, c->vzImu));
    c->est.x[2] = c->biasSlow;
    c->est.P[1][1] = maxf(c->est.P[1][1], sq(0.3f));
}

// the guards, in the air: the estimate against the accelerometer, the thrust and the room
static void guards(altLoopCore_t *c, const altLoopInput_t *in, float dt)
{
    const altLoopParams_t *p = &c->p;
    const altLoopEst_t *e = &c->est;
    const bool air = c->state == ALT_STATE_FLY || c->state == ALT_STATE_LAND;
    // the accelerometer's own climb rate: a leaky integral (its start and the bias error fade in guardTau); the bias
    // of the last second (low-pass, held at a limit or after the trip): what the fixes did to it shows in dvLeak, and
    // the blind landing after a trip starts from it
    if (!(c->failsafe & ALT_FS_GUARD) && fabsf(e->x[2]) < 0.95f * p->biasMax) {
        c->biasSlow += (e->x[2] - c->biasSlow) * dt / (p->biasTau + dt);
    }
    c->airTime = air ? c->airTime + dt : 0.0f;
    if (c->state == ALT_STATE_TAKEOFF) {
        c->vzImu = c->vzFree;
        c->dvLeak = 0.0f;
    } else if (air && p->guardTau > 0.0f) {
        // (with the estimate's bias: in flight the fixes move it slowly, dbFixMax)
        const float a = in->accUp + altLoopAccOffset(p, c->thrLag) - e->x[2];
        c->vzImu += (a - c->vzImu / p->guardTau) * dt;
        // what the fixes did to the climb rate, directly and through the bias (against its last second's value),
        // against the accelerometer
        c->dvLeak += (a + e->x[2] - c->biasSlow) * dt - (e->x[1] - c->vzEstPrev) - c->dvLeak * dt / p->dvTau;
        if (c->airTime < 1.5f) {
            c->dvLeak = 0.0f;       // the lift-off's corrections: the estimate converges on the fixes
            c->biasSlow = e->x[2];
        }
    } else {
        c->vzImu = c->dvLeak = 0.0f;
    }
    c->vzEstPrev = e->x[1];
    c->est.strict = air && c->airTime > 1.0f;
    // no climb thrust near the ceiling
    const bool nearCeiling = p->ceiling > 0.0f && e->x[0] > c->zGround + p->ceiling - 2.0f * p->ceilingMargin;
    c->accUpCap = nearCeiling ? 0.0f : p->accMaxUp;
    // held up with a thrust that cannot hold it (under 3/4 of hover, the accelerometer far over what that thrust
    // gives): the floor carries it, wherever the estimate puts it (HIL 20261203 f34f1947_sign: 19 s on the floor at
    // half hover, the estimate at 0.33 m on the fixes of a height that read the wrong way, and the hover learnt there)
    const float pred = altLoopHoverPredictAcc(p, c->hover.thr, c->thrLag * maxf(in->cosTilt, 0.7f));
    c->supportTime = air && pred < -2.5f && c->accFloorLpf - pred > -0.5f * pred ? c->supportTime + dt : 0.0f;
    // what the thrust asks of the climb (PUSH: now; the disagreement's vote: its last guardCmdTau)
    const float aCmd = accForThrust(c, c->thrOut, in->cosTilt);
    c->accCmdLpf = air ? c->accCmdLpf + (aCmd - c->accCmdLpf) * dt / (p->guardCmdTau + dt) : 0.0f;
    if (!air || (c->failsafe & ALT_FS_GUARD) || c->airTime < 0.5f || c->takeoffUnsure) {
        c->pushTime = 0.0f;
        return;
    }
    // climb thrust while the estimate says it is too low (landing: any): 20261203_030646 at 29.2 s flew hover x 1.41
    // for 0.8 s on an estimate under the floor
    const bool low = c->state == ALT_STATE_LAND || c->cmdZRef - e->x[0] > p->guardLowDz;
    c->pushTime = aCmd > p->guardThrAcc && low ? c->pushTime + dt : 0.0f;
    // the accelerometer of this airframe disagrees with good vision by up to 0.9 m/s of dvLeak while the thrust sits at
    // hover (20261203_030646 holds, 201850 engagement 1: the quad landed on a steady hover); a runaway on bad fixes has
    // the thrust push the same way the accelerometer's surplus goes. So the disagreement trips with the thrust's vote
    const bool dvVote = p->guardDvAcc <= 0.0f ||
                        (c->dvLeak * c->accCmdLpf > 0.0f && fabsf(c->accCmdLpf) > p->guardDvAcc);
    if (p->guardVz > 0.0f && c->vzImu > p->guardVz) {
        guardTrip(c, ALT_GUARD_CLIMB);
    } else if (p->guardDv > 0.0f && fabsf(c->dvLeak) > p->guardDv && dvVote) {
        guardTrip(c, ALT_GUARD_DISAGREE);
    } else if (p->guardTime > 0.0f && c->pushTime > p->guardTime) {
        guardTrip(c, ALT_GUARD_PUSH);
    } else if (e->x[0] < c->zGround - p->floorMargin || c->supportTime > SUPPORT_TRIP_S) {
        guardTrip(c, ALT_GUARD_FLOOR);
    } else if (p->ceiling > 0.0f && e->x[0] > c->zGround + p->ceiling - p->ceilingMargin) {
        guardTrip(c, ALT_GUARD_CEILING);
    }
}

// every take-off attempt starts from the configured hover guess or a higher one learnt in flight: what a failed
// attempt made of it is not reused (20261211_083544: the second started at 0.27 and was called off at 0.34)
static void hoverGuessAgain(altLoopCore_t *c)
{
    if (c->hover.thr < c->p.hoverInit) {
        c->hover.thr = c->p.hoverInit;
        c->hover.var = sq(0.1f);
    }
}

float altLoopCoreUpdate(altLoopCore_t *c, const altLoopInput_t *in)
{
    const altLoopParams_t *p = &c->p;
    altLoopEst_t *e = &c->est;
    const float dt = in->dt;
    const bool active = c->state != ALT_STATE_OFF;

    // the thrust the motors produced (lagged command): drives the accelerometer offset and the hover filter
    const float thrApplied = active ? c->thrOut : in->throttleRx;
    c->thrLag += (thrApplied - c->thrLag) * dt / (p->motorTau + dt);

    altLoopEstPredict(e, p, in->accUp, c->thrLag, dt, in->nowUs);
    const float comp = altLoopAccOffset(p, c->thrLag) - e->x[2];
    c->accCorr = in->accUp + comp;
    c->accImpactLpf += (c->accCorr - c->accImpactLpf) * dt / (0.005f + dt);
    c->vzSlow += (e->x[1] - c->vzSlow) * dt / (0.05f + dt);
    c->accFloorLpf += (c->accCorr - c->accFloorLpf) * dt / (0.05f + dt);

    const bool cmdOk = c->cmdSeen && (int32_t)(in->nowUs - c->cmdRxUs) < (int32_t)(p->cmdTimeout * 1e6f);
    const bool fixOk = e->initialised && (int32_t)(in->nowUs - e->lastFixUs) < (int32_t)(p->fixTimeout * 1e6f);
    // the take-off's own, shorter, timeout (spooling up and in the take-off window)
    const bool fixGap = p->takeoffFixTimeout > 0.0f &&
                        (int32_t)(in->nowUs - e->lastFixUs) > (int32_t)(p->takeoffFixTimeout * 1e6f);

    c->flags = 0;
    c->stateTime += dt;
    const bool nearFloor = !fixOk || e->x[0] - c->zGround < 0.15f;

    // engage / disengage
    if (c->state == ALT_STATE_OFF) {
        if (in->armed && in->modeOk && cmdOk && c->cmdEngage && !c->engageLatch && e->initialised) {
            if (in->throttleRx > p->takeoffStart * c->hover.thr && !in->rxFailsafe) {
                // engaged in the air: carry on from the pilot's thrust (never onto an estimate the fixes do not
                // back: the engage waits)
                if (estValid(c, fixOk, EST_VALID_VZ_AIR)) {
                    c->zRef = e->x[0];
                    const float vzSp = vzForZ(c, c->cmdZRef, c->cmdVzFf);
                    bumpless(c, in->throttleRx, in->cosTilt, vzSp);
                    c->thrOut = in->throttleRx;
                    setState(c, ALT_STATE_FLY);
                }
            } else {
                c->zGround = c->zFloorFix = e->x[0];
                c->thrOut = 0.0f;
                setState(c, ALT_STATE_GROUND);
            }
        }
    } else if (!in->armed || !in->modeOk || (cmdOk && !c->cmdEngage)) {
        disengage(c);       // disarmed, the pilot left ANGLE, or the host let go
    }

    // failsafe causes, latched until disengaged
    if (c->state != ALT_STATE_OFF) {
        const bool airborne = c->state == ALT_STATE_FLY || c->state == ALT_STATE_LAND;
        if (!cmdOk) {
            c->failsafe |= ALT_FS_CMD;
        }
        if (!fixOk && airborne) {
            c->failsafe |= ALT_FS_FIX;      // (on the floor or spooling up a vision gap only stops the take-off)
            if (e->strict && e->rejectRun >= REJECT_RUN_RESET && !(c->failsafe & ALT_FS_GUARD)) {
                guardTrip(c, ALT_GUARD_VISION);     // refused, not gone: no recovery onto that vision
            }
        }
        if (in->rxFailsafe) {
            c->failsafe |= ALT_FS_RX;
        }
        // the take-off window (lift-off .. the commanded height reached + takeoffSettle): the hover thrust and the
        // climb rate are not settled yet, and a hold on the estimate alone climbs away blind (HIL 20261210 zig1, tk1:
        // the ceiling within 2 s of the last fix). No fused fix for takeoffFixTimeout there: down at once, latched
        if (c->state == ALT_STATE_FLY && c->takeoffWindow) {
            if (c->takeoffSettled > 0.0f || e->x[0] >= c->cmdZRef - 0.05f) {
                c->takeoffSettled += dt;
            }
            if (c->takeoffSettled > p->takeoffSettle || c->cmdLand) {
                c->takeoffWindow = false;
            } else if (p->takeoffFixTimeout > 0.0f &&
                       (int32_t)(in->nowUs - e->lastFixUs) > (int32_t)(p->takeoffFixTimeout * 1e6f)) {
                c->failsafe |= ALT_FS_FIX;
                c->takeoffAbort = true;
                c->takeoffWindow = false;
            }
        }
    }
    guards(c, in, dt);

    // zero climb rate while on the floor
    // zero climb rate while on the floor, through the take-off until the camera sees the lift-off; near hover
    // thrust the bias is left alone (a lift-off the camera has not seen yet must not become bias)
    const bool idleOnFloor = c->state == ALT_STATE_OFF &&
                             (!in->armed || (in->throttleRx < 0.3f * c->hover.thr && fabsf(c->accCorr) < 2.0f));
    const bool onFloor = c->state == ALT_STATE_GROUND || c->state == ALT_STATE_TAKEOFF || idleOnFloor;
    if (onFloor) {
        estZupt(e, p, c->state == ALT_STATE_TAKEOFF && c->thrOut > p->zuptBiasFrac * c->hover.thr);
    }

    switch (c->state) {
    case ALT_STATE_OFF:
        c->thrOut = in->throttleRx;
        if (idleOnFloor) {
            c->zGround = e->x[0];
        }
        break;

    case ALT_STATE_GROUND:
        c->thrOut = 0.0f;
        c->integ = 0.0f;
        c->zGround += (e->x[0] - c->zGround) * dt / (0.5f + dt);
        if (c->failsafe) {
            c->disarmRequest = true;    // a dead link on the floor: nothing to land, stop the motors
        } else if (cmdOk && fixOk && !c->cmdLand && c->cmdZRef > c->zGround + p->takeoffDz &&
                   (c->touchdowns == 0 || c->stateTime > 1.0f) && !fixGap && c->fixAbove >= GROUND_FIXES && !c->takeoffHold &&
                   estValid(c, fixOk, EST_VALID_VZ) && within(e->x[0] - c->zFloorFix, EST_VALID_DZ)) {
            // after a touchdown the floor's height settles first (zGround lags 0.5 s): a touchdown called in the
            // air must not start a take-off from up there
            hoverGuessAgain(c);
            c->thrOut = p->takeoffStart * c->hover.thr;
            setState(c, ALT_STATE_TAKEOFF);
        }
        break;

    case ALT_STATE_TAKEOFF: {
        // the camera calls the lift-off: without its fixes (none fused for takeoffFixTimeout) the ramp waits, and
        // where it may be up unseen (the accelerometer is not asked any more) it comes down at once
        const bool blindUp = fixGap && c->zFree < 0.0f;
        if (c->failsafe || c->cmdLand || !fixOk || blindUp) {
            // past the thrust that can lift it, it may be in the air before the lift-off is seen (the fixes come
            // late, or not at all with the host gone): never stop the motors there. Come down as from FLY, blind
            // without the camera; the touchdown stops it (and disarms on a failsafe). A vision gap alone under
            // the slow ramp's thrust goes back to idle and may start again
            const float liftFrac = (c->failsafe || c->cmdLand || blindUp) ? p->liftoffThrFrac : p->takeoffSlowFrac;
            if (c->thrOut * maxf(in->cosTilt, 0.7f) >= liftFrac * c->hover.thr) {
                c->failsafe |= ALT_FS_FIX;     // the estimate was held on the floor through the take-off: blind
                if (blindUp && fixOk) {
                    c->takeoffAbort = true;     // down under the thrust the floor last carried it at, latched
                }
                bumpless(c, c->thrOut, in->cosTilt, -p->landVz);
                setState(c, ALT_STATE_LAND);
                break;
            }
            c->thrOut = 0.0f;
            setState(c, ALT_STATE_GROUND);      // a vision gap before lift-off: back to idle, it may start again
            break;
        }
        // the accelerometer, once the thrust could lift it (liftoffThrFrac of the hover estimate: a fresh boot's
        // guess may be a quarter too high, and then it leaves the floor well below the guess; further below, the
        // offset model's error would integrate into a fake climb): a lift-off shows here before the camera, 100-200 ms
        // late. Its call is provisional (takeoffUnsure) until the camera confirms; zFree < 0: it cried wolf in this
        // attempt and is not asked again
        const float cosT = maxf(in->cosTilt, 0.7f);
        const bool accAsked = c->zFree >= 0.0f;
        bool rising = false;
        if (accAsked && c->thrOut * cosT >= p->liftoffThrFrac * c->hover.thr) {
            c->vzFree = maxf(c->vzFree + c->accCorr * dt, 0.0f);     // the floor: it cannot sink
            c->zFree = c->vzFree > 0.0f ? c->zFree + c->vzFree * dt : 0.0f;      // (the height of the present climb)
            rising = c->vzFree > 0.0f;
        } else if (accAsked) {
            c->vzFree = c->zFree = 0.0f;
        } else {
            // (without the estimate's bias: the fixes of a late camera move it)
            const float acc = c->accCorr + e->x[2];
            c->vzFree += (acc - c->accRef - c->vzFree / CAM_RAMP_TAU) * dt;
            c->accRef += (acc - c->accRef) * dt / (CAM_RAMP_REF_TAU + dt);
            rising = c->vzFree > CAM_RAMP_VZ;
        }
        if (!rising) {
            c->thrLiftoff = c->thrLag * cosT;    // the floor still carried it at this thrust
        }
        // (taken back, the hover guess stays what the lift-off left: the ramp and its ceiling go by the configured one)
        const float hoverRef = accAsked ? c->hover.thr : maxf(c->hover.thr, p->hoverInit);
        const float cap = p->thrMax < 1.5f * hoverRef ? p->thrMax : 1.5f * hoverRef;
        if (!fixGap && (accAsked || !rising)) {
            // (after a lift-off taken back the camera may only be late, 20261211 HIL turn1: slowly from its thrust)
            const float ramp = accAsked && c->thrOut < p->takeoffSlowFrac * c->hover.thr ? p->takeoffRamp : p->takeoffRampSlow;
            c->thrOut = clampf(c->thrOut + ramp * hoverRef * dt, 0.0f, cap);
        }
        const bool rpmOk = c->rpmHover <= 0.0f || p->rpmLiftFrac <= 0.0f || in->rpm <= 0.0f ||
                           in->rpm >= p->rpmLiftFrac * c->rpmHover;
        // no lift-off is possible far below hover thrust: that keeps a drifting estimate from faking one
        const bool thrustOk = c->thrOut >= p->liftoffThrFrac * c->hover.thr;
        // the ceiling held without a lift-off (a battery that cannot, or held down): stop the motors, latched
        c->contactTime = c->thrOut >= cap ? c->contactTime + dt : 0.0f;
        if (c->contactTime > TAKEOFF_NOLIFT_S && c->fixAbove == 0) {
            c->failsafe |= ALT_FS_GUARD;
            c->guard = ALT_GUARD_PUSH;
            c->thrOut = 0.0f;
            setState(c, ALT_STATE_GROUND);
            break;
        }
        const bool accLift = accAsked && c->zFree > p->liftoffDz && c->vzFree > p->liftoffVz;
        const bool seen = c->fixAbove >= LIFTOFF_FIXES;
        if ((seen || accLift) && rpmOk && thrustOk) {
            if (!seen) {
                // the camera has not caught up: start from what the accelerometer says
                const float dx[3] = { c->zFree, c->vzFree, 0.0f };
                estCorrect(e, dx, e->head);
            }
            // it left the floor at about thrLiftoff: a hover guess above that (a fresh boot's) is too high, and the
            // position loop's thrust is scaled by it (HIL 20261210 tk3: +23 % at the hand-over, up to 0.46 m at
            // 0.7 m/s, then down onto the floor). Never cut far under the configured guess; seen by the camera alone
            // (the ramp went on until it flew) the guess is not left far under the thrust it flies at now either: a
            // weak battery's hover is above the guess, and the position loop's thrust would let it down again
            float lo = maxf(p->hoverMin, HOVER_CUT_FRAC * p->hoverInit), hi = c->hover.thr;
            if (seen) {
                lo = maxf(lo, c->thrLag * cosT - LIFTOFF_THR_BACK * p->hoverInit);
                hi = maxf(hi, minf(lo, p->hoverMax));
            }
            c->hover.thr = clampf(c->thrLiftoff, minf(lo, hi), hi);
            const float vzSp = vzForZ(c, c->cmdZRef, c->cmdVzFf);
            bumpless(c, c->thrOut, in->cosTilt, vzSp);
            // the bias learnt on the floor was at idle and the accelerometer offset model is only so good at
            // flight throttle: let the bias move again
            e->P[2][2] = maxf(e->P[2][2], sq(p->biasTakeoffSigma));
            e->P[1][1] = maxf(e->P[1][1], sq(0.3f));     // it has been climbing for a while: let the fixes say how fast
            c->liftoffs++;
            c->takeoffWindow = true;
            c->takeoffAbort = false;
            c->takeoffSettled = 0.0f;
            const uint8_t above = c->fixAbove;
            const float zAcc = c->zFree, vzAcc = c->vzFree;
            setState(c, ALT_STATE_FLY);
            c->fixAbove = above;
            if (!seen) {
                c->zFree = zAcc;        // the accelerometer's own climb goes on until the camera confirms,
                c->vzFree = vzAcc;
                c->accRef = e->x[2];    // on the bias of now: the fixes of a late camera move the estimate's
            }
            c->takeoffUnsure = !seen;      // the accelerometer's call: provisional until the camera confirms it
        } else {
            c->flags |= ALT_FLAG_LANDED;
        }
        break;
    }

    case ALT_STATE_FLY: {
        bool unsureUp = false;
        if (c->takeoffUnsure && !c->failsafe) {
            // the accelerometer called the lift-off: the camera confirms it, or, with its fixes there and none of
            // them above the floor for LIFTOFF_CONFIRM_S, it is still down (20261211_083544: 1.5 s and 3 s of "flight"
            // on the floor, the hover thrust learnt there). Back onto the ramp, by the camera alone from here
            c->vzFree += (c->accCorr + e->x[2] - c->accRef) * dt;
            c->zFree += c->vzFree * dt;
            if (c->zFree <= 0.0f) {
                c->zFree = 0.0f;                    // the floor
                c->vzFree = maxf(c->vzFree, 0.0f);
            }
            unsureUp = c->zFree > UNSURE_DZ;
            if (c->fixAbove >= 2) {
                // a late camera's fixes held the estimate on the floor through the climb, and the bias took the
                // rest: the climb rate and the bias are the accelerometer's of since the lift-off, the fixes say
                // how high
                const float dx[3] = { 0.0f, c->vzFree - e->x[1], c->accRef - e->x[2] };
                estCorrect(e, dx, e->head);
                c->takeoffUnsure = false;
            } else if (c->stateTime > (c->zFree > LIFTOFF_CONFIRM_DZ ? LIFTOFF_CONFIRM_MAX_S : LIFTOFF_CONFIRM_S) && !fixGap &&
                       e->x[1] < TAKEBACK_VZ) {
                c->liftoffs--;
                c->takeoffWindow = false;
                c->integ = 0.0f;
                const float thr = c->thrOut;
                setState(c, ALT_STATE_TAKEOFF);
                c->zFree = -1.0f;
                c->accRef = c->accFloorLpf + e->x[2];
                // never below the thrust it had: a camera that is only late must not drop a craft that flies
                c->thrOut = maxf(thr, maxf(c->thrLiftoff / maxf(in->cosTilt, 0.7f), p->takeoffStart * c->hover.thr));
                c->flags |= ALT_FLAG_LANDED;
                break;
            }
        }
        if (c->failsafe || c->cmdLand) {
            setState(c, ALT_STATE_LAND);
            c->thrOut = controlVz(c, -p->landVz, in->cosTilt, dt);
            break;
        }
        c->zRef = c->cmdZRef;
        const float vzSp = vzForZ(c, c->zRef, c->cmdVzFf);
        if (c->extOn && (int32_t)(in->nowUs - c->extUs) < 20000) {
            // the position loop flies the thrust; the climb-rate loop follows it for a bumpless hand-back
            c->vzSp = vzSp;
            c->thrOut = clampf(c->extThr, p->thrMin, minf(p->thrMax, thrustForAcc(c, c->accUpCap, in->cosTilt)));
            if (c->thrOut != c->extThr) {
                c->flags |= ALT_FLAG_SATURATED;
            }
            bumpless(c, c->thrOut, in->cosTilt, vzSp);
        } else {
            c->thrOut = controlVz(c, vzSp, in->cosTilt, dt);
        }
        if (c->takeoffUnsure) {
            // up to a height by the accelerometer alone, and no faster than it can be stopped there
            const float frac = clampf((unsureUp ? UNSURE_THR_DOWN : UNSURE_THR_UP) - UNSURE_THR_VZ * c->vzFree,
                                      UNSURE_THR_MIN, UNSURE_THR_UP);
            const float top = frac * c->thrLiftoff / maxf(in->cosTilt, 0.7f);
            if (c->thrOut > top) {
                c->thrOut = top;
                c->flags |= ALT_FLAG_SATURATED;
                bumpless(c, c->thrOut, in->cosTilt, vzSp);
            }
        }
        if (vzSp >= -0.05f) {
            c->contactTime = c->impactTime = 0.0f;
        } else if (touchdown(c, in->cosTilt, nearFloor, false, dt)) {
            c->touchdowns++;
            c->thrOut = 0.0f;
            setState(c, ALT_STATE_GROUND);
            break;
        }
        // learn hover thrust and rpm in steady flight (not while something holds it up)
        if (c->stateTime > 0.5f && c->supportTime <= 0.0f && !c->takeoffUnsure) {
            c->hover.sumAcc += c->accCorr;
            c->hover.sumThr += c->thrLag * maxf(in->cosTilt, 0.7f);
            if (++c->hover.n >= HOVER_DECIMATION) {
                altLoopHoverFuse(&c->hover, p, c->hover.sumAcc / c->hover.n, c->hover.sumThr / c->hover.n,
                                 dt * c->hover.n);
                c->hover.sumAcc = c->hover.sumThr = 0.0f;
                c->hover.n = 0;
            }
            if (in->rpm > 0.0f && fabsf(c->accCorr) < 1.0f && fabsf(e->x[1]) < 0.2f) {
                c->rpmHover = c->rpmHover > 0.0f ? c->rpmHover + (in->rpm - c->rpmHover) * dt / (1.0f + dt) : in->rpm;
            }
        }
        break;
    }

    case ALT_STATE_LAND:
        if (c->failsafe && !(c->failsafe & ~(ALT_FS_FIX | ALT_FS_CMD)) && fixOk && cmdOk && !c->cmdLand &&
            !c->takeoffAbort && (!(c->failsafe & ALT_FS_CMD) || c->stateTime < p->cmdRecover)) {
            // the camera and the host are back and the host never asked to land: fly on (the Mac recovers rather
            // than gives up). A host silent into the landing for longer than cmdRecover stays latched.
            c->failsafe = 0;
            c->blindTime = 0.0f;
            setState(c, ALT_STATE_FLY);
            c->thrOut = controlVz(c, vzForZ(c, c->cmdZRef, c->cmdVzFf), in->cosTilt, dt);
            break;
        }
        c->thrOut = controlVz(c, -p->landVz, in->cosTilt, dt);
        const bool blind = !fixOk || (c->failsafe & (ALT_FS_FIX | ALT_FS_GUARD));
        if (blind) {
            // blind: the climb rate is dead reckoning and drifts with the bias error. Keep the thrust in a band
            // under hover: the top closes from hover to blindThrMax over 3 s, so it always comes down (a good
            // estimate still lands at landVz), never faster than about 1.5 m/s^2
            c->blindTime += dt;
            const float k = 1.0f / maxf(in->cosTilt, 0.7f);
            // (a guard's trip: the climb rate is suspect, the band's top under hover at once)
            // (the fixes gone in the take-off window: the same, and under the thrust that lifted it if the hover
            // estimate is still above that)
            const bool sure = (c->failsafe & ALT_FS_GUARD) || c->takeoffAbort;
            const float top = sure ? p->blindThrMax : 1.0f - (1.0f - p->blindThrMax) * minf(1.0f, c->blindTime / 3.0f);
            const float hover = c->takeoffAbort ? minf(c->hover.thr, c->thrLiftoff) : c->hover.thr;
            c->thrOut = clampf(c->thrOut, p->blindThrMin * hover * k, top * hover * k);
        }
        // blind, the touchdown detector has only a dead-reckoned climb rate and bias (20261203_030345: 6.6 s skidding
        // on the floor at the band's top, the estimate 11 m under it); by blindLandMax the band has long brought it down
        if (touchdown(c, in->cosTilt, nearFloor, blind, dt) || (blind && c->blindTime > p->blindLandMax)) {
            c->touchdowns++;
            c->thrOut = 0.0f;
            if (c->failsafe) {
                c->disarmRequest = true;
            }
            setState(c, ALT_STATE_GROUND);
        }
        break;
    }

    if (c->state != ALT_STATE_OFF) {
        c->flags |= ALT_FLAG_ENGAGED;
    }
    if (c->state == ALT_STATE_GROUND) {
        c->flags |= ALT_FLAG_LANDED;
    }
    if (fixOk) {
        c->flags |= ALT_FLAG_FIX_OK;
    }
    if (cmdOk) {
        c->flags |= ALT_FLAG_CMD_OK;
    }
    if (c->failsafe) {
        c->flags |= ALT_FLAG_FAILSAFE;
    }
    if (e->initialised) {
        c->flags |= ALT_FLAG_EST_INIT;
    }
    return c->thrOut;
}

/* ------------------------------------------------- position loop extensions */

void altLoopCoreSetExternalThrust(altLoopCore_t *c, bool on, float thr, uint32_t nowUs)
{
    c->extOn = on;
    c->extThr = thr;
    c->extUs = nowUs;
}

float altLoopThrustForSpecificForce(const altLoopCore_t *c, float f)
{
    return c->hover.thr * powf(maxf(f / G, 0.05f), 1.0f / c->p.thrExpo);
}

float altLoopSpecificForceForThrust(const altLoopCore_t *c, float thr)
{
    return G * powf(maxf(thr, 0.0f) / c->hover.thr, c->p.thrExpo);
}

void altLoopEstInit(altLoopEst_t *e, const altLoopParams_t *p, float x0)
{
    memset(e, 0, sizeof(*e));
    estReset(e, x0, p);
}

bool altLoopEstFuse(altLoopEst_t *e, const altLoopParams_t *p, float z, uint32_t captureUs, float sigma, uint32_t nowUs)
{
    if (e->external) {
        return false;
    }
    const float R = sq(sigma > 0.0f ? sigma : p->fixSigma);
    if (!e->count) {
        return false;
    }
    const int j = estFind(e, captureUs);
    if (j < 0) {
        e->rejected++;
        return false;
    }
    e->lastFixDelay = (int32_t)(nowUs - captureUs) * 1e-6f;
    return estFix(e, p, z, j, R, captureUs, nowUs);
}

void altLoopEstZeroVelocity(altLoopEst_t *e, const altLoopParams_t *p)
{
    estZupt(e, p, false);
}
