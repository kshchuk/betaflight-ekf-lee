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
 * The error-state EKF of the position loop: see pos_ekf_core.h for the model.
 *
 * Cost (float ops, a mul or an add each; a Cortex-M4F fused multiply-add makes it up to a third fewer instructions,
 * ~1.5 cycles per op counted here, loads included, G473 @ 170 MHz):
 *   predict:  quaternion, rotation, Ravg f, p/v        ~  150
 *             covariance F P F^T + Q, block-sparse     ~ 1250  (30 column/row transforms of ~57 ops: 3x3 cross and
 *                                                                 3x3 matrix-vector products only, no 15x15 product)
 *             hygiene (15 diagonal checks), mean, ring ~  100  + one atan2f for the heading history
 *             decimated updates amortised (drag 2 scalar updates / 5 steps, ~ 150-250 per step), lazy-history flush
 *             128 x 14 / 16 steps ~ 110                  => ~1800 ops = 2700 cycles = ~16 us (+ ~5 us when a
 *             decimated update falls on the step), mean < 25 us at 250 Hz (< 1 % CPU)
 *   scalar update (sparse H, nnz <= 8): h = P H^T ~ 15 nnz*2 = 240, S, K 40, Joseph upper triangle 120 x 6 = 720
 *             ~ 1000 ops
 *   position fix: 3 x (H row, gate rows ~ 300) + 3 scalar updates + history lookup (~2 x 50) + the correction
 *             (accumulated lazily: ~ 60) + injection ~ 100  => ~4800 ops = 7200 cycles = ~42 us
 *             (the 15 K+ cycles of the full 128-entry history correction are not paid at the fix, only every 16 steps)
 */

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>

#include "flight/pos_ekf_core.h"

#define GRAV                    9.80665f
#define PI_F                    3.14159265358979f
#define HIST_MASK               (POS_EKF_HIST_LEN - 1)
#define REJECT_RUN_RESET        8           // consecutive refused fixes that make the next one reset / re-anchor
#define YAW_REJECT_RESET        8
#define RF_TAU                  0.05f       // s, mean of R f for the delayed-state Jacobian
#define FUTURE_FIX_US           20000       // a fix captured later than this after "now" is refused
#define LEVEL_RATE_MAX          0.2f        // rad/s, still enough for the ground alignment
#define LEVEL_ACC_TOL           1.0f        // m/s^2, | |f| - g | at rest
// the drag pseudo-measurement is a weak model of the horizontal specific force: it must not touch the vertical channel
// (p_z, v_z, ba_z) or the gyro biases, whatever the horizontal innovation says (a collision, a gust, a glitch)
#define DRAG_FREEZE             ((1u << 2) | (1u << 5) | (1u << 11) | (1u << 12) | (1u << 13) | (1u << 14))

_Static_assert((POS_EKF_HIST_LEN & (POS_EKF_HIST_LEN - 1)) == 0, "history length must be a power of two");

enum { IP = 0, IV = 3, ITH = 6, IBA = 9, IBG = 12 };

static inline float sq(float x) { return x * x; }
static inline float clampf(float x, float lo, float hi) { return x < lo ? lo : (x > hi ? hi : x); }
static inline float maxf(float a, float b) { return a > b ? a : b; }
static inline float minf(float a, float b) { return a < b ? a : b; }

static float wrapPi(float a)
{
    if (!(fabsf(a) < 1000.0f)) {
        return 0.0f;
    }
    while (a > PI_F) {
        a -= 2.0f * PI_F;
    }
    while (a < -PI_F) {
        a += 2.0f * PI_F;
    }
    return a;
}

// ------------------------------------------------------------------------------------------------ quaternions

static inline void qMul(const float a[4], const float b[4], float o[4])
{
    o[0] = a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
    o[1] = a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2];
    o[2] = a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1];
    o[3] = a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0];
}

// the unit quaternion of a rotation vector
static inline void qExp(const float v[3], float o[4])
{
    const float t2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    float c, s;
    if (t2 < 0.25f) {
        c = 1.0f - t2 * (1.0f / 8.0f) + t2 * t2 * (1.0f / 384.0f);
        s = 0.5f - t2 * (1.0f / 48.0f) + t2 * t2 * (1.0f / 3840.0f);
    } else {
        const float t = sqrtf(t2);
        c = cosf(0.5f * t);
        s = sinf(0.5f * t) / t;
    }
    o[0] = c;
    o[1] = s * v[0];
    o[2] = s * v[1];
    o[3] = s * v[2];
}

static inline void qNormalise(float q[4])
{
    const float n2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3];
    if (n2 > 1e-12f) {
        const float k = 1.0f / sqrtf(n2);
        q[0] *= k; q[1] *= k; q[2] *= k; q[3] *= k;
    } else {
        q[0] = 1.0f; q[1] = q[2] = q[3] = 0.0f;
    }
}

static inline void qToR(const float q[4], float R[3][3])
{
    const float w = q[0], x = q[1], y = q[2], z = q[3];
    const float xx = x * x, yy = y * y, zz = z * z;
    R[0][0] = 1.0f - 2.0f * (yy + zz);
    R[0][1] = 2.0f * (x * y - w * z);
    R[0][2] = 2.0f * (x * z + w * y);
    R[1][0] = 2.0f * (x * y + w * z);
    R[1][1] = 1.0f - 2.0f * (xx + zz);
    R[1][2] = 2.0f * (y * z - w * x);
    R[2][0] = 2.0f * (x * z - w * y);
    R[2][1] = 2.0f * (y * z + w * x);
    R[2][2] = 1.0f - 2.0f * (xx + yy);
}

// ------------------------------------------------------------------------------------------------ covariance

typedef struct {
    float rf[3];            // dt R f
    float Rdt[3][3];        // dt R
    float hdt;              // dt / 2
} ekfStep_t;

// y = F x for the error transition in its trapezoid form (header): dv' = xv - rf x xt - Rdt xb,
// dth' = xt - Rdt xg, dp' = xp + dt/2 (xv + dv'). Fills y[0..8]; the bias parts of F x are x's.
static inline void applyF(const ekfStep_t *s, const float *x, float *y, bool needP)
{
    const float *xp = x, *xv = x + IV, *xt = x + ITH, *xb = x + IBA, *xg = x + IBG;
    float gv[3];
    gv[0] = xv[0] - (s->rf[1] * xt[2] - s->rf[2] * xt[1])
            - (s->Rdt[0][0] * xb[0] + s->Rdt[0][1] * xb[1] + s->Rdt[0][2] * xb[2]);
    gv[1] = xv[1] - (s->rf[2] * xt[0] - s->rf[0] * xt[2])
            - (s->Rdt[1][0] * xb[0] + s->Rdt[1][1] * xb[1] + s->Rdt[1][2] * xb[2]);
    gv[2] = xv[2] - (s->rf[0] * xt[1] - s->rf[1] * xt[0])
            - (s->Rdt[2][0] * xb[0] + s->Rdt[2][1] * xb[1] + s->Rdt[2][2] * xb[2]);
    y[3] = gv[0]; y[4] = gv[1]; y[5] = gv[2];
    y[6] = xt[0] - (s->Rdt[0][0] * xg[0] + s->Rdt[0][1] * xg[1] + s->Rdt[0][2] * xg[2]);
    y[7] = xt[1] - (s->Rdt[1][0] * xg[0] + s->Rdt[1][1] * xg[1] + s->Rdt[1][2] * xg[2]);
    y[8] = xt[2] - (s->Rdt[2][0] * xg[0] + s->Rdt[2][1] * xg[1] + s->Rdt[2][2] * xg[2]);
    if (needP) {
        y[0] = xp[0] + s->hdt * (xv[0] + gv[0]);
        y[1] = xp[1] + s->hdt * (xv[1] + gv[1]);
        y[2] = xp[2] + s->hdt * (xv[2] + gv[2]);
    }
}

// P = F P F^T, block-sparse: G = F P column by column (P is symmetric: its row c is its column c), then the rows of
// G F^T = F applied to G's rows; only the upper triangle is computed (rows 9..14 of F are the identity)
static void covPredict(float P[POS_EKF_N][POS_EKF_N], const ekfStep_t *s)
{
    float G[9][POS_EKF_N];
    float y[9];
    for (int c = 0; c < POS_EKF_N; c++) {
        applyF(s, P[c], y, true);
        for (int r = 0; r < 9; r++) {
            G[r][c] = y[r];
        }
    }
    for (int r = 0; r < 9; r++) {
        applyF(s, G[r], y, r < 3);
        for (int c = (r / 3) * 3; c < 9; c++) {
            P[r][c] = y[c];
        }
        for (int c = 9; c < POS_EKF_N; c++) {
            P[r][c] = G[r][c];
        }
    }
    for (int r = 0; r < 9; r++) {
        for (int c = r + 1; c < POS_EKF_N; c++) {
            P[c][r] = P[r][c];
        }
    }
}

// the diagonal inside its limits; a variance cut down scales its row and column (the correlation stays)
static void covClamp(posEkf_t *e)
{
    const posEkfParams_t *prm = &e->p;
    const float lo[5] = { 1e-6f, 1e-6f, 1e-7f, 1e-6f, 1e-9f };
    const float hi[5] = { 100.0f, 4.0f, 10.0f, sq(prm->accBiasMax), sq(prm->gyroBiasMax) };
    for (int i = 0; i < POS_EKF_N; i++) {
        const int b = i / 3;
        const float d = e->P[i][i];
        if (!(d >= lo[b])) {
            e->P[i][i] = lo[b];
        } else if (d > hi[b] && hi[b] > lo[b]) {
            const float k = sqrtf(hi[b] / d);
            for (int j = 0; j < POS_EKF_N; j++) {
                e->P[i][j] *= k;
                e->P[j][i] = e->P[i][j];
            }
            e->P[i][i] = hi[b];
        }
    }
}

// zero the correlations of state i (its variance stays)
static void zeroCross(float P[POS_EKF_N][POS_EKF_N], int i)
{
    for (int j = 0; j < POS_EKF_N; j++) {
        if (j != i) {
            P[i][j] = P[j][i] = 0.0f;
        }
    }
}

// ------------------------------------------------------------------------------------------------ history

// the stored past (position, heading) of the newest histNew entries is corrected at once, the older ones lazily:
// a correction (dp, dv, c, dpsi) made tau after histRefUs moves the entry s before histRefUs by
// dp - (tau + s) dv - (tau + s)^2 c / 2, a quadratic in s whose coefficients just add up until the flush
static void histFlush(posEkf_t *e)
{
    if (e->histDirty) {
        const int nOld = (int)e->histCount - (int)e->histNew;
        for (int i = 0; i < nOld; i++) {
            const int k = (e->histHead - e->histNew - i) & HIST_MASK;
            const float s = (int32_t)(e->histRefUs - e->histUs[k]) * 1e-6f;
            for (int a = 0; a < 3; a++) {
                e->histP[k][a] += e->histPoly[0][a] + s * (e->histPoly[1][a] + s * e->histPoly[2][a]);
            }
            e->histPsi[k] += e->histPolyPsi;
        }
        memset(e->histPoly, 0, sizeof(e->histPoly));
        e->histPolyPsi = 0.0f;
        e->histDirty = false;
    }
    e->histRefUs = e->histUs[e->histHead];
    e->histNew = 0;
}

static void histPush(posEkf_t *e, uint32_t t)
{
    const int k = (e->histHead + 1) & HIST_MASK;
    e->histHead = (uint16_t)k;
    e->histUs[k] = t;
    memcpy(e->histP[k], e->pos, sizeof(e->histP[k]));
    e->histPsi[k] = atan2f(e->R[1][0], e->R[0][0]);
    if (e->histCount < POS_EKF_HIST_LEN) {
        e->histCount++;
    }
    if (++e->histNew >= POS_EKF_HIST_FLUSH) {
        histFlush(e);
    }
}

// entry k with every correction made so far
static void histGet(const posEkf_t *e, int k, float p[3], float *psi)
{
    memcpy(p, e->histP[k], 3 * sizeof(float));
    *psi = e->histPsi[k];
    if (e->histDirty && (((int)e->histHead - k) & HIST_MASK) >= (int)e->histNew) {
        const float s = (int32_t)(e->histRefUs - e->histUs[k]) * 1e-6f;
        for (int a = 0; a < 3; a++) {
            p[a] += e->histPoly[0][a] + s * (e->histPoly[1][a] + s * e->histPoly[2][a]);
        }
        *psi += e->histPolyPsi;
    }
}

// the past follows an injected correction made at the newest entry's time: dp - T dv - T^2/2 c at age T
static void histCorrect(posEkf_t *e, const float dp[3], const float dv[3], const float c[3], float dpsi)
{
    if (e->histCount == 0) {
        return;
    }
    const uint32_t tu = e->histUs[e->histHead];
    for (int i = 0; i < (int)e->histNew; i++) {
        const int k = (e->histHead - i) & HIST_MASK;
        const float T = (int32_t)(tu - e->histUs[k]) * 1e-6f;
        for (int a = 0; a < 3; a++) {
            e->histP[k][a] += dp[a] - T * (dv[a] + 0.5f * T * c[a]);
        }
        e->histPsi[k] += dpsi;
    }
    const float tau = (int32_t)(tu - e->histRefUs) * 1e-6f;
    for (int a = 0; a < 3; a++) {
        e->histPoly[0][a] += dp[a] - tau * (dv[a] + 0.5f * tau * c[a]);
        e->histPoly[1][a] += -dv[a] - tau * c[a];
        e->histPoly[2][a] += -0.5f * c[a];
    }
    e->histPolyPsi += dpsi;
    e->histDirty = true;
}

// ------------------------------------------------------------------------------------------------ scalar updates

typedef struct {
    uint8_t n;
    uint8_t idx[9];
    float val[9];
} hRow_t;

static inline void hAdd(hRow_t *H, int idx, float v)
{
    if (v != 0.0f) {
        H->idx[H->n] = (uint8_t)idx;
        H->val[H->n++] = v;
    }
}

static inline float hDot(const hRow_t *H, const float *x)
{
    float s = 0.0f;
    for (int j = 0; j < H->n; j++) {
        s += H->val[j] * x[H->idx[j]];
    }
    return s;
}

// h = P H^T
static inline void pHt(const float *P, const hRow_t *H, float h[POS_EKF_N])
{
    for (int r = 0; r < POS_EKF_N; r++) {
        h[r] = hDot(H, P + r * POS_EKF_N);
    }
}

// one scalar measurement y (innovation of the nominal state) with noise Rm: sequential Joseph update in its O(n^2)
// form, P <- P - K h' - h K' + S K K'. The error estimate dx accumulates over a sequence of updates (the nominal state is
// only corrected afterwards); the innovation seen by this one is y - H dx. gate2 > 0: refuse when it exceeds
// gate2 S (nothing is changed then). freeze: bit i set leaves state i alone (Schmidt-consider: its gain is zero, the
// covariance update stays the general form that is valid for any gain).
static bool scalarFuse(posEkf_t *e, const hRow_t *H, float y, float Rm, float gate2, uint16_t freeze,
                       float dx[POS_EKF_N], float *nis)
{
    float h[POS_EKF_N], K[POS_EKF_N];
    pHt(&e->P[0][0], H, h);
    const float S = hDot(H, h) + Rm;
    const float inn = y - hDot(H, dx);
    if (nis) {
        *nis = inn * inn / S;
    }
    if (!(S > 0.0f) || (gate2 > 0.0f && inn * inn > gate2 * S)) {
        return false;
    }
    const float iS = 1.0f / S;
    for (int i = 0; i < POS_EKF_N; i++) {
        K[i] = (freeze >> i) & 1u ? 0.0f : h[i] * iS;
        dx[i] += K[i] * inn;
    }
    for (int i = 0; i < POS_EKF_N; i++) {
        const float Ki = K[i], hi = h[i], SKi = S * K[i];
        for (int j = i; j < POS_EKF_N; j++) {
            e->P[i][j] -= Ki * h[j] + hi * K[j] - SKi * K[j];
        }
    }
    for (int i = 1; i < POS_EKF_N; i++) {
        for (int j = 0; j < i; j++) {
            e->P[i][j] = e->P[j][i];
        }
    }
    return true;
}

// inject dx into the nominal state (p, v, q left-multiplied by Exp(dth), biases clamped) and carry it into the past
static void applyCorrection(posEkf_t *e, const float dx[POS_EKF_N])
{
    const posEkfParams_t *prm = &e->p;
    const float *th = dx + ITH, *rf = e->rfMean;
    float c[3];
    c[0] = rf[1] * th[2] - rf[2] * th[1];
    c[1] = rf[2] * th[0] - rf[0] * th[2];
    c[2] = rf[0] * th[1] - rf[1] * th[0];
    for (int i = 0; i < 3; i++) {
        c[i] += e->R[i][0] * dx[IBA] + e->R[i][1] * dx[IBA + 1] + e->R[i][2] * dx[IBA + 2];
    }
    float dpsi = 0.0f;
    const bool rot = th[0] != 0.0f || th[1] != 0.0f || th[2] != 0.0f;
    float psiHead = 0.0f;
    if (rot && e->histCount) {
        float tmp[3];
        histGet(e, e->histHead, tmp, &psiHead);
    }
    for (int i = 0; i < 3; i++) {
        e->pos[i] += dx[IP + i];
        e->vel[i] += dx[IV + i];
        e->ba[i] = clampf(e->ba[i] + dx[IBA + i], -prm->accBiasMax, prm->accBiasMax);
        e->bg[i] = clampf(e->bg[i] + dx[IBG + i], -prm->gyroBiasMax, prm->gyroBiasMax);
    }
    if (rot) {
        float dq[4], q[4];
        qExp(th, dq);
        qMul(dq, e->q, q);
        qNormalise(q);
        memcpy(e->q, q, sizeof(q));
        qToR(e->q, e->R);
        if (e->histCount) {
            dpsi = wrapPi(atan2f(e->R[1][0], e->R[0][0]) - psiHead);
        }
    }
    histCorrect(e, dx + IP, dx + IV, c, dpsi);
}

// turn the heading to psi + delta (about the world z axis); the heading's own uncertainty restarts
static void setHeading(posEkf_t *e, float delta)
{
    const float qz[4] = { cosf(0.5f * delta), 0.0f, 0.0f, sinf(0.5f * delta) };
    float q[4];
    qMul(qz, e->q, q);
    qNormalise(q);
    memcpy(e->q, q, sizeof(q));
    qToR(e->q, e->R);
    const float cd = cosf(delta), sd = sinf(delta);
    const float rx = e->rfMean[0], ry = e->rfMean[1];
    e->rfMean[0] = cd * rx - sd * ry;
    e->rfMean[1] = sd * rx + cd * ry;
    const float zero[3] = { 0.0f, 0.0f, 0.0f };
    histCorrect(e, zero, zero, zero, delta);
    zeroCross(e->P, ITH + 2);
    e->P[ITH + 2][ITH + 2] = sq(e->p.yawSigma);
}

static void restartVelXY(posEkf_t *e)
{
    for (int a = 0; a < 2; a++) {
        e->vel[a] = 0.0f;
        zeroCross(e->P, IV + a);
        e->P[IV + a][IV + a] = maxf(e->P[IV + a][IV + a], sq(0.5f));
    }
}

// ------------------------------------------------------------------------------------------------ API: setup

void posEkfParamsDefaults(posEkfParams_t *p)
{
    memset(p, 0, sizeof(*p));
    p->accNoise = 0.10f;
    p->gyroNoise = 0.002f;
    p->accBiasNoise = 0.01f;
    p->gyroBiasNoise = 2e-4f;
    p->accBiasMax = 1.0f;
    p->gyroBiasMax = 0.1f;
    p->accThrK = 4.7f;
    p->accThrKnee = 0.29f;
    p->accThrKSigma = 1.5f;
    p->fixSigma = 0.015f;
    p->fixGate = 5.0f;
    p->fixDelayNoise = 1.0f;
    p->yawSigma = 0.05f;
    p->yawGate = 0.52f;
    p->fixTimeout = 0.7f;
    p->gateVelXy = 0.08f;
    p->gateVelZ = 0.05f;
    p->gateAcc = 0.3f;
    p->dvFixMax = 0.1f;
    p->dbFixMax = 0.02f;
    p->reanchorMax = 0.15f;
    p->reanchorSpread = 0.05f;
    p->dragK[0] = 0.6f;
    p->dragK[1] = 0.9f;
    p->dragOff[0] = -0.08f;
    p->dragOff[1] = -0.085f;
    p->dragScale = 0;
    p->dragRpmRef = 25000.0f;
    p->dragSigma = 0.40f;
    p->dragGate = 5.0f;
    p->dragInnovMax = 1.2f;
    p->dragDvMax = 0.05f;
    p->dragDecim = 5;
    p->dragRateMax = 3.0f;
    p->dragOn = true;
    p->zuptSigma = 0.02f;
    p->zuptDecim = 5;
    p->gyroZeroSigma = 0.01f;
    p->levelSigma = 0.02f;
    p->initSigmaP = 1.0f;
    p->initSigmaV = 0.2f;
    p->initSigmaTilt = 0.05f;
    p->initSigmaYaw = PI_F;
    p->initSigmaBa = 0.2f;
    p->initSigmaBg = 0.01f;
}

static void initCov(posEkf_t *e)
{
    const posEkfParams_t *prm = &e->p;
    memset(e->P, 0, sizeof(e->P));
    for (int i = 0; i < 3; i++) {
        e->P[IP + i][IP + i] = sq(prm->initSigmaP);
        e->P[IV + i][IV + i] = sq(prm->initSigmaV);
        e->P[ITH + i][ITH + i] = sq(i < 2 ? prm->initSigmaTilt : prm->initSigmaYaw);
        e->P[IBA + i][IBA + i] = sq(prm->initSigmaBa);
        e->P[IBG + i][IBG + i] = sq(prm->initSigmaBg);
    }
}

void posEkfInit(posEkf_t *e, const posEkfParams_t *p)
{
    memset(e, 0, sizeof(*e));
    if (p) {
        e->p = *p;
    } else {
        posEkfParamsDefaults(&e->p);
    }
    e->q[0] = 1.0f;
    qToR(e->q, e->R);
    e->rfMean[2] = GRAV;
    e->histHead = POS_EKF_HIST_LEN - 1;
    initCov(e);
}

void posEkfSetQuat(posEkf_t *e, const float q[4])
{
    memcpy(e->q, q, sizeof(e->q));
    qNormalise(e->q);
    qToR(e->q, e->R);
    for (int i = 0; i < 3; i++) {
        zeroCross(e->P, ITH + i);
        e->P[ITH + i][ITH + i] = sq(i < 2 ? e->p.initSigmaTilt : e->p.initSigmaYaw);
    }
    if (e->histCount) {
        e->histPsi[e->histHead] = atan2f(e->R[1][0], e->R[0][0]);
    }
}

float posEkfYaw(const posEkf_t *e)
{
    return atan2f(e->R[1][0], e->R[0][0]);
}

void posEkfRotation(const posEkf_t *e, float R[3][3])
{
    memcpy(R, e->R, sizeof(e->R));
}

float posEkfBiasUp(const posEkf_t *e)
{
    return e->R[2][0] * e->ba[0] + e->R[2][1] * e->ba[1] + e->R[2][2] * e->ba[2];
}

void posEkfResetXY(posEkf_t *e, const float pxy[2])
{
    float dp[3] = { pxy[0] - e->pos[0], pxy[1] - e->pos[1], 0.0f };
    const float zero[3] = { 0.0f, 0.0f, 0.0f };
    histCorrect(e, dp, zero, zero, 0.0f);
    e->pos[0] = pxy[0];
    e->pos[1] = pxy[1];
    for (int a = 0; a < 2; a++) {
        zeroCross(e->P, IP + a);
        e->P[IP + a][IP + a] = sq(e->p.fixSigma);
    }
    e->xy.initialised = true;
    e->xy.rejectRun = 0;
}

void posEkfZeroHorizontalVelocity(posEkf_t *e)
{
    restartVelXY(e);
}

// ------------------------------------------------------------------------------------------------ decimated updates

// drag: the body x and y specific force of a quad with props is -k v_body (+ bias and offset): a pseudo-measurement
// of the velocity (through the attitude) and of the accelerometer bias
static void dragUpdate(posEkf_t *e, float dx[POS_EKF_N])
{
    const posEkfParams_t *prm = &e->p;
    const float T = e->accDt;
    float fm[3], wm2 = 0.0f;
    for (int i = 0; i < 3; i++) {
        fm[i] = e->accDVel[i] / T;
        wm2 += sq(e->accDTheta[i] / T - e->bg[i]);
    }
    if (!prm->dragOn || wm2 > sq(prm->dragRateMax)) {
        return;
    }
    float sc = 1.0f;
    const float rpm = e->accRpm / (float)e->accCount;
    if (prm->dragScale == 2 && rpm > 0.0f && prm->dragRpmRef > 0.0f) {
        sc = rpm / prm->dragRpmRef;
    } else if (prm->dragScale >= 1) {
        sc = clampf((fm[2] - e->ba[2] + e->accOff / T) / GRAV, 0.3f, 3.0f);
    }
    const float *v = e->vel;
    for (int a = 0; a < 2; a++) {
        float u[3] = { e->R[0][a], e->R[1][a], e->R[2][a] };    // body axis a in W
        const float kD = prm->dragK[a] * sc;
        const float vb = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        const float y = fm[a] - (-kD * vb + e->ba[a] + prm->dragOff[a]);
        hRow_t H;
        H.n = 0;
        for (int j = 0; j < 3; j++) {
            hAdd(&H, IV + j, -kD * u[j]);
        }
        hAdd(&H, ITH + 0, -kD * (u[1] * v[2] - u[2] * v[1]));
        hAdd(&H, ITH + 1, -kD * (u[2] * v[0] - u[0] * v[2]));
        hAdd(&H, ITH + 2, -kD * (u[0] * v[1] - u[1] * v[0]));
        hAdd(&H, IBA + a, 1.0f);
        float nis = 0.0f;
        if ((prm->dragInnovMax > 0.0f && fabsf(y) > prm->dragInnovMax) ||
            !scalarFuse(e, &H, y, sq(prm->dragSigma), sq(prm->dragGate), DRAG_FREEZE, dx, &nis)) {
            e->dragRejected++;
        } else {
            e->dragFused++;
        }
        e->dragInnov[a] = y;
        e->dragNis = nis;
    }
}

// on the ground: zero velocity; disarmed and still: zero rotation rate and the gravity direction
static void groundUpdate(posEkf_t *e, float dx[POS_EKF_N])
{
    const posEkfParams_t *prm = &e->p;
    const float T = e->accDt;
    float fm[3], wm[3], fn = 0.0f, wn2 = 0.0f;
    for (int i = 0; i < 3; i++) {
        fm[i] = e->accDVel[i] / T;
        wm[i] = e->accDTheta[i] / T;
        fn += fm[i] * fm[i];
        wn2 += sq(wm[i] - e->bg[i]);
    }
    fn = sqrtf(fn);
    const bool disarmed = e->accThrMax <= 0.001f;
    const bool still = disarmed && wn2 < sq(LEVEL_RATE_MAX) && fabsf(fn - GRAV) < LEVEL_ACC_TOL;
    if (still && !e->tiltInit) {
        // the first alignment: turn the attitude so that the measured up is up (heading untouched)
        const float k = 1.0f / fn;
        float ub[3] = { fm[0] * k, fm[1] * k, fm[2] * k }, uw[3], ax[3], da[POS_EKF_N] = { 0 };
        for (int i = 0; i < 3; i++) {
            uw[i] = e->R[i][0] * ub[0] + e->R[i][1] * ub[1] + e->R[i][2] * ub[2];
        }
        ax[0] = uw[1];              // uw x e3
        ax[1] = -uw[0];
        ax[2] = 0.0f;
        const float s = sqrtf(ax[0] * ax[0] + ax[1] * ax[1]);
        if (s > 1e-6f) {
            const float ang = atan2f(s, uw[2]) / s;
            da[ITH] = ax[0] * ang;
            da[ITH + 1] = ax[1] * ang;
            applyCorrection(e, da);
        }
        for (int i = 0; i < 2; i++) {
            zeroCross(e->P, ITH + i);
            e->P[ITH + i][ITH + i] = sq(2.0f * prm->levelSigma);     // one window's noise is in it: the next ones refine
        }
        e->tiltInit = true;
    }
    for (int i = 0; i < 3; i++) {
        hRow_t H;
        H.n = 0;
        hAdd(&H, IV + i, 1.0f);
        scalarFuse(e, &H, -e->vel[i], sq(prm->zuptSigma), 0.0f, 0, dx, NULL);
    }
    if (!still) {
        return;
    }
    for (int i = 0; i < 3; i++) {
        hRow_t H;
        H.n = 0;
        hAdd(&H, IBG + i, 1.0f);
        scalarFuse(e, &H, wm[i] - e->bg[i], sq(prm->gyroZeroSigma), 0.0f, 0, dx, NULL);
    }
    if (e->tiltInit) {
        const float k = GRAV / fn;
        for (int i = 0; i < 2; i++) {
            hRow_t H;
            H.n = 0;
            hAdd(&H, ITH, GRAV * e->R[1][i]);
            hAdd(&H, ITH + 1, -GRAV * e->R[0][i]);
            hAdd(&H, IBA + i, 1.0f);
            const float y = fm[i] * k - (GRAV * e->R[2][i] + e->ba[i]);
            scalarFuse(e, &H, y, sq(prm->levelSigma * GRAV), 0.0f, 0, dx, NULL);
        }
    }
}

static void decimated(posEkf_t *e, const posEkfInput_t *in)
{
    const posEkfParams_t *prm = &e->p;
    const uint8_t mode = in->onGround ? 1 : (in->airborne ? 2 : 0);
    if (mode != e->accMode) {
        e->accMode = mode;
        e->accCount = 0;
    }
    if (mode == 0) {
        return;
    }
    if (e->accCount == 0) {
        e->accDt = e->accOff = e->accThrMax = e->accRpm = 0.0f;
        memset(e->accDVel, 0, sizeof(e->accDVel));
        memset(e->accDTheta, 0, sizeof(e->accDTheta));
    }
    e->accDt += in->dt;
    e->accOff += prm->accThrK * maxf(0.0f, in->throttle - prm->accThrKnee) * in->dt;
    e->accThrMax = maxf(e->accThrMax, in->throttle);
    e->accRpm += in->rpm;
    for (int i = 0; i < 3; i++) {
        e->accDVel[i] += in->dVel[i];
        e->accDTheta[i] += in->dTheta[i];
    }
    e->accCount++;
    const uint8_t need = mode == 1 ? prm->zuptDecim : prm->dragDecim;
    if (e->accCount < (need ? need : 1)) {
        return;
    }
    float dx[POS_EKF_N] = { 0 };
    if (mode == 1) {
        groundUpdate(e, dx);
    } else {
        dragUpdate(e, dx);
        // one drag update moves the horizontal velocity and the bias by little
        for (int a = 0; a < 2; a++) {
            if (prm->dragDvMax > 0.0f) {
                dx[IV + a] = clampf(dx[IV + a], -prm->dragDvMax, prm->dragDvMax);
            }
            if (prm->dbFixMax > 0.0f) {
                dx[IBA + a] = clampf(dx[IBA + a], -prm->dbFixMax, prm->dbFixMax);
            }
        }
    }
    e->accCount = 0;
    bool any = false;
    for (int i = 0; i < POS_EKF_N; i++) {
        any = any || dx[i] != 0.0f;
    }
    if (any) {
        applyCorrection(e, dx);
        covClamp(e);
    }
}

// ------------------------------------------------------------------------------------------------ predict

void posEkfPredict(posEkf_t *e, const posEkfInput_t *in)
{
    const posEkfParams_t *prm = &e->p;
    const float dt = in->dt;
    if (!(dt > 1e-6f) || !(dt < 1.0f)) {
        return;
    }
    e->strict = in->strict;
    e->strictZ = in->strictZ;

    // the accelerometer's offset with the throttle, and the uncertainty of that model as it moves
    const float off = prm->accThrK * maxf(0.0f, in->throttle - prm->accThrKnee);
    e->thrSlow += (in->throttle - e->thrSlow) * dt / (0.3f + dt);
    const float offSlow = prm->accThrK * maxf(0.0f, e->thrSlow - prm->accThrKnee);
    const float dOff = fabsf(offSlow - e->offPrev);
    e->offPrev = offSlow;

    float phi[3], f[3], dq[4], q1[4], R1[3][3], Ra[3][3];
    for (int i = 0; i < 3; i++) {
        phi[i] = in->dTheta[i] - e->bg[i] * dt;
        f[i] = in->dVel[i] / dt - e->ba[i];
    }
    f[2] += off;
    qExp(phi, dq);
    qMul(e->q, dq, q1);
    qNormalise(q1);
    qToR(q1, R1);
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            Ra[i][j] = 0.5f * (e->R[i][j] + R1[i][j]);
        }
    }
    float rf[3], a[3];
    for (int i = 0; i < 3; i++) {
        rf[i] = Ra[i][0] * f[0] + Ra[i][1] * f[1] + Ra[i][2] * f[2];
        a[i] = rf[i];
    }
    a[2] -= GRAV;
    for (int i = 0; i < 3; i++) {
        e->pos[i] += (e->vel[i] + 0.5f * a[i] * dt) * dt;
        e->vel[i] += a[i] * dt;
    }

    ekfStep_t s;
    for (int i = 0; i < 3; i++) {
        s.rf[i] = dt * rf[i];
        for (int j = 0; j < 3; j++) {
            s.Rdt[i][j] = dt * Ra[i][j];
        }
    }
    s.hdt = 0.5f * dt;
    covPredict(e->P, &s);

    const float qa = sq(prm->accNoise);
    for (int i = 0; i < 3; i++) {
        const float cpv = qa * dt * dt * 0.5f;
        e->P[IP + i][IP + i] += qa * dt * dt * dt * (1.0f / 3.0f);
        e->P[IP + i][IV + i] += cpv;
        e->P[IV + i][IP + i] += cpv;
        e->P[IV + i][IV + i] += qa * dt;
        e->P[ITH + i][ITH + i] += sq(prm->gyroNoise) * dt;
        e->P[IBA + i][IBA + i] += sq(prm->accBiasNoise) * dt;
        e->P[IBG + i][IBG + i] += sq(prm->gyroBiasNoise) * dt;
    }
    e->P[IBA + 2][IBA + 2] += sq(prm->accThrKSigma) * dOff;
    covClamp(e);

    memcpy(e->q, q1, sizeof(q1));
    memcpy(e->R, R1, sizeof(R1));
    if (e->steps == 0) {
        memcpy(e->rfMean, rf, sizeof(rf));
    } else {
        const float al = dt / (RF_TAU + dt);
        for (int i = 0; i < 3; i++) {
            e->rfMean[i] += (rf[i] - e->rfMean[i]) * al;
        }
    }
    e->steps++;
    e->lastUs = in->nowUs;
    histPush(e, in->nowUs);
    decimated(e, in);
}

// ------------------------------------------------------------------------------------------------ vision fixes

static float fixBudget(const posEkfParams_t *prm, float gateVel, float T)
{
    return sq(prm->fixSigma) + sq(gateVel * T) + sq(0.5f * prm->gateAcc * T * T);
}

// dp_i(tc) = dp_i - D dv_i - D^2/2 ([Rf]x dth + R dba)_i
static void buildHpos(const posEkf_t *e, int i, float D, hRow_t *H)
{
    H->n = 0;
    hAdd(H, IP + i, 1.0f);
    if (D > 0.0f) {
        const float k = -0.5f * D * D;
        const float *rf = e->rfMean;
        const float sk[3][3] = { { 0.0f, -rf[2], rf[1] }, { rf[2], 0.0f, -rf[0] }, { -rf[1], rf[0], 0.0f } };
        hAdd(H, IV + i, -D);
        for (int j = 0; j < 3; j++) {
            hAdd(H, ITH + j, k * sk[i][j]);
        }
        for (int j = 0; j < 3; j++) {
            hAdd(H, IBA + j, k * e->R[i][j]);
        }
    }
}

// dpsi = dth_z - b_z (b_x dth_x + b_y dth_y) / (b_x^2 + b_y^2), b = body x axis in W; dth(tc) = dth + D R dbg
static void buildHyaw(const posEkf_t *e, float D, hRow_t *H)
{
    float hv[3] = { 0.0f, 0.0f, 1.0f };
    const float bx = e->R[0][0], by = e->R[1][0], bz = e->R[2][0];
    const float n = bx * bx + by * by;
    if (n > 0.05f) {
        hv[0] = -bz * bx / n;
        hv[1] = -bz * by / n;
    }
    H->n = 0;
    for (int j = 0; j < 3; j++) {
        hAdd(H, ITH + j, hv[j]);
    }
    if (D > 0.0f) {
        for (int j = 0; j < 3; j++) {
            hAdd(H, IBG + j, D * (hv[0] * e->R[0][j] + hv[1] * e->R[1][j] + hv[2] * e->R[2][j]));
        }
    }
}

enum { CH_REFUSED = 0, CH_FUSE, CH_RESET };

// the policy of a channel's fix (axes ax[0..n-1]): first fix and resets take the position, otherwise the gate
static int chanDecide(posEkf_t *e, posEkfChan_t *ch, const int *ax, int n, bool strictFlag, float gateVel,
                      const float pos[3], const float pc[3], float D, float Rn, float Rd, uint32_t captureUs,
                      uint32_t nowUs)
{
    const posEkfParams_t *prm = &e->p;
    float y[2];
    for (int i = 0; i < n; i++) {
        y[i] = pos[ax[i]] - pc[ax[i]];
        ch->lastInnov[ax[i]] = y[i];
    }
    ch->lastRxUs = nowUs;
    ch->lastFixDelay = D;
    const bool strict = strictFlag && ch->initialised && gateVel > 0.0f;
    const float gap = clampf((int32_t)(captureUs - ch->lastFixCapUs) * 1e-6f, 0.0f, 2.0f);
    const bool first = !ch->initialised;
    bool reset = first;
    if (!reset && ch->rejectRun >= REJECT_RUN_RESET) {
        reset = !strict;
        if (strict) {
            reset = true;
            for (int i = 0; i < n; i++) {
                const int a = ax[i];
                reset = reset && fabsf(y[i]) <= prm->reanchorMax &&
                        maxf(ch->runMax[a], y[i]) - minf(ch->runMin[a], y[i]) <= prm->reanchorSpread;
            }
        }
    }
    if (reset) {
        const bool inflate = !first && !strictFlag;
        float dp[3] = { 0.0f, 0.0f, 0.0f };
        const float zero[3] = { 0.0f, 0.0f, 0.0f };
        for (int i = 0; i < n; i++) {
            const int a = ax[i];
            dp[a] = y[i];
            e->pos[a] += y[i];
            zeroCross(e->P, IP + a);
            e->P[IP + a][IP + a] = Rn;
            if (inflate) {
                e->P[IV + a][IV + a] = maxf(e->P[IV + a][IV + a], sq(0.5f));
                e->P[IBA + a][IBA + a] = maxf(e->P[IBA + a][IBA + a], sq(0.5f));
            }
        }
        histCorrect(e, dp, zero, zero, 0.0f);
        ch->initialised = true;
        ch->rejectRun = 0;
        ch->lastFixUs = nowUs;
        ch->lastFixCapUs = captureUs;
        ch->fused++;
        return CH_RESET;
    }

    // the gate: the 2-dof (1-dof) NIS of the marginal H P H' + R, in strict mode with each variance capped by the
    // error budget of the IMU's prediction since the last fused fix (frozen while a run of fixes is refused)
    hRow_t Hr[2];
    float Spp[2][2] = { { 0 } };
    float rows[2][POS_EKF_N];
    for (int i = 0; i < n; i++) {
        buildHpos(e, ax[i], D, &Hr[i]);
        pHt(&e->P[0][0], &Hr[i], rows[i]);
    }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            Spp[i][j] = hDot(&Hr[i], rows[j]);
        }
    }
    float rt[2] = { 1.0f, 1.0f };
    if (strict) {
        const float budget = fixBudget(prm, gateVel, ch->rejectRun ? ch->gapAtRun : gap);
        for (int i = 0; i < n; i++) {
            if (Spp[i][i] > budget) {
                rt[i] = sqrtf(budget / Spp[i][i]);
            }
        }
    }
    float nis;
    if (n == 1) {
        const float S = sq(rt[0]) * Spp[0][0] + Rd;
        nis = y[0] * y[0] / S;
    } else {
        const float s00 = sq(rt[0]) * Spp[0][0] + Rd, s11 = sq(rt[1]) * Spp[1][1] + Rd;
        const float s01 = rt[0] * rt[1] * Spp[0][1];
        const float det = s00 * s11 - s01 * s01;
        nis = (y[0] * y[0] * s11 - 2.0f * y[0] * y[1] * s01 + y[1] * y[1] * s00) / det;
    }
    ch->lastNis = nis;
    if (prm->fixGate > 0.0f && nis > sq(prm->fixGate)) {
        for (int i = 0; i < n; i++) {
            const int a = ax[i];
            if (ch->rejectRun == 0) {
                ch->runMin[a] = ch->runMax[a] = y[i];
            } else {
                ch->runMin[a] = minf(ch->runMin[a], y[i]);
                ch->runMax[a] = maxf(ch->runMax[a], y[i]);
            }
        }
        if (ch->rejectRun == 0) {
            ch->gapAtRun = gap;
        }
        ch->rejected++;
        if (ch->rejectRun < UINT8_MAX) {
            ch->rejectRun++;
        }
        return CH_REFUSED;
    }
    return CH_FUSE;
}

uint8_t posEkfFix(posEkf_t *e, const float pos[3], bool hasYaw, float yaw, uint32_t captureUs, float sigma,
                  uint32_t nowUs)
{
    return posEkfFixMask(e, pos, POS_EKF_FIX_XY | POS_EKF_FIX_Z, hasYaw, yaw, captureUs, sigma, nowUs);
}

uint8_t posEkfFixMask(posEkf_t *e, const float pos[3], uint8_t chanMask, bool hasYaw, float yaw,
                      uint32_t captureUs, float sigma, uint32_t nowUs)
{
    const posEkfParams_t *prm = &e->p;
    const float sg = sigma > 0.0f ? sigma : prm->fixSigma;
    const float Rn = sq(sg);
    uint8_t mask = 0;
    e->lastFixFlags = 0;

    // the nominal state at the capture time
    float pc[3], psiC, D = 0.0f;
    if (e->histCount > 0) {
        if ((int32_t)(captureUs - nowUs) > FUTURE_FIX_US) {
            e->staleFixes++;
            return 0;
        }
        uint32_t tc = captureUs;
        if ((int32_t)(tc - e->lastUs) > 0) {
            tc = e->lastUs;
        }
        int found = -1;
        for (int i = 0; i < (int)e->histCount; i++) {
            if ((int32_t)(e->histUs[(e->histHead - i) & HIST_MASK] - tc) <= 0) {
                found = i;
                break;
            }
        }
        if (found < 0) {
            e->staleFixes++;
            return 0;
        }
        const int k = (e->histHead - found) & HIST_MASK;
        histGet(e, k, pc, &psiC);
        if (found > 0) {
            const int k1 = (k + 1) & HIST_MASK;
            float p1[3], psi1;
            histGet(e, k1, p1, &psi1);
            const int32_t span = (int32_t)(e->histUs[k1] - e->histUs[k]);
            const float fr = span > 0 ? clampf((float)(int32_t)(tc - e->histUs[k]) / (float)span, 0.0f, 1.0f) : 0.0f;
            for (int a = 0; a < 3; a++) {
                pc[a] += fr * (p1[a] - pc[a]);
            }
            psiC += fr * wrapPi(psi1 - psiC);
            D = (int32_t)(e->lastUs - tc) * 1e-6f;
        }
    } else {
        memcpy(pc, e->pos, sizeof(pc));
        psiC = posEkfYaw(e);
    }
    const int32_t gapUs = (int32_t)(prm->fixTimeout * 1e6f);

    // heading first: a new heading changes R, which the position rows use
    bool yawFuse = false;
    float yawInnov = 0.0f;
    if (hasYaw) {
        const float meas = wrapPi(yaw - psiC);
        if (!e->yawInit || (int32_t)(nowUs - e->lastYawFixUs) > 2 * gapUs || e->yawRejectRun >= YAW_REJECT_RESET) {
            setHeading(e, meas);
            e->yawInit = true;
            e->yawRejectRun = 0;
            e->lastYawFixUs = nowUs;
            e->yawFused++;
            mask |= POS_EKF_FIX_YAW;
        } else {
            yawInnov = meas;
            e->lastYawInnov = meas;
            if (fabsf(meas) > prm->yawGate) {
                e->yawRejected++;
                e->yawRejectRun++;
            } else {
                yawFuse = true;
            }
        }
    }

    // the delayed measurement's noise: the process noise of the delay window is part of what the fix says about the
    // state now
    const float Rd = Rn + (prm->fixDelayNoise > 0.0f ? sq(prm->accNoise) * D * D * D * (1.0f / 3.0f) : 0.0f);
    static const int axXY[2] = { 0, 1 };
    static const int axZ[1] = { 2 };
    int decXY = CH_REFUSED, decZ = CH_REFUSED;
    bool strictXY = false, strictZ = false;
    if (chanMask & POS_EKF_FIX_XY) {
        if (e->xy.initialised && (int32_t)(nowUs - e->xy.lastRxUs) > gapUs) {
            // back after a gap the controller flew blind: the dead-reckoned velocity is no better than none
            if (!e->strict) {
                e->xy.initialised = false;
            }
            restartVelXY(e);
        }
        strictXY = e->strict && e->xy.initialised && prm->gateVelXy > 0.0f;
        decXY = chanDecide(e, &e->xy, axXY, 2, e->strict, prm->gateVelXy, pos, pc, D, Rn, Rd, captureUs, nowUs);
        if (decXY == CH_RESET) {
            mask |= POS_EKF_FIX_XY;
        }
    }
    if (chanMask & POS_EKF_FIX_Z) {
        strictZ = e->strictZ && e->z.initialised && prm->gateVelZ > 0.0f;
        decZ = chanDecide(e, &e->z, axZ, 1, e->strictZ, prm->gateVelZ, pos, pc, D, Rn, Rd, captureUs, nowUs);
        if (decZ == CH_RESET) {
            mask |= POS_EKF_FIX_Z;
        }
    }

    // the scalar updates of what passed the gates, one error estimate for all, one injection
    float dx[POS_EKF_N] = { 0 };
    bool upd = false;
    hRow_t H;
    if (decXY == CH_FUSE) {
        for (int i = 0; i < 2; i++) {
            buildHpos(e, i, D, &H);
            scalarFuse(e, &H, pos[i] - pc[i], Rd, 0.0f, 0, dx, NULL);
        }
        e->xy.rejectRun = 0;
        e->xy.lastFixUs = nowUs;
        e->xy.lastFixCapUs = captureUs;
        e->xy.fused++;
        mask |= POS_EKF_FIX_XY;
        upd = true;
    }
    if (decZ == CH_FUSE) {
        buildHpos(e, 2, D, &H);
        scalarFuse(e, &H, pos[2] - pc[2], Rd, 0.0f, 0, dx, NULL);
        e->z.rejectRun = 0;
        e->z.lastFixUs = nowUs;
        e->z.lastFixCapUs = captureUs;
        e->z.fused++;
        mask |= POS_EKF_FIX_Z;
        upd = true;
    }
    if (yawFuse) {
        buildHyaw(e, D, &H);
        const float Ry = sq(prm->yawSigma) + (prm->fixDelayNoise > 0.0f ? sq(prm->gyroNoise) * D : 0.0f);
        if (scalarFuse(e, &H, yawInnov, Ry, sq(prm->fixGate), 0, dx, NULL)) {
            e->yawRejectRun = 0;
            e->lastYawFixUs = nowUs;
            e->yawFused++;
            mask |= POS_EKF_FIX_YAW;
            upd = true;
        } else {
            e->yawRejected++;
            if (e->yawRejectRun < UINT8_MAX) {
                e->yawRejectRun++;
            }
        }
    }
    if (upd) {
        if ((strictXY && decXY == CH_FUSE) || (strictZ && decZ == CH_FUSE)) {
            // strict: one fix moves the velocity and the biases by little
            for (int i = 0; i < 3; i++) {
                if (prm->dvFixMax > 0.0f) {
                    dx[IV + i] = clampf(dx[IV + i], -prm->dvFixMax, prm->dvFixMax);
                }
                if (prm->dbFixMax > 0.0f) {
                    dx[IBA + i] = clampf(dx[IBA + i], -prm->dbFixMax, prm->dbFixMax);
                }
            }
        }
        applyCorrection(e, dx);
    }
    covClamp(e);
    e->lastFixFlags = mask;
    return mask;
}

// ------------------------------------------------------------------------------------------------ owner write-backs
// What the loops write into their estimator mirror (the guard trip's climb rate and bias, the lift-off's height and
// climb-rate correction and variance inflation) reaches the EKF through these (flight/pos_ekf_link.c finds the writes).

// the present state moves by dz, dvz and the up-bias (R ba)_z by dbUp, as the vertical filter's estCorrect at the newest
// entry: the stored past stays except that entry
void posEkfSetVertical(posEkf_t *e, float dz, float dvz, float dbUp)
{
    e->pos[2] += dz;
    e->vel[2] += dvz;
    if (e->histCount) {
        e->histP[e->histHead][2] += dz;
    }
    if (dbUp != 0.0f) {
        const float lim = e->p.accBiasMax;
        for (int j = 0; j < 3; j++) {
            e->ba[j] += dbUp * e->R[2][j];
            if (lim > 0.0f) {
                e->ba[j] = e->ba[j] > lim ? lim : (e->ba[j] < -lim ? -lim : e->ba[j]);
            }
        }
    }
}

// variance floors: varV[i] for the world velocity error of axis i, varBaWorld[i] for the accelerometer bias error seen
// along world axis i, (R ba)_i (0 = leave). Only ever raises, along the one direction, so P stays positive
// semi-definite.
void posEkfInflate(posEkf_t *e, const float varV[3], const float varBaWorld[3])
{
    for (int i = 0; i < 3; i++) {
        if (varV[i] > e->P[3 + i][3 + i]) {
            e->P[3 + i][3 + i] = varV[i];
        }
    }
    for (int i = 0; i < 3; i++) {
        if (varBaWorld[i] <= 0.0f) {
            continue;
        }
        const float *u = e->R[i];
        float cur = 0.0f;
        for (int a = 0; a < 3; a++) {
            for (int b = 0; b < 3; b++) {
                cur += u[a] * e->P[9 + a][9 + b] * u[b];
            }
        }
        if (varBaWorld[i] > cur) {
            const float d = varBaWorld[i] - cur;
            for (int a = 0; a < 3; a++) {
                for (int b = 0; b < 3; b++) {
                    e->P[9 + a][9 + b] += d * u[a] * u[b];
                }
            }
        }
    }
}
