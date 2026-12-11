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
 * Scheduling. posEkfPredict does the cheap per-step part (strapdown propagation, ~0.6k instructions) and per call
 * n = dt / 4 ms (1..3) work items (one at 250 Hz), so that no call is long and the scheduler is never held up, and the
 * per-second work is the same when the task runs slower:
 *   1. every POS_EKF_COV_DT of predicts the covariance step F P F' + Q over the block (the F of the block's mean R f), and
 *      the history entry (+ the lazy history flush every POS_EKF_HIST_FLUSH entries);
 *   2. else the next stage of the oldest queued fix: [heading] -> [xy gate] -> [xy: the x and y rows as one 2x2
 *      update] -> [z] (each stage re-reads the history at the capture time with the corrections made so far, builds
 *      the delayed-state rows at the current delay and injects its own correction at once, so the stages are
 *      independent updates in sequence);
 *   3. else the pending drag scalar (one axis per window, x and y alternate) or ground scalar (one of zupt x/y/z,
 *      gyro x/y/z, level x/y per window, round robin).
 * posEkfFix only queues. Instruction counts (QEMU Cortex-M4F, -O2 -ffast-math) are in the commit message and
 * src/test/posekf/qemu.
 */

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>

#include "flight/pos_ekf_core.h"
#ifdef USE_POS_EKF_PROF
#include "flight/pos_ekf_prof.h"
#endif
#ifdef USE_POS_LOOP     // the firmware: the deadline reads the DWT cycle counter
#include "platform.h"
#include "drivers/system.h"
#define POS_EKF_CYCLES()    getCycleCounter()
#elif defined(POS_EKF_TEST_CYCLES)      // the host test of the deadline gate (test_pos_ekf_deadline.c) provides the counter
extern uint32_t posEkfTestCycles(void);
#define POS_EKF_CYCLES()    posEkfTestCycles()
#endif

// the profile build's counters do not fit the CCM code region together with everything else: the cold per-fix clamp stays in the flash there
#ifdef USE_POS_EKF_PROF
#define EKF_PROF_SPILL
#else
#define EKF_PROF_SPILL      EKF_FAST_CODE
#endif

// (the qemu bench times every item through these)
#ifndef POS_EKF_ITEM_BEGIN
#define POS_EKF_ITEM_BEGIN(item)    ((void)0)
#define POS_EKF_ITEM_END(item)      ((void)0)
#endif

#define GRAV                    9.80665f
#define PI_F                    3.14159265358979f
#define HIST_MASK               (POS_EKF_HIST_LEN - 1)
#define REJECT_RUN_RESET        8           // consecutive refused fixes that make the next one reset / re-anchor
// on the floor a velocity the floor forbids (sinking; with the motors under ZUPT_IDLE_THR any) is zero whatever the
// gate says, and beyond ZUPT_RESET_V it is not an innovation to weigh: the estimate is broken and that axis restarts
// (20261211_083544: carried by hand after a battery swap v_z passed zuptGate, was refused from then on, ran to
// -28 m/s and took z to -32 m with every fix refused; the take-off went up on it)
#define ZUPT_IDLE_THR           0.10f       // throttle: nothing leaves the floor below it
#define ZUPT_RESET_V            0.5f        // m/s
#define ZUPT_RESET_SIGMA        0.1f        // m/s: the restarted velocity's
#define YAW_REJECT_RESET        8
#define FUTURE_FIX_US           20000       // a fix captured later than this after "now" is refused
#define LEVEL_RATE_MAX          0.2f        // rad/s, still enough for the ground alignment
#define LEVEL_ACC_TOL           1.0f        // m/s^2, | |f| - g | at rest
// the drag pseudo-measurement is a weak model of the horizontal specific force: it must not touch the vertical channel
// (p_z, v_z, ba_z) or the gyro biases, whatever the horizontal innovation says (a collision, a gust, a glitch)
#define DRAG_FREEZE             ((1u << 2) | (1u << 5) | (1u << 11) | (1u << 12) | (1u << 13) | (1u << 14))
// zero velocity while taking off: v is pulled to 0, the biases are left alone
#define KEEP_BIAS_FREEZE        (0x7E00u)   // states 9..14

_Static_assert((POS_EKF_HIST_LEN & (POS_EKF_HIST_LEN - 1)) == 0, "history length must be a power of two");
_Static_assert(POS_EKF_HIST_FLUSH < POS_EKF_HIST_LEN, "flush interval");

#define CHAIN_NONE              0xFF        // e->chain: no stage in progress

enum { IP = 0, IV = 3, ITH = 6, IBA = 9, IBG = 12 };

// the next slice of the stage in progress is item chain + sph
static inline void chainTo(posEkf_t *e, int first, int sph)
{
    e->chain = (uint8_t)first;
    e->sph = (uint8_t)sph;
}

// (newlib's memset is a slow byte loop: 15 floats are cleared by hand)
static inline void zeroN(float x[15])
{
    x[0] = x[1] = x[2] = x[3] = x[4] = x[5] = x[6] = x[7] = x[8] = x[9] = x[10] = x[11] = x[12] = x[13] = x[14] = 0.0f;
}
enum { FS_YAW = 0, FS_XYG, FS_XYF, FS_Z, FS_END };
enum { CH_REFUSED = 0, CH_FUSE, CH_RESET };

static inline float sq(float x) { return x * x; }
static inline float clampf(float x, float lo, float hi) { return x < lo ? lo : (x > hi ? hi : x); }
static inline float maxf(float a, float b) { return a > b ? a : b; }
static inline float minf(float a, float b) { return a < b ? a : b; }
static inline uint32_t minu(uint32_t a, uint32_t b) { return a < b ? a : b; }

static EKF_FAST_CODE float wrapPi(float a)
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

static inline EKF_FAST_CODE void qMul(const float a[4], const float b[4], float o[4])
{
    o[0] = a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
    o[1] = a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2];
    o[2] = a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1];
    o[3] = a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0];
}

// the unit quaternion of a rotation vector: the half-angle series for the small steps, libm only beyond ~1 rad
static inline EKF_FAST_CODE void qExp(const float v[3], float o[4])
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

static EKF_FAST_CODE void qNormalise(float q[4])
{
    const float n2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3];
    if (n2 > 1e-12f) {
        const float k = 1.0f / sqrtf(n2);
        q[0] *= k; q[1] *= k; q[2] *= k; q[3] *= k;
    } else {
        q[0] = 1.0f; q[1] = q[2] = q[3] = 0.0f;
    }
}

static inline EKF_FAST_CODE void qToR(const float q[4], float R[3][3])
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
    float rf[3];            // sum of dt R f over the block
    float Rdt[3][3];        // block length times the rotation
    float hdt;              // block length / 2
} ekfStep_t;

// y = F x for the error transition of a block in its trapezoid form (header): dv' = xv - rf x xt - Rdt xb,
// dth' = xt - Rdt xg, dp' = xp + dt/2 (xv + dv'). Fills y[3..8] (and y[0..2] with needP; y[3..5] only with needV: the rows
// beyond them need y[6..8] alone); the bias parts of F x are x's. Always inlined: the flags are constants where it is used.
static inline __attribute__((always_inline)) void applyF(const ekfStep_t *s, const float *x, float *y, bool needP, bool needV)
{
    const float *xp = x, *xv = x + IV, *xt = x + ITH, *xb = x + IBA, *xg = x + IBG;
    if (needV) {
        float gv[3];
        gv[0] = xv[0] - (s->rf[1] * xt[2] - s->rf[2] * xt[1])
                - (s->Rdt[0][0] * xb[0] + s->Rdt[0][1] * xb[1] + s->Rdt[0][2] * xb[2]);
        gv[1] = xv[1] - (s->rf[2] * xt[0] - s->rf[0] * xt[2])
                - (s->Rdt[1][0] * xb[0] + s->Rdt[1][1] * xb[1] + s->Rdt[1][2] * xb[2]);
        gv[2] = xv[2] - (s->rf[0] * xt[1] - s->rf[1] * xt[0])
                - (s->Rdt[2][0] * xb[0] + s->Rdt[2][1] * xb[1] + s->Rdt[2][2] * xb[2]);
        y[3] = gv[0]; y[4] = gv[1]; y[5] = gv[2];
        if (needP) {
            y[0] = xp[0] + s->hdt * (xv[0] + gv[0]);
            y[1] = xp[1] + s->hdt * (xv[1] + gv[1]);
            y[2] = xp[2] + s->hdt * (xv[2] + gv[2]);
        }
    }
    y[6] = xt[0] - (s->Rdt[0][0] * xg[0] + s->Rdt[0][1] * xg[1] + s->Rdt[0][2] * xg[2]);
    y[7] = xt[1] - (s->Rdt[1][0] * xg[0] + s->Rdt[1][1] * xg[1] + s->Rdt[1][2] * xg[2]);
    y[8] = xt[2] - (s->Rdt[2][0] * xg[0] + s->Rdt[2][1] * xg[1] + s->Rdt[2][2] * xg[2]);
}

// The covariance step P = F P F^T + Q of the block of predicts since the last one, block-sparse (rows 9..14 of F are the
// identity), in slices: G = F P column by column (P is symmetric: its row c is its column c) in COV1A..C, the rows of
// G F^T = F applied to G's rows in COV2A, B (only the upper triangle is computed, each entry written once to its mirror;
// rows 0-2 need all of y, rows 3-5 y[3..8], rows 6-8 y[6..8]); the process noise and the limits are the last slice.
static inline void stepOf(const ekfCovSnap_t *s, ekfStep_t *st)
{
    for (int i = 0; i < 3; i++) {
        st->rf[i] = s->rf[i];
        for (int j = 0; j < 3; j++) {
            st->Rdt[i][j] = s->Rdt[i][j];
        }
    }
    st->hdt = 0.5f * s->D;
}

static EKF_FAST_CODE void covG(posEkf_t *e, int c0, int c1)
{
    ekfStep_t st;
    stepOf(&e->cov, &st);
    float (*G)[POS_EKF_N] = e->cov.G;
    for (int c = c0; c < c1; c++) {
        float y[9];
        applyF(&st, e->P[c], y, true, true);
        for (int r = 0; r < 9; r++) {
            G[r][c] = y[r];
        }
    }
}

// rows r0..r1 of P = G F' (r0, r1 in {0, 3, 6, 9}): the upper triangle of the 9x9 block, each entry also to its mirror, and the
// columns 9..14 (the identity rows of F) as G has them
static inline __attribute__((always_inline)) void covRow(posEkf_t *e, const ekfStep_t *st, int r)
{
    float y[9];
    const float *g = e->cov.G[r];
    applyF(st, g, y, r < 3, r < 6);
    for (int c = r; c < 9; c++) {
        e->P[r][c] = y[c];
        e->P[c][r] = y[c];
    }
    for (int c = 9; c < POS_EKF_N; c++) {
        e->P[r][c] = g[c];
        e->P[c][r] = g[c];
    }
}

// the diagonal inside its limits; a variance cut down scales its row and column (the correlation stays)
static inline uint32_t fbits(float x)
{
    uint32_t u;
    memcpy(&u, &x, sizeof(u));
    return u;
}

static EKF_FAST_CODE void covClamp(posEkf_t *e)
{
#ifdef USE_POS_EKF_PROF
    POS_EKF_PROF_SCOPE(POS_EKF_PROF_COVCLAMP);
#endif
    const posEkfParams_t *prm = &e->p;
    static const float lo[5] = { 1e-6f, 1e-6f, 1e-7f, 1e-6f, 1e-9f };
    const float hi[5] = { 100.0f, 4.0f, 10.0f, sq(prm->accBiasMax), sq(prm->gyroBiasMax) };
    // positive floats order like their bit patterns: a negative or NaN diagonal compares outside
    const uint32_t loB[5] = { fbits(lo[0]), fbits(lo[1]), fbits(lo[2]), fbits(lo[3]), fbits(lo[4]) };
    const uint32_t hiB[5] = { fbits(hi[0]), fbits(hi[1]), fbits(hi[2]), fbits(hi[3]), fbits(hi[4]) };
    uint32_t bad = 0;
#pragma GCC unroll 15
    for (int i = 0; i < POS_EKF_N; i++) {
        const uint32_t u = fbits(e->P[i][i]);
        bad |= (u < loB[i / 3]) | (u > hiB[i / 3]);
    }
    if (!bad) {
        return;
    }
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
static EKF_FAST_CODE void zeroCross(float P[POS_EKF_N][POS_EKF_N], int i)
{
    const float d = P[i][i];
    for (int j = 0; j < POS_EKF_N; j++) {
        P[i][j] = P[j][i] = 0.0f;
    }
    P[i][i] = d;
}

// ------------------------------------------------------------------------------------------------ history

// the stored past (position, heading correction) of the newest histNew entries is corrected at once, the older ones
// lazily: a correction (dp, dv, c, dpsi) made tau after histRefUs moves the entry s before histRefUs by
// dp - (tau + s) dv - (tau + s)^2 c / 2, a quadratic in s whose coefficients just add up until the flush
// in chunks of POS_EKF_FLUSH_CHUNK entries (item FLUSH, whatever reads or corrects the history waits until the last one)
#define POS_EKF_FLUSH_CHUNK     10

static __attribute__((noinline)) EKF_FAST_CODE void histFlush(posEkf_t *e)
{
    if (!e->flushOn) {
        if (!e->histDirty) {
            e->histRefUs = e->histUs[e->histHead];
            e->histNew = 0;
            return;
        }
        const int nNewF = e->histNew < e->histCount ? e->histNew : e->histCount;
        e->flushNew = (uint8_t)nNewF;
        e->flushOld = (uint16_t)((int)e->histCount - nNewF);
        e->flushI = 0;
        e->flushOn = true;
    }
    int i = e->flushI;
    const int end = i + POS_EKF_FLUSH_CHUNK < e->flushOld ? i + POS_EKF_FLUSH_CHUNK : e->flushOld;
    for (; i < end; i++) {
        const int k = (e->histHead - e->flushNew - i) & HIST_MASK;
        const int32_t ageUs = (int32_t)(e->histRefUs - e->histUs[k]);
        if (ageUs > POS_EKF_HIST_SPAN_US) {
            i = e->flushOld;            // older entries are never read
            break;
        }
        const float s = ageUs * 1e-6f;
        for (int a = 0; a < 3; a++) {
            e->histP[k][a] += e->histPoly[0][a] + s * (e->histPoly[1][a] + s * e->histPoly[2][a]);
        }
        e->histPsi[k] += e->histPolyPsi;
    }
    e->flushI = (uint16_t)i;
    if (i >= e->flushOld) {
        for (int k = 0; k < 3; k++) {       // (no memset: newlib's is a slow byte loop)
            e->histPoly[k][0] = e->histPoly[k][1] = e->histPoly[k][2] = 0.0f;
        }
        e->histPolyPsi = 0.0f;
        e->histDirty = false;
        e->histRefUs = e->histUs[e->histHead];
        e->histNew = 0;
        e->flushOn = false;
    }
}

static EKF_FAST_CODE void histPush(posEkf_t *e)
{
    const int k = (e->histHead + 1) & HIST_MASK;
    e->histHead = (uint16_t)k;
    e->histUs[k] = e->lastUs;
    memcpy(e->histP[k], e->pos, sizeof(e->histP[k]));
    e->histCos[k] = e->R[0][0];
    e->histSin[k] = e->R[1][0];
    e->histPsi[k] = 0.0f;
    if (e->histCount < POS_EKF_HIST_LEN) {
        e->histCount++;
    }
    if (e->histNew < POS_EKF_HIST_LEN) {
        e->histNew++;
    }
}

// entry k with every correction made so far (position, heading correction)
static EKF_FAST_CODE void histGet(const posEkf_t *e, int k, float p[3], float *psiCorr)
{
    memcpy(p, e->histP[k], 3 * sizeof(float));
    *psiCorr = e->histPsi[k];
    if (e->histDirty && (((int)e->histHead - k) & HIST_MASK) >= (int)e->histNew) {
        const float s = (int32_t)(e->histRefUs - e->histUs[k]) * 1e-6f;
        for (int a = 0; a < 3; a++) {
            p[a] += e->histPoly[0][a] + s * (e->histPoly[1][a] + s * e->histPoly[2][a]);
        }
        *psiCorr += e->histPolyPsi;
    }
}

// the past follows an injected correction made now (lastUs): dp - T dv - T^2/2 c at age T
static __attribute__((noinline)) EKF_FAST_CODE void histCorrect(posEkf_t *e, const float dp[3], const float dv[3], const float c[3], float dpsi)
{
#ifdef USE_POS_EKF_PROF
    POS_EKF_PROF_SCOPE(POS_EKF_PROF_HISTCORR);
#endif
    if (e->histCount == 0) {
        return;
    }
    const uint32_t tu = e->lastUs;
    const int nNew = e->histNew < e->histCount ? e->histNew : e->histCount;
    for (int i = 0; i < nNew; i++) {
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

// the nominal state at a capture time: between two stored entries, or between the newest and the present state
typedef ekfCap_t cap_t;

static EKF_FAST_CODE bool capLocate(const posEkf_t *e, uint32_t captureUs, uint32_t arrivalUs, cap_t *c)
{
#ifdef USE_POS_EKF_PROF
    POS_EKF_PROF_SCOPE(POS_EKF_PROF_CAP);
#endif
    c->D = 0.0f;
    c->fr = 0.0f;
    c->k0 = -1;
    c->toNow = true;
    if ((int32_t)(captureUs - arrivalUs) > FUTURE_FIX_US) {
        return false;
    }
    uint32_t tc = captureUs;
    if ((int32_t)(tc - e->lastUs) > 0) {
        tc = e->lastUs;
    }
    if ((int32_t)(e->lastUs - tc) > POS_EKF_HIST_SPAN_US) {
        return false;
    }
    if (e->histCount == 0) {
        return true;
    }
    const int head = e->histHead;
    int k0 = head;
    if ((int32_t)(e->histUs[head] - tc) > 0) {
        k0 = -2;
        for (int i = 1; i < (int)e->histCount; i++) {
            const int k = (head - i) & HIST_MASK;
            if ((int32_t)(e->histUs[k] - tc) <= 0) {
                k0 = k;
                break;
            }
        }
        if (k0 == -2) {
            return false;
        }
        c->toNow = false;
    }
    c->k0 = k0;
    const uint32_t t1 = c->toNow ? e->lastUs : e->histUs[(k0 + 1) & HIST_MASK];
    const int32_t span = (int32_t)(t1 - e->histUs[k0]);
    c->fr = span > 0 ? clampf((float)(int32_t)(tc - e->histUs[k0]) / (float)span, 0.0f, 1.0f) : 0.0f;
    c->D = (int32_t)(e->lastUs - tc) * 1e-6f;
    return true;
}

static EKF_FAST_CODE void capPos(const posEkf_t *e, const cap_t *c, float pc[3])
{
#ifdef USE_POS_EKF_PROF
    POS_EKF_PROF_SCOPE(POS_EKF_PROF_CAP);
#endif
    if (c->k0 < 0) {
        memcpy(pc, e->pos, 3 * sizeof(float));
        return;
    }
    float p0[3], p1[3], pc0, pc1;
    histGet(e, c->k0, p0, &pc0);
    if (c->toNow) {
        memcpy(p1, e->pos, sizeof(p1));
    } else {
        histGet(e, (c->k0 + 1) & HIST_MASK, p1, &pc1);
    }
    for (int a = 0; a < 3; a++) {
        pc[a] = p0[a] + c->fr * (p1[a] - p0[a]);
    }
}

// the heading at the capture time (libm: heading fixes only): the body x axis (cos, sin) of the segment's ends
// interpolated, one atan2f, plus the interpolated correction
static EKF_FAST_CODE float capPsi(const posEkf_t *e, const cap_t *c)
{
#ifdef USE_POS_EKF_PROF
    POS_EKF_PROF_SCOPE(POS_EKF_PROF_CAP);
#endif
    if (c->k0 < 0) {
        return atan2f(e->R[1][0], e->R[0][0]);
    }
    float p[3], corr0, corr1 = 0.0f;
    histGet(e, c->k0, p, &corr0);
    float cs0 = e->histCos[c->k0], sn0 = e->histSin[c->k0], cs1, sn1;
    if (c->toNow) {
        cs1 = e->R[0][0];
        sn1 = e->R[1][0];
        corr1 = 0.0f;
    } else {
        const int k1 = (c->k0 + 1) & HIST_MASK;
        histGet(e, k1, p, &corr1);
        cs1 = e->histCos[k1];
        sn1 = e->histSin[k1];
    }
    if (c->toNow) {
        // the present state carries no correction of its own: the newest entry's one is the segment's
        corr1 = corr0;
    }
    return atan2f(sn0 + c->fr * (sn1 - sn0), cs0 + c->fr * (cs1 - cs0)) + corr0 + c->fr * (corr1 - corr0);
}

// ------------------------------------------------------------------------------------------------ scalar updates

typedef ekfHRow_t hRow_t;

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

// h = P H^T: P is symmetric, so H's rows of P are summed (contiguous). P is whole when this runs (the scheduler lets a
// covariance step or update finish first)
static void pFlush(posEkf_t *e);

static __attribute__((noinline)) EKF_FAST_CODE void pHt(const posEkf_t *e, const hRow_t *H, float h[POS_EKF_N])
{
#ifdef USE_POS_EKF_PROF
    POS_EKF_PROF_SCOPE(POS_EKF_PROF_PHT);
#endif
    const float *P = &e->P[0][0];
    if (H->n == 7) {
        // the position, drag and tilt rows (7 entries): each output is summed in a register over the 7 rows
        const float *r0 = P + H->idx[0] * POS_EKF_N, *r1 = P + H->idx[1] * POS_EKF_N, *r2 = P + H->idx[2] * POS_EKF_N,
                    *r3 = P + H->idx[3] * POS_EKF_N, *r4 = P + H->idx[4] * POS_EKF_N, *r5 = P + H->idx[5] * POS_EKF_N,
                    *r6 = P + H->idx[6] * POS_EKF_N;
        const float v0 = H->val[0], v1 = H->val[1], v2 = H->val[2], v3 = H->val[3], v4 = H->val[4], v5 = H->val[5],
                    v6 = H->val[6];
#pragma GCC unroll 15
        for (int r = 0; r < POS_EKF_N; r++) {
            float a = v0 * r0[r];
            a += v1 * r1[r];
            a += v2 * r2[r];
            a += v3 * r3[r];
            a += v4 * r4[r];
            a += v5 * r5[r];
            a += v6 * r6[r];
            h[r] = a;
        }
        return;
    }
    const float v0 = H->val[0];
    const float *r0 = P + H->idx[0] * POS_EKF_N;
    for (int r = 0; r < POS_EKF_N; r++) {
        h[r] = v0 * r0[r];
    }
    for (int j = 1; j < H->n; j++) {
        const float v = H->val[j];
        const float *rj = P + H->idx[j] * POS_EKF_N;
#pragma GCC unroll 15
        for (int r = 0; r < POS_EKF_N; r++) {
            h[r] += v * rj[r];
        }
    }
}

// one scalar measurement y (innovation of the nominal state) with noise Rm: Joseph update in its O(n^2) form,
// P <- P - K h' - h K' + S K K' (one triangle, mirrored as it is written); with the optimal gain K = h / S that is
// P - K h', which is what is computed. A frozen state (freeze bit) gets gain zero: Schmidt-consider, the same form with
// that row P_ij - h_i K_j (its variance stays, its covariances with the free states follow). The error estimate dx accumulates
// over a sequence of updates; the innovation seen by this one is y - H dx. gate2 > 0: refuse when it exceeds gate2 S
// (nothing is changed then). The covariance follows as items of their own (pRun): h and K are left in pu (h is pu.h[0]
// itself when the rows were built there).
static __attribute__((noinline)) EKF_FAST_CODE bool scalarFuseH(posEkf_t *e, const hRow_t *H, const float h[POS_EKF_N], float y,
                                                                float Rm, float gate2, uint16_t freeze, float dx[POS_EKF_N],
                                                                float *nis)
{
#ifdef USE_POS_EKF_PROF
    POS_EKF_PROF_SCOPE(POS_EKF_PROF_FUSE);
#endif
    const float S = hDot(H, h) + Rm;
    const float inn = y - hDot(H, dx);
    if (nis) {
        *nis = inn * inn / S;
    }
    if (!(S > 0.0f) || (gate2 > 0.0f && inn * inn > gate2 * S)) {
        return false;
    }
    const float iS = 1.0f / S;
    ekfRank_t *u = &e->pu;
    float *K = u->K[0];
    for (int i = 0; i < POS_EKF_N; i++) {
        K[i] = h[i] * iS;
    }
    if (freeze) {
        for (int i = 0; i < POS_EKF_N; i++) {
            if ((freeze >> i) & 1u) {
                K[i] = 0.0f;
            }
        }
    }
    for (int i = 0; i < POS_EKF_N; i++) {
        dx[i] += K[i] * inn;
    }
    if (h != u->h[0]) {
        memcpy(u->h[0], h, sizeof(u->h[0]));
    }
    u->n = 1;
    u->row = 0;
    u->clamp = false;
    u->freeze = freeze;
    return true;
}

// two independent scalar measurements of the same noise Rm at once (x and y of a position fix): the same update as
// two sequential scalar ones, with the 2x2 innovation covariance S, K = h S^-1, P <- P - K h', in one pass over P
static __attribute__((noinline)) EKF_FAST_CODE bool fuse2(posEkf_t *e, const hRow_t *H0, const float h0[POS_EKF_N],
                                                          const hRow_t *H1, const float h1[POS_EKF_N], const float y[2], float Rm,
                                                          uint16_t freeze, float dx[POS_EKF_N])
{
#ifdef USE_POS_EKF_PROF
    POS_EKF_PROF_SCOPE(POS_EKF_PROF_FUSE);
#endif
    const float s00 = hDot(H0, h0) + Rm, s11 = hDot(H1, h1) + Rm, s01 = hDot(H0, h1);
    const float det = s00 * s11 - s01 * s01;
    if (!(det > 0.0f)) {
        return false;
    }
    const float id = 1.0f / det;
    const float i00 = s11 * id, i11 = s00 * id, i01 = -s01 * id;
    const float n0 = y[0] - hDot(H0, dx), n1 = y[1] - hDot(H1, dx);
    ekfRank_t *u = &e->pu;
    float *K0 = u->K[0], *K1 = u->K[1];
    if (!freeze) {
        for (int i = 0; i < POS_EKF_N; i++) {
            K0[i] = h0[i] * i00 + h1[i] * i01;
            K1[i] = h0[i] * i01 + h1[i] * i11;
            dx[i] += K0[i] * n0 + K1[i] * n1;
        }
    } else {
        for (int i = 0; i < POS_EKF_N; i++) {
            const bool fr = (freeze >> i) & 1u;
            K0[i] = fr ? 0.0f : h0[i] * i00 + h1[i] * i01;
            K1[i] = fr ? 0.0f : h0[i] * i01 + h1[i] * i11;
            dx[i] += K0[i] * n0 + K1[i] * n1;
        }
    }
    if (h0 != u->h[0]) {
        memcpy(u->h[0], h0, sizeof(u->h[0]));
    }
    if (h1 != u->h[1]) {
        memcpy(u->h[1], h1, sizeof(u->h[1]));
    }
    u->n = 2;
    u->row = 0;
    u->clamp = false;
    u->freeze = freeze;
    return true;
}

// the deferred covariance update P <- P - K h' (one triangle, mirrored as it is written) in two slices of rows, balanced by
// their upper-triangle entries (65 and 55 of 120); a state in freeze is Schmidt-consider, its row P_ij - h_i K_j keeps its
// variance
#define POS_EKF_PU_SPLIT1       3           // 42, 42 and 36 of the 120 entries
#define POS_EKF_PU_SPLIT2       7

// The row of the update, entries i..14, entered by its length (Duff's device from the end: the entry m places from the end of the
// row has a constant offset, no loop counter, no address arithmetic)
#define PU_FALL __attribute__((fallthrough))
#define PU_CASES(U) \
    case 15: U(14); PU_FALL; case 14: U(13); PU_FALL; case 13: U(12); PU_FALL; case 12: U(11); PU_FALL; case 11: U(10); PU_FALL; \
    case 10: U(9); PU_FALL; case 9: U(8); PU_FALL; case 8: U(7); PU_FALL; case 7: U(6); PU_FALL; case 6: U(5); PU_FALL; \
    case 5: U(4); PU_FALL; case 4: U(3); PU_FALL; case 3: U(2); PU_FALL; case 2: U(1); PU_FALL; case 1: U(0); break; default: break
#define PU1_ENT(m) { const float v = rowE[-(m)] + a0 * s0E[-(m)]; rowE[-(m)] = v; colE[-(m) * POS_EKF_N] = v; }
#define PU2_ENT(m) { const float v = rowE[-(m)] + a0 * s0E[-(m)] + a1 * s1E[-(m)]; rowE[-(m)] = v; colE[-(m) * POS_EKF_N] = v; }

static __attribute__((noinline)) EKF_FAST_CODE void pRun(posEkf_t *e)
{
    ekfRank_t *u = &e->pu;
    float *P = &e->P[0][0];
    const uint16_t freeze = u->freeze;
    const int i0 = u->row, i1 = i0 == 0 ? POS_EKF_PU_SPLIT1 : (i0 == POS_EKF_PU_SPLIT1 ? POS_EKF_PU_SPLIT2 : POS_EKF_N);
    if (u->n == 1) {
        for (int i = i0; i < i1; i++) {
            float *rowE = P + i * POS_EKF_N + (POS_EKF_N - 1);          // the end of the row
            float *colE = P + (POS_EKF_N - 1) * POS_EKF_N + i;          // its mirror: the end of the column
            const bool fr = (freeze >> i) & 1u;
            const float *s0E = (fr ? u->K[0] : u->h[0]) + (POS_EKF_N - 1);
            const float a0 = -(fr ? u->h[0][i] : u->K[0][i]);
            switch (POS_EKF_N - i) {
            PU_CASES(PU1_ENT);
            }
        }
    } else if (u->n == 2) {
        for (int i = i0; i < i1; i++) {
            float *rowE = P + i * POS_EKF_N + (POS_EKF_N - 1);
            float *colE = P + (POS_EKF_N - 1) * POS_EKF_N + i;
            const bool fr = (freeze >> i) & 1u;
            const float *s0E = (fr ? u->K[0] : u->h[0]) + (POS_EKF_N - 1), *s1E = (fr ? u->K[1] : u->h[1]) + (POS_EKF_N - 1);
            const float a0 = -(fr ? u->h[0][i] : u->K[0][i]), a1 = -(fr ? u->h[1][i] : u->K[1][i]);
            switch (POS_EKF_N - i) {
            PU_CASES(PU2_ENT);
            }
        }
    }
    if (i1 < POS_EKF_N) {
        u->row = (uint8_t)i1;
        return;
    }
    u->n = 0;
    u->row = 0;
    if (u->clamp) {
        covClamp(e);
    }
    e->pGen++;
}

// inject dx into the nominal state (p, v, q left-multiplied by Exp(dth), biases clamped) and carry it into the past
static __attribute__((noinline)) EKF_FAST_CODE void applyCorrection(posEkf_t *e, const float dx[POS_EKF_N])
{
    const posEkfParams_t *prm = &e->p;
    const float *th = dx + ITH, *rf = e->rfMean;
    float c[3], dpsi = 0.0f;
    c[0] = rf[1] * th[2] - rf[2] * th[1];
    c[1] = rf[2] * th[0] - rf[0] * th[2];
    c[2] = rf[0] * th[1] - rf[1] * th[0];
    for (int i = 0; i < 3; i++) {
        c[i] += e->R[i][0] * dx[IBA] + e->R[i][1] * dx[IBA + 1] + e->R[i][2] * dx[IBA + 2];
    }
    const bool rot = th[0] != 0.0f || th[1] != 0.0f || th[2] != 0.0f;
    if (rot) {
        // heading change of the body x axis b = R e1: dpsi = dth_z - b_z (b_x dth_x + b_y dth_y) / (b_x^2 + b_y^2)
        const float bx = e->R[0][0], by = e->R[1][0], bz = e->R[2][0], n = bx * bx + by * by;
        dpsi = th[2];
        if (n > 0.05f) {
            dpsi -= bz * (bx * th[0] + by * th[1]) / n;
        }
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
    }
    histCorrect(e, dx + IP, dx + IV, c, dpsi);
}

// the state correction of a scalar / 2x2 update is an item of its own (the next one after the gain): its dx waits here
static EKF_FAST_CODE void corrDefer(posEkf_t *e, const float dx[POS_EKF_N])
{
    if (e->corrPend) {
        applyCorrection(e, e->corrDx);
    }
    memcpy(e->corrDx, dx, sizeof(e->corrDx));
    e->corrPend = true;
}

// turn the heading to psi + delta (about the world z axis); the heading's own uncertainty restarts
static EKF_COLD void setHeadingTurn(posEkf_t *e, float delta)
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
}

// ... and the past follows and the heading's variance restarts (the second slice of it)
static EKF_COLD void setHeadingPast(posEkf_t *e, float delta)
{
    const float zero[3] = { 0.0f, 0.0f, 0.0f };
    histCorrect(e, zero, zero, zero, delta);
    zeroCross(e->P, ITH + 2);
    e->P[ITH + 2][ITH + 2] = sq(e->p.yawSigma);
    e->pGen++;
}

static EKF_COLD void restartVelXY(posEkf_t *e)
{
    for (int a = 0; a < 2; a++) {
        e->vel[a] = 0.0f;
        zeroCross(e->P, IV + a);
        e->P[IV + a][IV + a] = maxf(e->P[IV + a][IV + a], sq(0.5f));
    }
    e->pGen++;
}

// ------------------------------------------------------------------------------------------------ API: setup

void posEkfParamsDefaults(posEkfParams_t *p)
{
    memset(p, 0, sizeof(*p));
    p->accNoise = 0.10f;
    p->gyroNoise = 0.005f;
    p->accBiasNoise = 0.03f;
    p->gyroBiasNoise = 2e-4f;
    p->accBiasMax = 0.5f;
    p->gyroBiasMax = 0.1f;
    p->accThrK = 4.7f;
    p->accThrKnee = 0.29f;
    p->accThrKSigma = 1.5f;
    p->fixSigma = 0.015f;
    p->fixGate = 5.0f;
    p->fixGateZ = 10.0f;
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
    p->gateVarMin = sq(0.03f);
    p->refusedGateMaxXy = 0.35f;
    p->refusedGateMaxZ = 0.25f;
    p->stepK = 3.0f;
    p->fixVelTol = 0.5f;
    p->dpFixMax = 0.03f;
    p->reanchorResid = 0.02f;
    p->reanchorVelMax = 0.5f;
    p->reanchorLongS = 1.0f;
    p->reanchorMaxLong = 0.15f;
    p->dragK[0] = 0.75f;
    p->dragK[1] = 0.75f;
    p->dragOff[0] = -0.08f;
    p->dragOff[1] = -0.085f;
    p->dragScale = 0;
    p->dragRpmRef = 25000.0f;
    p->dragSigma = 0.55f;
    p->dragGate = 5.0f;
    p->dragInnovMax = 3.0f;
    p->dragDvMax = 0.05f;
    p->dragDecim = 5;
    p->dragEvery = 2;
    p->dragRateMax = 3.0f;
    p->dragOn = true;
    p->zuptSigma = 0.02f;
    p->zuptGate = 3.0f;
    p->zuptDecim = 5;
    p->gyroZeroSigma = 0.01f;
    p->levelSigma = 0.02f;
    p->impactAcc = 4.0f;
    p->tiltRefEvery = 250;
    p->tiltRefSigma = 0.087f;
    p->tiltResetMax = 0.26f;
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
    memcpy(e->lastRa, e->R, sizeof(e->lastRa));
    e->rfMean[2] = GRAV;
    e->histHead = POS_EKF_HIST_LEN - 1;
    e->chain = CHAIN_NONE;
    initCov(e);
}

void posEkfSetQuat(posEkf_t *e, const float q[4])
{
    pFlush(e);
    memcpy(e->q, q, sizeof(e->q));
    qNormalise(e->q);
    qToR(e->q, e->R);
    memcpy(e->lastRa, e->R, sizeof(e->lastRa));
    for (int i = 0; i < 3; i++) {
        zeroCross(e->P, ITH + i);
        e->P[ITH + i][ITH + i] = sq(i < 2 ? e->p.initSigmaTilt : e->p.initSigmaYaw);
    }
    e->pGen++;
    if (e->histCount) {
        e->histCos[e->histHead] = e->R[0][0];
        e->histSin[e->histHead] = e->R[1][0];
        e->histPsi[e->histHead] = 0.0f;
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
    pFlush(e);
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
    e->evGen++;
    e->pGen++;
}

void posEkfZeroHorizontalVelocity(posEkf_t *e)
{
    pFlush(e);
    restartVelXY(e);
}

// ------------------------------------------------------------------------------------------------ decimated updates

// drag: the body x and y specific force of a quad with props is -k v_body (+ bias and offset): a pseudo-measurement
// of the velocity (through the attitude) and of the accelerometer bias. Both axes at once (one 2x2 consider update), or
// the one that is within the innovation limit. Slices: the rows and innovations | their P H' and the gate | the gain
// (the update of a pair or of the one axis; the sequential update of two axes cannot happen: it needs one of them to be refused)
static EKF_COLD void dragSlice1(posEkf_t *e)
{
    const posEkfParams_t *prm = &e->p;
    e->dragPend = false;
    const float *v = e->vel;
    ekfWork_t *w = &e->w;
    hRow_t H[2];
    float y[2];
    bool ok[2];
    for (int a = 0; a < 2; a++) {
        const float u[3] = { e->R[0][a], e->R[1][a], e->R[2][a] };      // body axis a in W
        const float kD = prm->dragK[a] * e->dragScale;
        const float vb = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        y[a] = e->dragFm[a] - (-kD * vb + e->ba[a] + prm->dragOff[a]);
        // (the seven entries without the zero checks of hAdd: this row is built every drag window)
        static const uint8_t idx[6] = { IV, IV + 1, IV + 2, ITH, ITH + 1, ITH + 2 };
        const float val[6] = { -kD * u[0], -kD * u[1], -kD * u[2], -kD * (u[1] * v[2] - u[2] * v[1]),
                               -kD * (u[2] * v[0] - u[0] * v[2]), -kD * (u[0] * v[1] - u[1] * v[0]) };
        for (int j = 0; j < 6; j++) {
            H[a].idx[j] = idx[j];
            H[a].val[j] = val[j];
        }
        H[a].idx[6] = (uint8_t)(IBA + a);
        H[a].val[6] = 1.0f;
        H[a].n = 7;
        ok[a] = !(prm->dragInnovMax > 0.0f && fabsf(y[a]) > prm->dragInnovMax);
        e->dragInnov[a] = y[a];
    }
    e->dragNis = 0.0f;
    if (ok[0] && ok[1]) {
        w->n = 2;
        w->H[0] = H[0];
        w->H[1] = H[1];
        w->y[0] = y[0];
        w->y[1] = y[1];
    } else if (ok[0] || ok[1]) {
        const int a = ok[1] ? 1 : 0;
        w->n = 1;
        w->pass = (uint8_t)a;
        w->H[0] = H[a];
        w->y[0] = y[a];
        e->dragRejected++;              // (the axis that is refused)
    } else {
        e->dragRejected += 2;
        return;
    }
    chainTo(e, POS_EKF_ITEM_DRAG1, 1);
}

static EKF_COLD void dragSlice2(posEkf_t *e)
{
    const posEkfParams_t *prm = &e->p;
    ekfWork_t *w = &e->w;
    pHt(e, &w->H[0], e->pu.h[0]);
    if (w->n == 2) {
        pHt(e, &w->H[1], e->pu.h[1]);
        const float Rm = sq(prm->dragSigma);
        const float s00 = hDot(&w->H[0], e->pu.h[0]) + Rm, s11 = hDot(&w->H[1], e->pu.h[1]) + Rm, s01 = hDot(&w->H[0], e->pu.h[1]);
        const float det = s00 * s11 - s01 * s01;
        const float *y = w->y;
        const float nis = (y[0] * y[0] * s11 - 2.0f * y[0] * y[1] * s01 + y[1] * y[1] * s00) / det;
        e->dragNis = nis;
        if (!(det > 0.0f && nis <= 2.0f * sq(prm->dragGate))) {
            e->dragRejected += 2;
            e->chain = CHAIN_NONE;
            return;
        }
    }
    chainTo(e, POS_EKF_ITEM_DRAG1, 2);
}

static EKF_COLD void dragSlice3(posEkf_t *e)
{
    const posEkfParams_t *prm = &e->p;
    ekfWork_t *w = &e->w;
    const float Rm = sq(prm->dragSigma);
    float dx[POS_EKF_N];
    zeroN(dx);
    bool fused;
    e->chain = CHAIN_NONE;
    if (w->n == 2) {
        fused = fuse2(e, &w->H[0], e->pu.h[0], &w->H[1], e->pu.h[1], w->y, Rm, DRAG_FREEZE, dx);
        if (fused) {
            e->dragFused += 2;
        }
    } else {
        float nis = 0.0f;
        fused = scalarFuseH(e, &w->H[0], e->pu.h[0], w->y[0], Rm, sq(prm->dragGate), DRAG_FREEZE, dx, &nis);
        if (fused) {
            e->dragFused++;
        } else {
            e->dragRejected++;
        }
        e->dragNis = w->pass ? nis : 0.0f;
    }
    if (fused) {
        // one drag update moves the horizontal velocity and the bias by little
        for (int i = 0; i < 2; i++) {
            if (prm->dragDvMax > 0.0f) {
                dx[IV + i] = clampf(dx[IV + i], -prm->dragDvMax, prm->dragDvMax);
            }
            if (prm->dbFixMax > 0.0f) {
                dx[IBA + i] = clampf(dx[IBA + i], -prm->dbFixMax, prm->dbFixMax);
            }
        }
        corrDefer(e, dx);
    }
}

// turn the attitude so that the measured body up vector is up (heading untouched); the tilt starts again with sigma
static EKF_COLD void alignTilt(posEkf_t *e, const float fm[3], float fn, float sigma)
{
    const float k = 1.0f / fn;
    const float ub[3] = { fm[0] * k, fm[1] * k, fm[2] * k };
    float uw[3], ax[3], da[POS_EKF_N];
    zeroN(da);
    for (int i = 0; i < 3; i++) {
        uw[i] = e->R[i][0] * ub[0] + e->R[i][1] * ub[1] + e->R[i][2] * ub[2];
    }
    ax[0] = uw[1];              // uw x e3
    ax[1] = -uw[0];
    const float s = sqrtf(ax[0] * ax[0] + ax[1] * ax[1]);
    if (s > 1e-6f) {
        const float ang = atan2f(s, uw[2]) / s;
        da[ITH] = ax[0] * ang;
        da[ITH + 1] = ax[1] * ang;
        applyCorrection(e, da);
    }
    for (int i = 0; i < 2; i++) {
        zeroCross(e->P, ITH + i);
        e->P[ITH + i][ITH + i] = sq(sigma);
    }
    e->tiltInit = true;
    e->pGen++;
}

// the tilt anchored to Betaflight's attitude (a complementary filter on the same IMU: its tilt does not drift off the way
// a bad drag or vision episode can pull this one): the body up vector R' e3 against Betaflight's, two scalar updates
// on dth_x, dth_y as one 2x2 gated update, or a hard reset of the tilt when they differ by tiltResetMax. Slices: the
// rows (or the reset) | their P H' and the gate (again after the doubted covariance is raised) | the 2x2 gain
static EKF_COLD void tiltSlice1(posEkf_t *e)
{
    const posEkfParams_t *prm = &e->p;
    ekfWork_t *w = &e->w;
    e->tiltPend = false;
    const float *up = e->tiltUp;
    const float un = sqrtf(up[0] * up[0] + up[1] * up[1] + up[2] * up[2]);
    if (!(un > 0.5f)) {
        return;
    }
    const float iu = 1.0f / un;
    const float u[3] = { up[0] * iu, up[1] * iu, up[2] * iu };
    const float cs = u[0] * e->R[2][0] + u[1] * e->R[2][1] + u[2] * e->R[2][2];
    if (e->tiltCosFor != prm->tiltResetMax) {       // (the limit's cosine, taken again when the limit changes)
        e->tiltCosFor = prm->tiltResetMax;
        e->tiltCosReset = cosf(prm->tiltResetMax);
    }
    if (cs < e->tiltCosReset) {
        alignTilt(e, u, 1.0f, prm->tiltRefSigma);
        for (int a = 0; a < 3; a++) {
            e->P[IV + a][IV + a] = maxf(e->P[IV + a][IV + a], sq(0.3f));
        }
        e->pGen++;
        e->tiltResets++;
        return;
    }
    for (int i = 0; i < 2; i++) {
        w->H[i].n = 0;
        hAdd(&w->H[i], ITH, e->R[1][i]);
        hAdd(&w->H[i], ITH + 1, -e->R[0][i]);
        w->y[i] = u[i] - e->R[2][i];
        e->tiltRefInnov[i] = w->y[i];
    }
    w->pass = 0;
    chainTo(e, POS_EKF_ITEM_TILT1, 1);
}

static EKF_COLD void tiltSlice2(posEkf_t *e)
{
    const posEkfParams_t *prm = &e->p;
    ekfWork_t *w = &e->w;
    const float Rm = sq(prm->tiltRefSigma);
    const float *y = w->y;
    pHt(e, &w->H[0], e->pu.h[0]);
    pHt(e, &w->H[1], e->pu.h[1]);
    const float s00 = hDot(&w->H[0], e->pu.h[0]) + Rm, s11 = hDot(&w->H[1], e->pu.h[1]) + Rm, s01 = hDot(&w->H[0], e->pu.h[1]);
    const float det = s00 * s11 - s01 * s01;
    const float nis = (y[0] * y[0] * s11 - 2.0f * y[0] * y[1] * s01 + y[1] * y[1] * s00) / det;
    if (!(det > 0.0f) || nis > 25.0f) {
        e->tiltRefRejected++;
        e->chain = CHAIN_NONE;
        return;
    }
    if (w->pass == 0 && nis > 4.0f) {
        // the tilt covariance is doubted when Betaflight disagrees by more than 2 sigma (an over-confident drag or
        // vision episode has collapsed it): raised to what that disagreement implies, then the update runs again
        const float v = 0.25f * (y[0] * y[0] + y[1] * y[1]);
        e->P[ITH][ITH] = maxf(e->P[ITH][ITH], v);
        e->P[ITH + 1][ITH + 1] = maxf(e->P[ITH + 1][ITH + 1], v);
        e->pGen++;
        w->pass = 1;
        return;                     // (this slice again)
    }
    chainTo(e, POS_EKF_ITEM_TILT1, 2);
}

static EKF_COLD void tiltSlice3(posEkf_t *e)
{
    ekfWork_t *w = &e->w;
    float dx[POS_EKF_N];
    zeroN(dx);
    e->chain = CHAIN_NONE;
    fuse2(e, &w->H[0], e->pu.h[0], &w->H[1], e->pu.h[1], w->y, sq(e->p.tiltRefSigma), 0, dx);
    corrDefer(e, dx);
    e->tiltRefFused++;
}

// an impact (a hop, a landing, a collision): what the estimate knew of the velocity, and of where it is horizontally, is
// doubted. The variances are opened, their correlations dropped, and the fix channels' budgets restart; for 0.5 s the
// xy gate has no strict cap, step check or dp clamp (z keeps its absolute cap)
static EKF_COLD void impactItem(posEkf_t *e)
{
    e->impactPend = false;
    e->evGen++;
    for (int a = 0; a < 2; a++) {
        e->P[IV + a][IV + a] = maxf(e->P[IV + a][IV + a], sq(0.5f));
        e->P[IP + a][IP + a] = maxf(e->P[IP + a][IP + a], sq(0.15f));
        e->P[IBA + a][IBA + a] = maxf(e->P[IBA + a][IBA + a], sq(0.1f));
        zeroCross(e->P, IV + a);
        zeroCross(e->P, IP + a);
        zeroCross(e->P, IBA + a);
    }
    e->P[IV + 2][IV + 2] = maxf(e->P[IV + 2][IV + 2], sq(0.5f));
    zeroCross(e->P, IV + 2);
    e->pGen++;
    posEkfChan_t *ch[2] = { &e->xy, &e->z };
    for (int i = 0; i < 2; i++) {
        ch[i]->lastFixCapUs = e->lastUs;
        ch[i]->rejectRun = 0;
        ch[i]->prevValid = false;
    }
}

// the scalar update of a row whose P H' is computed here (it ends in pu)
static EKF_FAST_CODE bool scalarFuse(posEkf_t *e, const hRow_t *H, float y, float Rm, float gate2, uint16_t freeze,
                                     float dx[POS_EKF_N], float *nis)
{
    pHt(e, H, e->pu.h[0]);
    return scalarFuseH(e, H, e->pu.h[0], y, Rm, gate2, freeze, dx, nis);
}

// on the ground: one of zero velocity x/y/z, zero rotation rate x/y/z, gravity direction x/y per window; the
// rate and gravity ones only when disarmed and still
static EKF_COLD void groundItem(posEkf_t *e)
{
    const posEkfParams_t *prm = &e->p;
    e->gndPend = false;
    float fn = 0.0f;
    for (int i = 0; i < 3; i++) {
        fn += e->gndFm[i] * e->gndFm[i];
    }
    fn = sqrtf(fn);
    const bool still = e->gndStill;
    if (still && !e->tiltInit && fn > 1.0f) {
        alignTilt(e, e->gndFm, fn, 2.0f * prm->levelSigma);     // one window's noise is in it: the next ones refine
        return;
    }
    int idx = e->gndNext;
    for (int tries = 0; tries < 8; tries++) {
        const bool ok = idx < 3 || (still && idx < 6) || (still && e->tiltInit && fn > 1.0f);
        if (ok) {
            break;
        }
        idx = (idx + 1) & 7;
    }
    e->gndNext = (uint8_t)((idx + 1) & 7);
    hRow_t H;
    H.n = 0;
    float y, R, gate2 = 0.0f;
    uint16_t freeze = 0;
    if (idx < 3) {
        const float v = e->vel[idx];
        const bool held = e->gndIdle || (idx == 2 && v < 0.0f);     // the floor forbids it
        if (held && fabsf(v) > ZUPT_RESET_V) {
            e->vel[idx] = 0.0f;
            zeroCross(e->P, IV + idx);
            e->P[IV + idx][IV + idx] = sq(ZUPT_RESET_SIGMA);
            e->pGen++;
            e->velResets++;
            return;
        }
        hAdd(&H, IV + idx, 1.0f);
        y = -v;
        R = sq(prm->zuptSigma);
        freeze = e->gndKeepBias ? KEEP_BIAS_FREEZE : 0;
        if (idx == 2 && !held) {
            gate2 = sq(prm->zuptGate);      // (0 = no gate)
        }
    } else if (idx < 6) {
        hAdd(&H, IBG + idx - 3, 1.0f);
        y = e->gndWm[idx - 3] - e->bg[idx - 3];
        R = sq(prm->gyroZeroSigma);
    } else {
        const int i = idx - 6;
        hAdd(&H, ITH, GRAV * e->R[1][i]);
        hAdd(&H, ITH + 1, -GRAV * e->R[0][i]);
        hAdd(&H, IBA + i, 1.0f);
        y = e->gndFm[i] * (GRAV / fn) - (GRAV * e->R[2][i] + e->ba[i]);
        R = sq(prm->levelSigma * GRAV);
    }
    float dx[POS_EKF_N];
    zeroN(dx);
    if (scalarFuse(e, &H, y, R, gate2, freeze, dx, NULL)) {
        corrDefer(e, dx);
        e->pu.clamp = true;         // (the diagonal limits follow the deferred covariance update)
    }
}

// the window sums of the drag / ground updates: at the end of a window the pending scalar is armed
static __attribute__((noinline)) EKF_FAST_CODE void windowAccum(posEkf_t *e, const posEkfInput_t *in)
{
    const posEkfParams_t *prm = &e->p;
    const uint8_t mode = in->onGround ? 1 : (in->airborne ? 2 : 0);
    if (mode != e->accMode) {
        e->accMode = mode;
        e->accCount = 0;
        // an update armed by the other mode's last window is stale (the work items wait their turn behind the fix
        // stages): a zero-velocity update after the lift-off would take the climb back out
        if (mode != 1) {
            e->gndPend = false;
        }
        if (mode != 2) {
            e->dragPend = false;
        }
    }
    if (mode == 0) {
        return;
    }
    if (e->accCount == 0) {
        e->accDt = e->accOff = e->accThrMax = e->accRpm = 0.0f;
        e->accDVel[0] = e->accDVel[1] = e->accDVel[2] = 0.0f;       // (no memset: newlib's is a slow byte loop)
        e->accDTheta[0] = e->accDTheta[1] = e->accDTheta[2] = 0.0f;
    }
    e->accDt += in->dt;
    if (mode == 1) {
        e->accThrMax = maxf(e->accThrMax, in->throttle);        // disarmed: no throttle in the window
    } else if (prm->dragScale) {
        e->accOff += prm->accThrK * maxf(0.0f, in->throttle - prm->accThrKnee) * in->dt;
        e->accRpm += in->rpm;
    }
    for (int i = 0; i < 3; i++) {
        e->accDVel[i] += in->dVel[i];
        e->accDTheta[i] += in->dTheta[i];
    }
    e->accCount++;
    const uint8_t need = mode == 1 ? prm->zuptDecim : prm->dragDecim;
    if (e->accDt < (need ? need : 1) * POS_EKF_STEP_DT - 1e-4f) {      // a window is `need` steps of 4 ms of time
        return;
    }
    const float iT = 1.0f / e->accDt;
    const uint8_t winSteps = e->accCount ? e->accCount : 1;
    e->accCount = 0;
    float fm[3], wm[3], wn2 = 0.0f;
    for (int i = 0; i < 3; i++) {
        fm[i] = e->accDVel[i] * iT;
        wm[i] = e->accDTheta[i] * iT;
        wn2 += sq(wm[i] - e->bg[i]);
    }
    if (mode == 2) {
        if (!prm->dragOn || wn2 > sq(prm->dragRateMax)) {
            return;
        }
        float sc = 1.0f;
        const float rpm = e->accRpm / (float)winSteps;
        if (prm->dragScale == 2 && rpm > 0.0f && prm->dragRpmRef > 0.0f) {
            sc = rpm / prm->dragRpmRef;
        } else if (prm->dragScale >= 1) {
            sc = clampf((fm[2] - e->ba[2] + e->accOff * iT) / GRAV, 0.3f, 3.0f);
        }
        const uint8_t every = prm->dragEvery ? prm->dragEvery : 1;
        if (++e->dragWin < every) {
            return;
        }
        e->dragWin = 0;
        memcpy(e->dragFm, fm, sizeof(fm));
        e->dragScale = sc;
        e->dragPend = true;
    } else {
        const float fn = sqrtf(fm[0] * fm[0] + fm[1] * fm[1] + fm[2] * fm[2]);
        memcpy(e->gndFm, fm, sizeof(fm));
        memcpy(e->gndWm, wm, sizeof(wm));
        e->gndDisarmed = e->accThrMax <= 0.001f;
        e->gndIdle = e->accThrMax < ZUPT_IDLE_THR;
        e->gndStill = e->gndDisarmed && wn2 < sq(LEVEL_RATE_MAX) && fabsf(fn - GRAV) < LEVEL_ACC_TOL;
        e->gndKeepBias = in->zuptKeepBias;
        e->gndPend = true;
    }
}

// ------------------------------------------------------------------------------------------------ vision fixes

// the 0.5 s after an impact: the horizontal channel's strict shaping is off
static inline bool impactOpen(const posEkf_t *e)
{
    return e->impacts && (int32_t)(e->lastUs - e->impactUs) < 500000;
}

static float fixBudget(const posEkfParams_t *prm, float gateVel, float T)
{
    return sq(prm->fixSigma) + sq(gateVel * T) + sq(0.5f * prm->gateAcc * T * T);
}

// dp_i(tc) = dp_i - D dv_i - D^2/2 ([Rf]x dth + R dba)_i
static EKF_FAST_CODE void buildHpos(const posEkf_t *e, int i, float D, hRow_t *H)
{
#ifdef USE_POS_EKF_PROF
    POS_EKF_PROF_SCOPE(POS_EKF_PROF_BUILDH);
#endif
    H->idx[0] = (uint8_t)(IP + i);
    H->val[0] = 1.0f;
    if (!(D > 0.0f)) {
        H->n = 1;
        return;
    }
    const float k = -0.5f * D * D, *rf = e->rfMean;
    const int j1 = i == 2 ? 0 : i + 1, j2 = j1 == 2 ? 0 : j1 + 1;      // ([rf]x)_{i,j1} = -rf_j2, ([rf]x)_{i,j2} = rf_j1
    H->idx[1] = (uint8_t)(IV + i);
    H->val[1] = -D;
    H->idx[2] = (uint8_t)(ITH + j1);
    H->val[2] = -k * rf[j2];
    H->idx[3] = (uint8_t)(ITH + j2);
    H->val[3] = k * rf[j1];
    for (int j = 0; j < 3; j++) {
        H->idx[4 + j] = (uint8_t)(IBA + j);
        H->val[4 + j] = k * e->R[i][j];
    }
    H->n = 7;
}

// dpsi = dth_z - b_z (b_x dth_x + b_y dth_y) / (b_x^2 + b_y^2), b = body x axis in W; dth(tc) = dth + D R dbg
static EKF_FAST_CODE void buildHyaw(const posEkf_t *e, float D, hRow_t *H)
{
#ifdef USE_POS_EKF_PROF
    POS_EKF_PROF_SCOPE(POS_EKF_PROF_BUILDH);
#endif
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

// the refused run's innovations per axis: running sums of tau = capture time since the run began, y, tau y, y^2
static EKF_FAST_CODE void runAdd(posEkfChan_t *ch, const int *ax, int n, const float *y, uint32_t captureUs)
{
    if (ch->rejectRun == 0) {
        ch->runCap0Us = captureUs;
        ch->runN = ch->runSt = ch->runSt2 = 0.0f;
        for (int i = 0; i < n; i++) {
            ch->runSy[ax[i]] = ch->runSty[ax[i]] = ch->runSy2[ax[i]] = 0.0f;
        }
    }
    const float tau = (int32_t)(captureUs - ch->runCap0Us) * 1e-6f;
    ch->runN += 1.0f;
    ch->runSt += tau;
    ch->runSt2 += tau * tau;
    for (int i = 0; i < n; i++) {
        ch->runSy[ax[i]] += y[i];
        ch->runSty[ax[i]] += tau * y[i];
        ch->runSy2[ax[i]] += y[i] * y[i];
    }
}

// strict re-anchor: the run (and this fix) as a line y(t) = a + b (t - t_now) per axis; true when it is smooth
// (rms about the line, slope) and the offset a is small, or smaller than reanchorMaxLong after a long run
static EKF_COLD bool runFit(const posEkfChan_t *ch, const posEkfParams_t *prm, const int *ax, int n, const float *y,
                   uint32_t captureUs, float aOut[2], float bOut[2])
{
    const float tau = (int32_t)(captureUs - ch->runCap0Us) * 1e-6f;
    const float cnt = ch->runN + 1.0f;
    const float St = ch->runSt + tau, St2 = ch->runSt2 + tau * tau;
    const float den = cnt * St2 - St * St;
    if (!(den > 1e-6f)) {
        return false;
    }
    for (int i = 0; i < n; i++) {
        const int a = ax[i];
        const float Sy = ch->runSy[a] + y[i], Sty = ch->runSty[a] + tau * y[i], Sy2 = ch->runSy2[a] + y[i] * y[i];
        const float b = (cnt * Sty - St * Sy) / den;
        const float a0 = (Sy - b * St) / cnt;
        const float rms = sqrtf(maxf(0.0f, Sy2 - a0 * Sy - b * Sty) / cnt);
        const float aNow = a0 + b * tau;
        const bool near = fabsf(aNow) <= prm->reanchorMax ||
                          (tau >= prm->reanchorLongS && fabsf(aNow) <= prm->reanchorMaxLong);
        if (rms > prm->reanchorResid || fabsf(b) > prm->reanchorVelMax || !near) {
            return false;
        }
        aOut[i] = aNow;
        bOut[i] = b;
    }
    return true;
}

// the policy of a channel's fix (axes ax[0..n-1]), in two parts around the rows' P H': first fix and resets take the position,
// otherwise the gate. Strict (in flight, settled): a floor and a cap on the gate's variance, a check of the step from the
// previous fix's innovation, a re-anchor only for a run that is a smooth line (runFit). chanPre: the innovation, the step
// check, the first fix / re-anchor decision (CH_RESET: done, the position taken; CH_FUSE: the rows are built in e->w.H);
// chanGate: the gate on the rows (hout = P H' of each) and the refusal's bookkeeping (CH_REFUSED / CH_FUSE).
static __attribute__((noinline)) EKF_FAST_CODE int chanPre(posEkf_t *e, posEkfChan_t *ch, const int *ax, int n, bool strictFlag,
                                                           float gateVel, const float pos[3], uint32_t captureUs,
                                                           uint32_t arrivalUs)
{
    const posEkfParams_t *prm = &e->p;
    ekfWork_t *w = &e->w;
    const float *pc = w->pc;
    const float D = w->c.D, Rn = w->Rn;
    float *y = w->y;
    for (int i = 0; i < n; i++) {
        y[i] = pos[ax[i]] - pc[ax[i]];
        ch->lastInnov[ax[i]] = y[i];
    }
    ch->lastRxUs = arrivalUs;
    ch->lastFixDelay = D;
    const bool strict = strictFlag && ch->initialised && gateVel > 0.0f;
    const float gap = clampf((int32_t)(captureUs - ch->lastFixCapUs) * 1e-6f, 0.0f, 2.0f);
    const bool first = !ch->initialised;

    const bool opened = impactOpen(e);
    bool stepBad = false;
    if (strict && !opened && ch->prevValid) {
        const float dt = (int32_t)(captureUs - ch->prevCapUs) * 1e-6f;
        if (dt >= 0.0f && dt < 0.2f) {
            float d2 = 0.0f;
            for (int i = 0; i < n; i++) {
                d2 += sq(y[i] - ch->prevInnov[ax[i]]);
            }
            stepBad = d2 > sq(prm->stepK * 1.41421356f * sqrtf(Rn) + prm->fixVelTol * dt);
        }
    }
    bool reset = first, anchor = false;
    float aFit[2] = { 0, 0 }, bFit[2] = { 0, 0 };
    if (!reset && ch->rejectRun >= REJECT_RUN_RESET) {
        if (!strict) {
            reset = true;
        } else if (runFit(ch, prm, ax, n, y, captureUs, aFit, bFit)) {
            reset = anchor = true;
        }
    }
    if (reset) {
        // (the position is taken by the next slice, chanApplyReset)
        w->anchor = anchor;
        w->inflate = !first && !strictFlag;
        for (int i = 0; i < n; i++) {
            w->aFit[i] = aFit[i];
            w->bFit[i] = bFit[i];
        }
        return CH_RESET;
    }
    w->strict = strict;
    w->gap = gap;
    w->opened = opened;
    w->stepBad = stepBad;
    for (int i = 0; i < n; i++) {
        buildHpos(e, ax[i], D, &w->H[i]);
    }
    return CH_FUSE;
}

// the position of a channel's first fix, or of a re-anchor, is taken: p and v move, their variances restart, the past follows
static EKF_COLD void chanApplyReset(posEkf_t *e, posEkfChan_t *ch, const int *ax, int n,
                                                                   uint32_t captureUs, uint32_t arrivalUs)
{
    const ekfWork_t *w = &e->w;
    const float *y = w->y, *aFit = w->aFit, *bFit = w->bFit;
    const float Rn = w->Rn;
    const bool anchor = w->anchor, inflate = w->inflate;
    {
        float dp[3] = { 0.0f, 0.0f, 0.0f }, dv[3] = { 0.0f, 0.0f, 0.0f };
        const float zero[3] = { 0.0f, 0.0f, 0.0f };
        for (int i = 0; i < n; i++) {
            const int a = ax[i];
            dp[a] = anchor ? aFit[i] : y[i];
            dv[a] = bFit[i];
            e->pos[a] += dp[a];
            e->vel[a] += dv[a];
            zeroCross(e->P, IP + a);
            e->P[IP + a][IP + a] = Rn;
            if (anchor) {
                // the fixes say where it is and how fast it moves: the velocity is open again, uncorrelated
                zeroCross(e->P, IV + a);
                e->P[IV + a][IV + a] = maxf(e->P[IV + a][IV + a], sq(0.1f));
            }
            if (inflate) {
                e->P[IV + a][IV + a] = maxf(e->P[IV + a][IV + a], sq(0.5f));
                e->P[IBA + a][IBA + a] = maxf(e->P[IBA + a][IBA + a], sq(0.5f));
            }
        }
        histCorrect(e, dp, dv, zero, 0.0f);
        e->pGen++;
        ch->initialised = true;
        ch->rejectRun = 0;
        ch->lastFixUs = arrivalUs;
        ch->lastFixCapUs = captureUs;
        ch->fused++;
        ch->prevValid = true;
        ch->prevCapUs = captureUs;
        for (int i = 0; i < n; i++) {
            ch->prevInnov[ax[i]] = 0.0f;
        }
    }
}

static __attribute__((noinline)) EKF_FAST_CODE int chanGate(posEkf_t *e, posEkfChan_t *ch, const int *ax, int n, float gateSigmas,
                                                            float gateVel, uint32_t captureUs, const float hout[2][POS_EKF_N])
{
    const posEkfParams_t *prm = &e->p;
    const ekfWork_t *w = &e->w;
    const float *y = w->y;
    const hRow_t *Hout = w->H;
    const float Rd = w->Rd;
    const bool strict = w->strict, opened = w->opened, stepBad = w->stepBad;
    const float gap = w->gap;
    // the gate: the 2-dof (1-dof) NIS of the marginal H P H' + R, in strict mode with each variance capped by the
    // error budget of the IMU's prediction since the last fused fix (frozen while a run of fixes is refused) and
    // floored (a P that has collapsed must not make the gate collapse with it)
    float Spp[2][2] = { { 0 } };
    for (int i = 0; i < n; i++) {
        for (int j = i; j < n; j++) {
            Spp[i][j] = hDot(&Hout[i], hout[j]);
        }
    }
    float rt[2] = { 1.0f, 1.0f };
    if (strict && !opened) {
        // the budget stops growing with the time since the last fused fix when a run of refusals begins, but then it
        // keeps growing at half rate with the run's length (a vision that disagrees consistently wins slowly), up to
        // refusedGateMaxXy / Z; a fix that fails the step check is refused whatever the budget
        float budget = fixBudget(prm, gateVel, gap);
        if (ch->rejectRun) {
            const float runT = (int32_t)(captureUs - ch->runCap0Us) * 1e-6f;
            const float b0 = fixBudget(prm, gateVel, ch->gapAtRun);
            budget = minf(fixBudget(prm, gateVel, ch->gapAtRun + 0.5f * maxf(runT, 0.0f)),
                          maxf(b0, sq(n == 1 ? prm->refusedGateMaxZ : prm->refusedGateMaxXy)));
            budget = maxf(budget, b0);
        }
        for (int i = 0; i < n; i++) {
            const float v = maxf(prm->gateVarMin, minf(Spp[i][i], budget));
            rt[i] = sqrtf(v / maxf(Spp[i][i], 1e-9f));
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
    ch->prevValid = true;
    ch->prevCapUs = captureUs;
    for (int i = 0; i < n; i++) {
        ch->prevInnov[ax[i]] = y[i];
    }
    // strict: an absolute distance cap on what a fix may disagree by, in z always, in xy during a refused run (a vision
    // that is consistent but wrong must stay refused: the guards land the quad)
    float yn2 = 0.0f;
    for (int i = 0; i < n; i++) {
        yn2 += y[i] * y[i];
    }
    const float cap = n == 1 ? prm->refusedGateMaxZ : prm->refusedGateMaxXy;
    const bool tooFar = strict && (n == 1 || ch->rejectRun > 0) && cap > 0.0f && yn2 > sq(cap);
    if (stepBad || tooFar || (gateSigmas > 0.0f && nis > sq(gateSigmas))) {
        for (int i = 0; i < n; i++) {
            const int a = ax[i];
            if (ch->rejectRun == 0) {
                ch->runMin[a] = ch->runMax[a] = y[i];
            } else {
                ch->runMin[a] = minf(ch->runMin[a], y[i]);
                ch->runMax[a] = maxf(ch->runMax[a], y[i]);
            }
        }
        runAdd(ch, ax, n, y, captureUs);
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

// the oldest slot is done: the queue is a ring, first in, first out
static EKF_FAST_CODE void fixFinish(posEkf_t *e)
{
    posEkfFixSlot_t *f = &e->fq[e->fqHead];
    e->lastFixFlags = f->mask;
    e->fixSeq++;
    f->used = false;
    e->fqHead = (uint8_t)((e->fqHead + 1) % POS_EKF_FIXQ);
    e->fqCount--;
}

// the stage after `from` that has something to do (the slot is complete when there is none: stage FS_END)
static EKF_FAST_CODE void fixAdvance(posEkfFixSlot_t *f, int from)
{
    int s = from + 1;
    for (; s < FS_END; s++) {
        if (s == FS_YAW && f->hasYaw) {
            break;
        }
        if (s == FS_XYG && (f->chanMask & POS_EKF_FIX_XY)) {
            break;
        }
        if (s == FS_XYF && f->decXY == CH_FUSE) {
            break;
        }
        if (s == FS_Z && (f->chanMask & POS_EKF_FIX_Z)) {
            break;
        }
    }
    f->stage = (uint8_t)s;
}

// strict: one fix moves the position, the velocity and the biases by little, over all its stages
static inline float clampApplied(float *applied, float d, float lim)
{
    const float now = clampf(*applied + d, -lim, lim);
    const float out = now - *applied;
    *applied = now;
    return out;
}

static EKF_PROF_SPILL void clampFix(const posEkfParams_t *prm, posEkfFixSlot_t *f, float dx[POS_EKF_N], bool noDp)
{
    for (int i = 0; i < 3; i++) {
        if (!noDp && dx[IP + i] != 0.0f && prm->dpFixMax > 0.0f) {
            dx[IP + i] = clampApplied(&f->dpApplied[i], dx[IP + i], prm->dpFixMax);
        }
        if (dx[IV + i] != 0.0f && prm->dvFixMax > 0.0f) {
            dx[IV + i] = clampApplied(&f->dvApplied[i], dx[IV + i], prm->dvFixMax);
        }
        if (dx[IBA + i] != 0.0f && prm->dbFixMax > 0.0f) {
            dx[IBA + i] = clampApplied(&f->dbaApplied[i], dx[IBA + i], prm->dbFixMax);
        }
    }
}


// ---- the stages of a fix: each is a chain of slices (the first captures, the last updates the state and P is applied by the
// items of pRun), the next one is e->chain + e->sph; a slice that ends its stage calls fixStageDone

// the oldest fix has run its last slice of a stage: on to the next one, or complete (when its covariance update and
// correction have run)
static EKF_FAST_CODE void fixStageDone(posEkf_t *e)
{
    e->chain = CHAIN_NONE;
    posEkfFixSlot_t *f = &e->fq[e->fqHead];
    fixAdvance(f, f->stage);
    if (f->stage == FS_END) {
        if (e->pu.n || e->corrPend) {
            e->fixWait = true;      // complete when they have run (fixSettle)
        } else {
            fixFinish(e);
        }
    }
}

// the first slice of every stage: where the capture time is in the history, the noise of the fix with the delay's
static EKF_FAST_CODE bool fixCapture(posEkf_t *e, posEkfFixSlot_t *f)
{
    const posEkfParams_t *prm = &e->p;
    ekfWork_t *w = &e->w;
    e->evGen++;
    if (!capLocate(e, f->captureUs, f->arrivalUs, &w->c)) {
        e->staleFixes++;
        f->mask = 0;
        e->chain = CHAIN_NONE;
        fixFinish(e);
        return false;
    }
    w->Rn = sq(f->sigma > 0.0f ? f->sigma : prm->fixSigma);
    w->Rd = w->Rn + (prm->fixDelayNoise > 0.0f ? sq(prm->accNoise) * w->c.D * w->c.D * w->c.D * (1.0f / 3.0f) : 0.0f);
    return true;
}

static const int axXY[2] = { 0, 1 };
static const int axZ[1] = { 2 };

// YAW: the heading fix: the innovation (atan2f at the capture time) and its row | P H' and the scalar update
static __attribute__((noinline)) EKF_FAST_CODE void yawSlice1(posEkf_t *e)
{
    posEkfFixSlot_t *f = &e->fq[e->fqHead];
    const posEkfParams_t *prm = &e->p;
    if (!fixCapture(e, f)) {
        return;
    }
    ekfWork_t *w = &e->w;
    const int32_t gapUs = (int32_t)(prm->fixTimeout * 1e6f);
    const float meas = wrapPi(f->yaw - capPsi(e, &w->c));
    if (!e->yawInit || (int32_t)(f->arrivalUs - e->lastYawFixUs) > 2 * gapUs || e->yawRejectRun >= YAW_REJECT_RESET) {
        w->y[0] = meas;
        w->pass = 1;                // (the heading is taken by the next slice)
        chainTo(e, POS_EKF_ITEM_YAW1, 1);
        return;
    }
    w->pass = 0;
    e->lastYawInnov = meas;
    if (fabsf(meas) <= prm->yawGate) {
        buildHyaw(e, w->c.D, &w->H[0]);
        w->y[0] = meas;
        w->Rd = sq(prm->yawSigma) + (prm->fixDelayNoise > 0.0f ? sq(prm->gyroNoise) * w->c.D : 0.0f);
        chainTo(e, POS_EKF_ITEM_YAW1, 1);
        return;
    }
    e->yawRejected++;
    if (e->yawRejectRun < UINT8_MAX) {
        e->yawRejectRun++;
    }
    fixStageDone(e);
}

static __attribute__((noinline)) EKF_FAST_CODE void yawSlice2(posEkf_t *e)
{
    posEkfFixSlot_t *f = &e->fq[e->fqHead];
    const posEkfParams_t *prm = &e->p;
    ekfWork_t *w = &e->w;
    if (w->pass) {
        setHeadingTurn(e, w->y[0]);
        chainTo(e, POS_EKF_ITEM_YAW1, 2);
        return;
    }
    pHt(e, &w->H[0], e->pu.h[0]);
    float dx[POS_EKF_N];
    zeroN(dx);
    if (scalarFuseH(e, &w->H[0], e->pu.h[0], w->y[0], w->Rd, sq(prm->fixGate), 0, dx, NULL)) {
        corrDefer(e, dx);
        e->yawRejectRun = 0;
        e->lastYawFixUs = f->arrivalUs;
        e->yawFused++;
        f->mask |= POS_EKF_FIX_YAW;
    } else {
        e->yawRejected++;
        if (e->yawRejectRun < UINT8_MAX) {
            e->yawRejectRun++;
        }
    }
    fixStageDone(e);
}

static __attribute__((noinline)) EKF_FAST_CODE void yawSlice3(posEkf_t *e)
{
    posEkfFixSlot_t *f = &e->fq[e->fqHead];
    setHeadingPast(e, e->w.y[0]);
    e->yawInit = true;
    e->yawRejectRun = 0;
    e->lastYawFixUs = f->arrivalUs;
    e->yawFused++;
    f->mask |= POS_EKF_FIX_YAW;
    fixStageDone(e);
}

// XYG: the xy channel's gate: the capture, the policy's first part and the rows | their P H' | the gate
static __attribute__((noinline)) EKF_FAST_CODE void xygSlice1(posEkf_t *e)
{
    posEkfFixSlot_t *f = &e->fq[e->fqHead];
    const posEkfParams_t *prm = &e->p;
    if (!fixCapture(e, f)) {
        return;
    }
    ekfWork_t *w = &e->w;
    posEkfChan_t *ch = &e->xy;
    const int32_t gapUs = (int32_t)(prm->fixTimeout * 1e6f);
    if (ch->initialised && (int32_t)(f->arrivalUs - ch->lastRxUs) > gapUs) {
        // back after a gap the controller flew blind: the dead-reckoned velocity is no better than none
        if (!e->strict) {
            ch->initialised = false;
        }
        restartVelXY(e);
    }
    capPos(e, &w->c, w->pc);
    w->pass = chanPre(e, ch, axXY, 2, e->strict, prm->gateVelXy, f->pos, f->captureUs, f->arrivalUs) == CH_RESET;
    chainTo(e, POS_EKF_ITEM_XYG1, 1);
}

static __attribute__((noinline)) EKF_FAST_CODE void xygSlice2(posEkf_t *e)
{
    ekfWork_t *w = &e->w;
    if (w->pass) {
        posEkfFixSlot_t *f = &e->fq[e->fqHead];
        chanApplyReset(e, &e->xy, axXY, 2, f->captureUs, f->arrivalUs);
        f->decXY = CH_RESET;
        f->mask |= POS_EKF_FIX_XY;
        fixStageDone(e);
        return;
    }
    pHt(e, &w->H[0], w->h[0]);
    pHt(e, &w->H[1], w->h[1]);
    chainTo(e, POS_EKF_ITEM_XYG1, 2);
}

static __attribute__((noinline)) EKF_FAST_CODE void xygSlice3(posEkf_t *e)
{
    posEkfFixSlot_t *f = &e->fq[e->fqHead];
    f->decXY = (uint8_t)chanGate(e, &e->xy, axXY, 2, e->p.fixGate, e->p.gateVelXy, f->captureUs,
                                    (const float (*)[POS_EKF_N])e->w.h);
    fixStageDone(e);
}

// XYF: the xy update: the capture and the rows (P has moved on since the gate) | their P H' | the 2x2 gain, the clamps and the
// counters; P and the correction follow as items
static __attribute__((noinline)) EKF_FAST_CODE void xyfSlice1(posEkf_t *e)
{
    posEkfFixSlot_t *f = &e->fq[e->fqHead];
    if (!fixCapture(e, f)) {
        return;
    }
    ekfWork_t *w = &e->w;
    capPos(e, &w->c, w->pc);
    for (int i = 0; i < 2; i++) {
        buildHpos(e, i, w->c.D, &w->H[i]);
        w->y[i] = f->pos[i] - w->pc[i];
    }
    chainTo(e, POS_EKF_ITEM_XYF1, 1);
}

static __attribute__((noinline)) EKF_FAST_CODE void xyfSlice2(posEkf_t *e)
{
    ekfWork_t *w = &e->w;
    pHt(e, &w->H[0], e->pu.h[0]);
    pHt(e, &w->H[1], e->pu.h[1]);
    chainTo(e, POS_EKF_ITEM_XYF1, 2);
}

static __attribute__((noinline)) EKF_FAST_CODE void xyfSlice3(posEkf_t *e)
{
    ekfWork_t *w = &e->w;
    zeroN(w->dx);
    e->evGen++;
    fuse2(e, &w->H[0], e->pu.h[0], &w->H[1], e->pu.h[1], w->y, w->Rd, 0, w->dx);
    chainTo(e, POS_EKF_ITEM_XYF1, 3);
}

static __attribute__((noinline)) EKF_FAST_CODE void xyfSlice4(posEkf_t *e)
{
    posEkfFixSlot_t *f = &e->fq[e->fqHead];
    posEkfChan_t *ch = &e->xy;
    ekfWork_t *w = &e->w;
    if (e->strict && e->p.gateVelXy > 0.0f) {
        clampFix(&e->p, f, w->dx, impactOpen(e));
    }
    corrDefer(e, w->dx);
    ch->rejectRun = 0;
    ch->lastFixUs = f->arrivalUs;
    ch->lastFixCapUs = f->captureUs;
    ch->fused++;
    f->mask |= POS_EKF_FIX_XY;
    fixStageDone(e);
}

// Z: the z channel: the capture, the policy's first part and the row | its P H' and the gate | the scalar update
static __attribute__((noinline)) EKF_FAST_CODE void zSlice1(posEkf_t *e)
{
    posEkfFixSlot_t *f = &e->fq[e->fqHead];
    const posEkfParams_t *prm = &e->p;
    if (!fixCapture(e, f)) {
        return;
    }
    ekfWork_t *w = &e->w;
    capPos(e, &w->c, w->pc);
    w->pass = chanPre(e, &e->z, axZ, 1, e->strictZ, prm->gateVelZ, f->pos, f->captureUs, f->arrivalUs) == CH_RESET;
    chainTo(e, POS_EKF_ITEM_Z1, 1);
}

static __attribute__((noinline)) EKF_FAST_CODE void zSlice2(posEkf_t *e)
{
    posEkfFixSlot_t *f = &e->fq[e->fqHead];
    const posEkfParams_t *prm = &e->p;
    ekfWork_t *w = &e->w;
    if (w->pass) {
        chanApplyReset(e, &e->z, axZ, 1, f->captureUs, f->arrivalUs);
        f->mask |= POS_EKF_FIX_Z;
        fixStageDone(e);
        return;
    }
    pHt(e, &w->H[0], e->pu.h[0]);
    if (chanGate(e, &e->z, axZ, 1, prm->fixGateZ, prm->gateVelZ, f->captureUs, (const float (*)[POS_EKF_N])e->pu.h) == CH_FUSE) {
        chainTo(e, POS_EKF_ITEM_Z1, 2);
        return;
    }
    fixStageDone(e);
}

static __attribute__((noinline)) EKF_FAST_CODE void zSlice3(posEkf_t *e)
{
    posEkfFixSlot_t *f = &e->fq[e->fqHead];
    const posEkfParams_t *prm = &e->p;
    posEkfChan_t *ch = &e->z;
    ekfWork_t *w = &e->w;
    const bool strict = e->strictZ && ch->initialised && prm->gateVelZ > 0.0f;
    float dx[POS_EKF_N];
    zeroN(dx);
    scalarFuseH(e, &w->H[0], e->pu.h[0], w->y[0], w->Rd, 0.0f, 0, dx, NULL);
    if (strict) {
        clampFix(&e->p, f, dx, impactOpen(e));
    }
    corrDefer(e, dx);
    ch->rejectRun = 0;
    ch->lastFixUs = f->arrivalUs;
    ch->lastFixCapUs = f->captureUs;
    ch->fused++;
    f->mask |= POS_EKF_FIX_Z;
    fixStageDone(e);
}

EKF_COLD bool posEkfFixMask(posEkf_t *e, const float pos[3], uint8_t chanMask, bool hasYaw, float yaw,
                   uint32_t captureUs, float sigma, uint32_t nowUs)
{
#ifdef USE_POS_EKF_PROF
    POS_EKF_PROF_SCOPE(POS_EKF_PROF_FIXQ);
#endif
    const uint8_t mask = (uint8_t)(chanMask & (POS_EKF_FIX_XY | POS_EKF_FIX_Z));
    if (!hasYaw && !mask) {
        e->lastFixFlags = 0;
        e->fixSeq++;
        return true;
    }
    if (e->fqCount >= POS_EKF_FIXQ) {
        // the queue is full: the oldest is in progress and completes, the waiting one is replaced by the newest (a stale fix is
        // worse than none; it counts as dropped, not refused)
        e->fixDropped++;
        e->fqCount--;
    }
    posEkfFixSlot_t *f = &e->fq[(e->fqHead + e->fqCount) % POS_EKF_FIXQ];
    e->fqCount++;
    *f = (posEkfFixSlot_t){ .used = true, .hasYaw = hasYaw, .chanMask = mask, .decXY = CH_REFUSED };
    memcpy(f->pos, pos, sizeof(f->pos));
    f->yaw = yaw;
    f->sigma = sigma;
    f->captureUs = captureUs;
    f->arrivalUs = nowUs;
    fixAdvance(f, -1);
    return true;
}

bool posEkfFix(posEkf_t *e, const float pos[3], bool hasYaw, float yaw, uint32_t captureUs, float sigma,
               uint32_t nowUs)
{
    return posEkfFixMask(e, pos, POS_EKF_FIX_XY | POS_EKF_FIX_Z, hasYaw, yaw, captureUs, sigma, nowUs);
}

uint8_t posEkfFixPending(const posEkf_t *e)
{
    return e->fqCount;
}

// ------------------------------------------------------------------------------------------------ predict

// the covariance step of the block of predicts since the last one, and the history entry, in slices (see covG, covRow): COV1A takes
// the block's sums (the next block starts) and pushes the history entry
static __attribute__((noinline)) EKF_FAST_CODE void covSlice1A(posEkf_t *e)
{
    ekfCovSnap_t *s = &e->cov;
    for (int i = 0; i < 3; i++) {
        s->rf[i] = e->blkRf[i];
        for (int j = 0; j < 3; j++) {
            s->Rdt[i][j] = e->blkDt * e->lastRa[i][j];
        }
    }
    s->D = e->blkDt;
    s->qbaz = e->blkQbaz;
    e->blkDt = 0.0f;
    e->blkQbaz = 0.0f;
    e->blkRf[0] = e->blkRf[1] = e->blkRf[2] = 0.0f;
    histPush(e);
    covG(e, 0, 4);
    e->covNext = POS_EKF_ITEM_COV1B + 1;
}

static __attribute__((noinline)) EKF_FAST_CODE void covSlice1B(posEkf_t *e)
{
    covG(e, 4, 10);
    e->covNext = POS_EKF_ITEM_COV1C + 1;
}

static __attribute__((noinline)) EKF_FAST_CODE void covSlice1C(posEkf_t *e)
{
    covG(e, 10, POS_EKF_N);
    e->covNext = POS_EKF_ITEM_COV2A + 1;
}

// P = G F' by rows: 0-2 (all of y), then 3-8 (y[3..8], then y[6..8]) and the process noise and the limits
static __attribute__((noinline)) EKF_FAST_CODE void covSlice2A(posEkf_t *e)
{
    ekfStep_t st;
    stepOf(&e->cov, &st);
#pragma GCC unroll 3
    for (int r = 0; r < 3; r++) {
        covRow(e, &st, r);
    }
    e->covNext = POS_EKF_ITEM_COV2B + 1;
}

static __attribute__((noinline)) EKF_FAST_CODE void covSlice2B(posEkf_t *e)
{
    const posEkfParams_t *prm = &e->p;
    const ekfCovSnap_t *s = &e->cov;
    ekfStep_t st;
    stepOf(s, &st);
#pragma GCC unroll 3
    for (int r = 3; r < 6; r++) {
        covRow(e, &st, r);
    }
#pragma GCC unroll 3
    for (int r = 6; r < 9; r++) {
        covRow(e, &st, r);
    }
    const float D = s->D;
    const float qa = sq(prm->accNoise);
    for (int i = 0; i < 3; i++) {
        const float cpv = qa * D * D * 0.5f;
        e->P[IP + i][IP + i] += qa * D * D * D * (1.0f / 3.0f);
        e->P[IP + i][IV + i] += cpv;
        e->P[IV + i][IP + i] += cpv;
        e->P[IV + i][IV + i] += qa * D;
        e->P[ITH + i][ITH + i] += sq(prm->gyroNoise) * D;
        e->P[IBA + i][IBA + i] += sq(prm->accBiasNoise) * D;
        e->P[IBG + i][IBG + i] += sq(prm->gyroBiasNoise) * D;
    }
    e->P[IBA + 2][IBA + 2] += s->qbaz;
    covClamp(e);
    e->covNext = 0;
    e->pGen++;
}

// the item that is next in the work already begun: a covariance step or history flush half done, the stage in progress, the
// state correction and the covariance update of a measurement that waits (nothing else may read or change P, the history or the
// state before them); POS_EKF_ITEM_NONE when there is none. A call that must see P whole runs them all (pFlush).
static EKF_FAST_CODE int pendingItem(posEkf_t *e)
{
    if (e->covNext) {
        return e->covNext - 1;
    }
    if (e->flushOn) {
        return POS_EKF_ITEM_FLUSH;
    }
    if (e->chain != CHAIN_NONE) {
        return e->chain + e->sph;
    }
    if (e->corrPend) {
        return POS_EKF_ITEM_CORR;
    }
    if (e->pu.n) {
        return e->pu.row == 0 ? POS_EKF_ITEM_PU1 : (e->pu.row == POS_EKF_PU_SPLIT1 ? POS_EKF_ITEM_PU2 : POS_EKF_ITEM_PU3);
    }
    return POS_EKF_ITEM_NONE;
}

static void runItem(posEkf_t *e, int item);

// P with the covariance step and the measurement update that are deferred applied (whatever reads or writes P calls it)
static __attribute__((noinline)) EKF_FAST_CODE void pFlush(posEkf_t *e)
{
#ifdef USE_POS_EKF_PROF
    POS_EKF_PROF_SCOPE(posEkfProfInItem ? POS_EKF_PROF_NONE : POS_EKF_PROF_PFLUSH_EXT);
#endif
    for (int guard = 0; guard < 64; guard++) {
        const int item = pendingItem(e);
        if (item == POS_EKF_ITEM_NONE) {
            break;
        }
        runItem(e, item);
    }
}

EKF_FAST_CODE void posEkfSyncCov(posEkf_t *e)
{
    pFlush(e);
}

EKF_FAST_CODE bool posEkfPSettled(const posEkf_t *e)
{
    return !e->covNext && !e->pu.n;
}

// the cost model: instructions of an item, measured on a Cortex-M4F at -Ofast (qemu/run_bench.sh BENCH=bench_items: the largest count
// of each slice in the call mixes of the bench, rounded up to 10); none exceeds POS_EKF_ITEM_MAX
static const uint16_t itemCost[POS_EKF_ITEM_N] = {
    [POS_EKF_ITEM_COV1A] = 400, [POS_EKF_ITEM_COV1B] = 430, [POS_EKF_ITEM_COV1C] = 370, [POS_EKF_ITEM_COV2A] = 330,
    [POS_EKF_ITEM_COV2B] = 570, [POS_EKF_ITEM_PU1] = 450, [POS_EKF_ITEM_PU2] = 470, [POS_EKF_ITEM_PU3] = 510,
    [POS_EKF_ITEM_CORR] = 790, [POS_EKF_ITEM_IMPACT] = 650, [POS_EKF_ITEM_FLUSH] = 640, [POS_EKF_ITEM_YAW1] = 760,
    [POS_EKF_ITEM_YAW2] = 710, [POS_EKF_ITEM_YAW3] = 580, [POS_EKF_ITEM_XYG1] = 740, [POS_EKF_ITEM_XYG2] = 670,
    [POS_EKF_ITEM_XYG3] = 400, [POS_EKF_ITEM_XYF1] = 540, [POS_EKF_ITEM_XYF2] = 560, [POS_EKF_ITEM_XYF3] = 590,
    [POS_EKF_ITEM_XYF4] = 350, [POS_EKF_ITEM_Z1] = 670, [POS_EKF_ITEM_Z2] = 610, [POS_EKF_ITEM_Z3] = 630,
    [POS_EKF_ITEM_TILT1] = 160, [POS_EKF_ITEM_TILT2] = 340, [POS_EKF_ITEM_TILT3] = 460, [POS_EKF_ITEM_DRAG1] = 170,
    [POS_EKF_ITEM_DRAG2] = 750, [POS_EKF_ITEM_DRAG3] = 790, [POS_EKF_ITEM_GROUND] = 490,
};

static EKF_FAST_CODE uint32_t costOf(const posEkf_t *e, int item)
{
    (void)e;
    return itemCost[item];
}

// a fix that has run its last stage waits until its covariance update has run
static EKF_FAST_CODE void fixSettle(posEkf_t *e)
{
    if (e->fixWait && !e->pu.n && !e->corrPend) {
        e->fixWait = false;
        fixFinish(e);
    }
}

static EKF_FAST_CODE int fixItem(const posEkf_t *e)
{
    switch (e->fq[e->fqHead].stage) {
    case FS_YAW: return POS_EKF_ITEM_YAW1;
    case FS_XYG: return POS_EKF_ITEM_XYG1;
    case FS_XYF: return POS_EKF_ITEM_XYF1;
    default: return POS_EKF_ITEM_Z1;
    }
}

// the item to run next: the work already begun (pendingItem), the next covariance step, an impact, the flush when it is overdue, the
// oldest fix's next stage (exempt from the deadline, see posEkfPredict; it follows the covariance step, which the delayed-state
// update needs first), the flush, the anchor, drag, ground
static EKF_FAST_CODE int nextItem(posEkf_t *e)
{
    fixSettle(e);
    const int begun = pendingItem(e);
    if (begun != POS_EKF_ITEM_NONE) {
        return begun;
    }
    const bool flushDue = e->histNew >= POS_EKF_HIST_FLUSH;
    const bool flushOverdue = e->histNew >= POS_EKF_HIST_FLUSH + 2;
    const int aux = e->tiltPend ? POS_EKF_ITEM_TILT1 : (e->dragPend ? POS_EKF_ITEM_DRAG1 : (e->gndPend ? POS_EKF_ITEM_GROUND : POS_EKF_ITEM_NONE));
    if (e->blkDt >= POS_EKF_COV_DT) {
        return POS_EKF_ITEM_COV1A;
    }
    if (e->impactPend) {
        return POS_EKF_ITEM_IMPACT;
    }
    if (flushDue && (!e->fqCount || flushOverdue)) {
        return POS_EKF_ITEM_FLUSH;
    }
    if (e->fqCount && !flushOverdue) {
        // the fix stages come first, but a stage that overtakes a waiting anchor / drag / ground update POS_EKF_AUX_SKIP
        // times lets it go first (a task that is slow for its fixes must still run the drag updates)
        if (aux == POS_EKF_ITEM_NONE || e->auxSkip < POS_EKF_AUX_SKIP) {
            e->auxSkip += aux != POS_EKF_ITEM_NONE;
            return fixItem(e);
        }
    }
    e->auxSkip = 0;
    if (flushDue) {
        return POS_EKF_ITEM_FLUSH;
    }
    return aux;
}

_Static_assert(POS_EKF_FIXQ >= 2, "the newest fix replaces the waiting one, the oldest is in progress");

#ifdef POS_EKF_CYCLES
// the items of a vision fix: its stages and the covariance update that follows them
static EKF_FAST_CODE bool isFixItem(int item)
{
    return (item >= POS_EKF_ITEM_PU1 && item <= POS_EKF_ITEM_CORR) || (item >= POS_EKF_ITEM_YAW1 && item <= POS_EKF_ITEM_Z3);
}
#endif

static EKF_FAST_CODE void runItem(posEkf_t *e, int item)
{
#ifdef USE_POS_EKF_PROF
    POS_EKF_PROF_SCOPE(POS_EKF_PROF_ITEM0 + item);
#endif
    switch (item) {
    case POS_EKF_ITEM_COV1A: covSlice1A(e); break;
    case POS_EKF_ITEM_COV1B: covSlice1B(e); break;
    case POS_EKF_ITEM_COV1C: covSlice1C(e); break;
    case POS_EKF_ITEM_COV2A: covSlice2A(e); break;
    case POS_EKF_ITEM_COV2B: covSlice2B(e); break;
    case POS_EKF_ITEM_PU1:
    case POS_EKF_ITEM_PU2:
    case POS_EKF_ITEM_PU3: pRun(e); break;
    case POS_EKF_ITEM_CORR:
        e->corrPend = false;
        applyCorrection(e, e->corrDx);
        break;
    case POS_EKF_ITEM_IMPACT: impactItem(e); break;
    case POS_EKF_ITEM_FLUSH: histFlush(e); break;
    case POS_EKF_ITEM_YAW1: yawSlice1(e); break;
    case POS_EKF_ITEM_YAW2: yawSlice2(e); break;
    case POS_EKF_ITEM_YAW3: yawSlice3(e); break;
    case POS_EKF_ITEM_XYG1: xygSlice1(e); break;
    case POS_EKF_ITEM_XYG2: xygSlice2(e); break;
    case POS_EKF_ITEM_XYG3: xygSlice3(e); break;
    case POS_EKF_ITEM_XYF1: xyfSlice1(e); break;
    case POS_EKF_ITEM_XYF2: xyfSlice2(e); break;
    case POS_EKF_ITEM_XYF3: xyfSlice3(e); break;
    case POS_EKF_ITEM_XYF4: xyfSlice4(e); break;
    case POS_EKF_ITEM_Z1: zSlice1(e); break;
    case POS_EKF_ITEM_Z2: zSlice2(e); break;
    case POS_EKF_ITEM_Z3: zSlice3(e); break;
    case POS_EKF_ITEM_TILT1: tiltSlice1(e); break;
    case POS_EKF_ITEM_TILT2: tiltSlice2(e); break;
    case POS_EKF_ITEM_TILT3: tiltSlice3(e); break;
    case POS_EKF_ITEM_DRAG1: dragSlice1(e); break;
    case POS_EKF_ITEM_DRAG2: dragSlice2(e); break;
    case POS_EKF_ITEM_DRAG3: dragSlice3(e); break;
    case POS_EKF_ITEM_GROUND: groundItem(e); break;
    default: break;
    }
}

EKF_FAST_CODE void posEkfPredict(posEkf_t *e, const posEkfInput_t *in)
{
#ifdef USE_POS_EKF_PROF
    const uint32_t profT0 = getCycleCounter();
#endif
    const posEkfParams_t *prm = &e->p;
    const float dt = in->dt;
    if (!(dt > 1e-6f) || !(dt < 1.0f)) {
        return;
    }
    e->strict = in->strict;
    e->strictZ = in->strictZ;
    e->t0Cycles = in->t0Cycles;
    e->deadlineCycles = in->deadlineCycles;

    // the accelerometer's offset with the throttle, and the uncertainty of that model as it moves
    const float off = prm->accThrK * maxf(0.0f, in->throttle - prm->accThrKnee);
    e->thrSlow += (in->throttle - e->thrSlow) * dt / (0.3f + dt);
    const float offSlow = prm->accThrK * maxf(0.0f, e->thrSlow - prm->accThrKnee);
    e->blkQbaz += sq(prm->accThrKSigma) * fabsf(offSlow - e->offPrev);
    e->offPrev = offSlow;

    float phi[3], f[3], dq[4], q1[4], R1[3][3];
    for (int i = 0; i < 3; i++) {
        phi[i] = in->dTheta[i] - e->bg[i] * dt;
        f[i] = in->dVel[i] / dt - e->ba[i];
    }
    f[2] += off;
    // the impact detector: |f| of this predict against its 50 ms low-pass, airborne or within 1 s of the ground flag
    if (in->onGround) {
        e->lastGroundUs = in->nowUs;
    }
    if (in->airborne || (int32_t)(in->nowUs - e->lastGroundUs) < 1000000) {
        const float idt = 1.0f / dt;
        const float fn = sqrtf(in->dVel[0] * in->dVel[0] + in->dVel[1] * in->dVel[1] + in->dVel[2] * in->dVel[2]) * idt;
        if (!e->fSlowValid) {
            e->fSlow = fn;
            e->fSlowValid = true;
        } else {
            // (two predicts in a row, or one beyond twice the limit: the per-predict noise alone must not open the filter)
            const float dev = fabsf(fn - e->fSlow);
            if (prm->impactAcc > 0.0f && dev > prm->impactAcc) {
                if ((e->impactArm || dev > 2.0f * prm->impactAcc) && (int32_t)(in->nowUs - e->impactUs) > 200000) {
                    e->impacts++;
                    e->impactUs = in->nowUs;
                    e->impactPend = true;
                }
                e->impactArm = true;
            } else {
                e->impactArm = false;
            }
            e->fSlow += (fn - e->fSlow) * minf(1.0f, dt * 20.0f);
        }
    } else {
        e->fSlowValid = false;
    }
    qExp(phi, dq);
    qMul(e->q, dq, q1);
    {
        // first-order renormalisation: q stays unit to ~1e-7, injections normalise exactly
        const float n2 = q1[0] * q1[0] + q1[1] * q1[1] + q1[2] * q1[2] + q1[3] * q1[3];
        const float k = 1.5f - 0.5f * n2;
        q1[0] *= k; q1[1] *= k; q1[2] *= k; q1[3] *= k;
    }
    qToR(q1, R1);
    float rf[3], a[3];
    for (int i = 0; i < 3; i++) {
        float ra[3];
        for (int j = 0; j < 3; j++) {
            ra[j] = 0.5f * (e->R[i][j] + R1[i][j]);
            e->lastRa[i][j] = ra[j];
        }
        rf[i] = ra[0] * f[0] + ra[1] * f[1] + ra[2] * f[2];
        a[i] = rf[i];
    }
    a[2] -= GRAV;
    for (int i = 0; i < 3; i++) {
        e->pos[i] += (e->vel[i] + 0.5f * a[i] * dt) * dt;
        e->vel[i] += a[i] * dt;
        e->blkRf[i] += rf[i] * dt;
    }
    e->blkDt += dt;

    memcpy(e->q, q1, sizeof(q1));
    memcpy(e->R, R1, sizeof(R1));
    if (e->steps == 0) {
        memcpy(e->rfMean, rf, sizeof(rf));
    } else {
        const float al = minf(1.0f, dt * 20.0f);        // ~50 ms mean of R f for the delayed-state rows
        for (int i = 0; i < 3; i++) {
            e->rfMean[i] += (rf[i] - e->rfMean[i]) * al;
        }
    }
    e->steps++;
    e->lastUs = in->nowUs;

    windowAccum(e, in);
    if (in->upValid && prm->tiltRefEvery) {
        e->tiltAccDt += dt;
        if (e->tiltAccDt >= prm->tiltRefEvery * POS_EKF_STEP_DT - 1e-4f) {
            e->tiltAccDt = 0.0f;
            memcpy(e->tiltUp, in->upBody, sizeof(e->tiltUp));
            e->tiltPend = true;
        }
    }
    // the work items, paid from a token bucket: POS_EKF_CALL_RATE per call, at most POS_EKF_CALL_BANK in it, and a call
    // spends at most POS_EKF_CALL_BUDGET (an item waits until it fits; none costs more). All three are for a task of period
    // POS_EKF_REF_DT and grow in proportion to the period of a slower one (the work is by time, up to 16 times): a faster
    // task keeps them (the largest item fits the budget), so its calls are no cheaper but it makes more of them
    e->dtAvg = e->steps == 1 ? dt : e->dtAvg + (dt - e->dtAvg) * 0.1f;
    const float scale = clampf(e->dtAvg * (1.0f / POS_EKF_REF_DT), 1.0f, 16.0f);
    const uint32_t cap = (uint32_t)(POS_EKF_CALL_BUDGET * scale);
    e->credit = minu(e->credit + (uint32_t)(POS_EKF_CALL_RATE * scale), (uint32_t)(POS_EKF_CALL_BANK * scale));
    uint32_t spent = 0;
    e->lastItems = 0;
#ifdef USE_POS_EKF_PROF
    posEkfProfAdd(POS_EKF_PROF_PRED, getCycleCounter() - profT0);
    posEkfProfInItem = true;
#endif
    for (;;) {
        const int item = nextItem(e);
        if (item == POS_EKF_ITEM_NONE) {
            break;
        }
        const uint32_t cost = costOf(e, item);
        if (cost > e->credit || spent + cost > cap) {
            break;
        }
#ifdef POS_EKF_CYCLES
        // the deadline (the firmware): the item must end before it, by the model's cost at the calibrated cycles per instruction.
        // The work waits for the next call. Not the vision fix's: while one is pending its stages and the covariance update run at
        // once (a slice is at most POS_EKF_ITEM_MAX, the call's budget bounds the call): a fix that waits is a stale fix. Any other
        // item the deadline held back POS_EKF_DEADLINE_DEFER times runs anyway: the count is the item's own and only its own run
        // resets it (cheap items running in between must not keep a big one waiting for good)
        if (e->deadlineCycles && !(e->fqCount && isFixItem(item)) && e->deadlineDefer[item] < POS_EKF_DEADLINE_DEFER &&
            (uint32_t)(POS_EKF_CYCLES() - e->t0Cycles) + ((cost * POS_EKF_CYCLES_PER_INSTR_X4) >> 2) > e->deadlineCycles) {
            e->deadlineCuts++;
            e->deadlineDefer[item]++;
            break;
        }
#endif
        POS_EKF_ITEM_BEGIN(item);
        runItem(e, item);
        POS_EKF_ITEM_END(item);
        e->deadlineDefer[item] = 0;
        e->credit -= cost;
        spent += cost;
        e->lastItems |= 1u << item;
    }
#ifdef USE_POS_EKF_PROF
    posEkfProfInItem = false;
#endif
    e->lastCost = POS_EKF_PRED_COST + spent;
}

// ------------------------------------------------------------------------------------------------ owner write-backs
// What the loops write into their estimator mirror (the guard trip's climb rate and bias, the lift-off's height and
// climb-rate correction and variance inflation) reaches the EKF through these (flight/pos_ekf_link.c finds the writes).

// the present state moves by dz, dvz and the up-bias (R ba)_z by dbUp, as the vertical filter's estCorrect at the newest
// entry: the stored past stays except that entry
EKF_COLD void posEkfSetVertical(posEkf_t *e, float dz, float dvz, float dbUp)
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
// semi-definite. delay > 0: a velocity that is unknown now was unknown for the last `delay` seconds too (the age of the
// fixes that are about to arrive): the raise d of a velocity variance comes with the position error that velocity error
// has built over the delay, d delay^2 in the position variance and d delay between the two, the rank one d [delay 1]'
// [delay 1]. Without it a delayed fix of a position that the climb has moved is taken for a slower climb (its Jacobian
// h = [1, -delay] on (dp, dv) sees a large dv variance beside a position that is "certain" and reads the innovation
// as dv = -delay P_vv / S innovation), the opposite of what happened.
EKF_COLD void posEkfInflate(posEkf_t *e, const float varV[3], const float varBaWorld[3], float delay)
{
    pFlush(e);
    e->pGen++;
    for (int i = 0; i < 3; i++) {
        if (varV[i] > e->P[3 + i][3 + i]) {
            const float d = varV[i] - e->P[3 + i][3 + i];
            e->P[3 + i][3 + i] = varV[i];
            if (delay > 0.0f) {
                e->P[i][i] += d * delay * delay;
                e->P[i][3 + i] += d * delay;
                e->P[3 + i][i] += d * delay;
            }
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
