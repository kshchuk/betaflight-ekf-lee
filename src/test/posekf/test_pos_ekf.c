/*
 * Host tests of the on-board position EKF (pos_ekf_core): make -C src/test/posekf
 *
 *  1 static level at rest: the state stays, P grows as the integrated Q
 *  2 strapdown over a 10 s circle with yaw and tilts: p, v, psi, tilt follow the truth
 *  3 error-model Jacobian: the F inside the covariance step against finite differences of the nominal step
 *  4 delayed fusion (60/150/250 ms) equals fusing at the capture time and predicting forward; the corrected past
 *  5 gating and fix policy
 *  6 drag observability (simulated quad with the rotor drag law)
 *  7 NEES over 30 Monte-Carlo runs of that scenario
 *  8 heading fixes
 *  9 ground alignment (tilt and gyro bias)
 * 10 hygiene over 10 minutes with dt jitter and random fixes
 * 11 cost
 * The truth is generated in double, the filter is the float core.
 */

#define _POSIX_C_SOURCE 200809L

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "flight/pos_ekf_core.h"

static int checks, failures;

#define CHECK(cond, ...) do { checks++; if (!(cond)) { failures++; printf("FAIL %s:%d: ", __FILE__, __LINE__); \
    printf(__VA_ARGS__); printf("\n"); } } while (0)

#define G0 9.80665
#define DEG (M_PI / 180.0)

/* ---------------------------------------------------------------- random numbers */

typedef struct { uint64_t s; } rng_t;

static double urand(rng_t *r)
{
    r->s ^= r->s << 13; r->s ^= r->s >> 7; r->s ^= r->s << 17;
    return ((r->s >> 11) & ((1ULL << 53) - 1)) / 9007199254740992.0;
}

static double nrand(rng_t *r)
{
    const double u = urand(r) + 1e-300, v = urand(r);
    return sqrt(-2.0 * log(u)) * cos(2.0 * M_PI * v);
}

static rng_t rngSeed(uint64_t seed)
{
    rng_t r = { seed * 0x9E3779B97F4A7C15ULL + 0x1234567ULL };
    for (int i = 0; i < 8; i++) {
        urand(&r);
    }
    return r;
}

/* ---------------------------------------------------------------- double 3x3 helpers */

typedef double mat3[3][3];

static void mmul(const mat3 a, const mat3 b, mat3 o)
{
    mat3 t;
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            t[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    memcpy(o, t, sizeof(t));
}

static void mtr(const mat3 a, mat3 o)
{
    mat3 t;
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            t[i][j] = a[j][i];
        }
    }
    memcpy(o, t, sizeof(t));
}

static void mvec(const mat3 a, const double *x, double *o)
{
    double t[3];
    for (int i = 0; i < 3; i++) {
        t[i] = a[i][0] * x[0] + a[i][1] * x[1] + a[i][2] * x[2];
    }
    memcpy(o, t, sizeof(t));
}

static void expm(const double v[3], mat3 R)
{
    const double th = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    double a, b;
    if (th < 1e-6) {
        a = 1.0 - th * th / 6.0;
        b = 0.5 - th * th / 24.0;
    } else {
        a = sin(th) / th;
        b = (1.0 - cos(th)) / (th * th);
    }
    const double K[3][3] = { { 0, -v[2], v[1] }, { v[2], 0, -v[0] }, { -v[1], v[0], 0 } };
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            double kk = 0;
            for (int k = 0; k < 3; k++) {
                kk += K[i][k] * K[k][j];
            }
            R[i][j] = (i == j) + a * K[i][j] + b * kk;
        }
    }
}

static void logm(const mat3 R, double v[3])
{
    const double c = fmax(-1.0, fmin(1.0, (R[0][0] + R[1][1] + R[2][2] - 1.0) * 0.5));
    const double th = acos(c);
    const double w[3] = { R[2][1] - R[1][2], R[0][2] - R[2][0], R[1][0] - R[0][1] };
    const double s = th < 1e-7 ? 0.5 : th / (2.0 * sin(th));
    for (int i = 0; i < 3; i++) {
        v[i] = s * w[i];
    }
}

static void rotZ(double a, mat3 R) { const double c = cos(a), s = sin(a); const mat3 t = { { c, -s, 0 }, { s, c, 0 }, { 0, 0, 1 } }; memcpy(R, t, sizeof(t)); }
static void rotY(double a, mat3 R) { const double c = cos(a), s = sin(a); const mat3 t = { { c, 0, s }, { 0, 1, 0 }, { -s, 0, c } }; memcpy(R, t, sizeof(t)); }
static void rotX(double a, mat3 R) { const double c = cos(a), s = sin(a); const mat3 t = { { 1, 0, 0 }, { 0, c, -s }, { 0, s, c } }; memcpy(R, t, sizeof(t)); }

static void eulerR(double yaw, double pitch, double roll, mat3 R)
{
    mat3 a, b, c;
    rotZ(yaw, a);
    rotY(pitch, b);
    rotX(roll, c);
    mmul(a, b, R);
    mmul(R, c, R);
}

static void matToQuat(const mat3 R, float q[4])
{
    double w, x, y, z;
    const double tr = R[0][0] + R[1][1] + R[2][2];
    if (tr > 0) {
        const double s = sqrt(tr + 1.0) * 2;
        w = 0.25 * s; x = (R[2][1] - R[1][2]) / s; y = (R[0][2] - R[2][0]) / s; z = (R[1][0] - R[0][1]) / s;
    } else if (R[0][0] > R[1][1] && R[0][0] > R[2][2]) {
        const double s = sqrt(1.0 + R[0][0] - R[1][1] - R[2][2]) * 2;
        w = (R[2][1] - R[1][2]) / s; x = 0.25 * s; y = (R[0][1] + R[1][0]) / s; z = (R[0][2] + R[2][0]) / s;
    } else if (R[1][1] > R[2][2]) {
        const double s = sqrt(1.0 + R[1][1] - R[0][0] - R[2][2]) * 2;
        w = (R[0][2] - R[2][0]) / s; x = (R[0][1] + R[1][0]) / s; y = 0.25 * s; z = (R[1][2] + R[2][1]) / s;
    } else {
        const double s = sqrt(1.0 + R[2][2] - R[0][0] - R[1][1]) * 2;
        w = (R[1][0] - R[0][1]) / s; x = (R[0][2] + R[2][0]) / s; y = (R[1][2] + R[2][1]) / s; z = 0.25 * s;
    }
    q[0] = (float)w; q[1] = (float)x; q[2] = (float)y; q[3] = (float)z;
}

static void quatToMat(const float q[4], mat3 R)
{
    const double w = q[0], x = q[1], y = q[2], z = q[3];
    const double n = 1.0 / sqrt(w * w + x * x + y * y + z * z);
    const double a = w * n, b = x * n, c = y * n, d = z * n;
    const mat3 t = { { 1 - 2 * (c * c + d * d), 2 * (b * c - a * d), 2 * (b * d + a * c) },
                     { 2 * (b * c + a * d), 1 - 2 * (b * b + d * d), 2 * (c * d - a * b) },
                     { 2 * (b * d - a * c), 2 * (c * d + a * b), 1 - 2 * (b * b + c * c) } };
    memcpy(R, t, sizeof(t));
}

// -ffast-math builds may not assume finite numbers, so test the exponent bits
__attribute__((unused)) static bool finiteF(float x)
{
    uint32_t u;
    memcpy(&u, &x, sizeof(u));
    return ((u >> 23) & 0xffu) != 0xffu;
}

static double wrap(double a) { while (a > M_PI) a -= 2 * M_PI; while (a < -M_PI) a += 2 * M_PI; return a; }
static double yawOf(const mat3 R) { return atan2(R[1][0], R[0][0]); }
static double norm3(const double *v) { return sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); }

// world-frame left rotation error: R_true = Exp(dth) R_est
static void attErr(const mat3 Rt, const float qe[4], double dth[3])
{
    mat3 Re, ReT, D;
    quatToMat(qe, Re);
    mtr(Re, ReT);
    mmul(Rt, ReT, D);
    logm(D, dth);
}

static double tiltErrDeg(const mat3 Rt, const float qe[4])
{
    mat3 Re;
    quatToMat(qe, Re);
    const double d = Rt[0][2] * Re[0][2] + Rt[1][2] * Re[1][2] + Rt[2][2] * Re[2][2];
    return acos(fmax(-1.0, fmin(1.0, d))) / DEG;
}

/* ---------------------------------------------------------------- test helpers */

static void quiet(posEkfParams_t *p)
{
    p->accNoise = p->gyroNoise = p->accBiasNoise = p->gyroBiasNoise = 0.0f;
    p->accThrKSigma = 0.0f;
    p->fixDelayNoise = 0.0f;
}

static posEkfInput_t makeIn(double dt, uint32_t nowUs)
{
    posEkfInput_t in;
    memset(&in, 0, sizeof(in));
    in.dt = (float)dt;
    in.nowUs = nowUs;
    return in;
}

__attribute__((unused)) static void setP(posEkf_t *e, double sp, double sv, double sth, double sba, double sbg)
{
    memset(e->P, 0, sizeof(e->P));
    for (int i = 0; i < 3; i++) {
        e->P[i][i] = (float)(sp * sp);
        e->P[3 + i][3 + i] = (float)(sv * sv);
        e->P[6 + i][6 + i] = (float)(sth * sth);
        e->P[9 + i][9 + i] = (float)(sba * sba);
        e->P[12 + i][12 + i] = (float)(sbg * sbg);
    }
}

/* ---------------------------------------------------------------- 1: static level at rest */

static void testStatic(void)
{
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    posEkf_t e;
    posEkfInit(&e, &prm);
    memset(e.P, 0, sizeof(e.P));        // the diagonal limits lift it to the minimum variances
    const double dt = 0.004;
    posEkfInput_t in = makeIn(dt, 0);
    in.dVel[2] = (float)(G0 * dt);
    const int n = 2500;
    for (int k = 0; k < n; k++) {
        in.nowUs = (uint32_t)((k + 1) * 4000);
        posEkfPredict(&e, &in);
    }
    const double t = n * dt;
    CHECK(fabsf(e.pos[0]) < 1e-4f && fabsf(e.pos[1]) < 1e-4f && fabsf(e.pos[2]) < 1e-4f, "static drift p %g %g %g", e.pos[0], e.pos[1], e.pos[2]);
    CHECK(fabsf(e.vel[0]) < 1e-4f && fabsf(e.vel[1]) < 1e-4f && fabsf(e.vel[2]) < 1e-4f, "static drift v %g %g %g", e.vel[0], e.vel[1], e.vel[2]);
    CHECK(fabsf(e.q[0] - 1.0f) < 1e-6f, "q drifted %g", e.q[0]);
    const double qa = (double)prm.accNoise * prm.accNoise, gn = (double)prm.gyroNoise * prm.gyroNoise;
    const double abn = (double)prm.accBiasNoise * prm.accBiasNoise, gbn = (double)prm.gyroBiasNoise * prm.gyroBiasNoise;
    const double g2 = G0 * G0;
    // continuous-time solutions of the same linear system (zero start)
    const double pvvz = qa * t + abn * t * t * t / 3;
    const double pvvx = qa * t + (g2 * gn + abn) * t * t * t / 3 + g2 * gbn * pow(t, 5) / 20;
    const double pppz = qa * t * t * t / 3 + abn * pow(t, 5) / 20;
    const double pppx = qa * t * t * t / 3 + (g2 * gn + abn) * pow(t, 5) / 20 + g2 * gbn * pow(t, 7) / 252;
    const double pthx = gn * t + gbn * t * t * t / 3;
    const double pbg = gbn * t;
    const double pba = abn * t;
    CHECK(fabs(e.P[5][5] / pvvz - 1) < 0.03, "P_vv,z %g expected %g", e.P[5][5], pvvz);
    CHECK(fabs(e.P[3][3] / pvvx - 1) < 0.03, "P_vv,x %g expected %g", e.P[3][3], pvvx);
    CHECK(fabs(e.P[4][4] / pvvx - 1) < 0.03, "P_vv,y %g expected %g", e.P[4][4], pvvx);
    CHECK(fabs(e.P[2][2] / pppz - 1) < 0.03, "P_pp,z %g expected %g", e.P[2][2], pppz);
    CHECK(fabs(e.P[0][0] / pppx - 1) < 0.03, "P_pp,x %g expected %g", e.P[0][0], pppx);
    CHECK(fabs(e.P[6][6] / pthx - 1) < 0.03, "P_th,x %g expected %g", e.P[6][6], pthx);
    CHECK(fabs(e.P[8][8] / pthx - 1) < 0.03, "P_th,z %g expected %g", e.P[8][8], pthx);
    CHECK(fabs(e.P[12][12] / pbg - 1) < 0.03, "P_bg %g expected %g", e.P[12][12], pbg);
    CHECK(fabs(e.P[11][11] / pba - 1) < 0.03, "P_ba %g expected %g", e.P[11][11], pba);
    printf("1 static: P_vv,z %.4g (%.4g) P_pp,x %.4g (%.4g) P_th %.4g (%.4g)\n", e.P[5][5], pvvz, e.P[0][0], pppx, e.P[6][6], pthx);
}

/* ---------------------------------------------------------------- 2: strapdown on a circle */

typedef struct { double p[3], v[3], a[3]; mat3 R; } tpose_t;

static void circleAt(double t, tpose_t *o)
{
    const double r = 1.0, om = 0.8;
    o->p[0] = r * cos(om * t); o->p[1] = r * sin(om * t); o->p[2] = 1.0 + 0.2 * sin(0.7 * t);
    o->v[0] = -r * om * sin(om * t); o->v[1] = r * om * cos(om * t); o->v[2] = 0.14 * cos(0.7 * t);
    o->a[0] = -r * om * om * cos(om * t); o->a[1] = -r * om * om * sin(om * t); o->a[2] = -0.098 * sin(0.7 * t);
    eulerR(0.5 * t, 0.12 * sin(0.9 * t + 0.5), 0.15 * sin(1.3 * t), o->R);
}

static void testStrapdown(void)
{
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    quiet(&prm);
    posEkf_t e;
    posEkfInit(&e, &prm);
    const double dt = 0.004;
    tpose_t t0;
    circleAt(0, &t0);
    for (int i = 0; i < 3; i++) {
        e.pos[i] = (float)t0.p[i];
        e.vel[i] = (float)t0.v[i];
    }
    float q0[4];
    matToQuat(t0.R, q0);
    posEkfSetQuat(&e, q0);
    posEkfInput_t in = makeIn(dt, 0);
    double maxP = 0, maxV = 0, maxPsi = 0, maxTilt = 0;
    tpose_t a = t0;
    const int n = 2500;
    for (int k = 0; k < n; k++) {
        tpose_t b, m;
        circleAt((k + 1) * dt, &b);
        circleAt((k + 0.5) * dt, &m);
        // body rotation increment and the specific force integrated with a 3-point Gauss rule
        mat3 aT, D;
        mtr(a.R, aT);
        mmul(aT, b.R, D);
        double dth[3], dv[3] = { 0, 0, 0 };
        logm(D, dth);
        static const double gx[3] = { -0.7745966692414834, 0, 0.7745966692414834 }, gw[3] = { 5.0 / 18, 8.0 / 18, 5.0 / 18 };
        for (int j = 0; j < 3; j++) {
            tpose_t s;
            circleAt((k + 0.5 + 0.5 * gx[j]) * dt, &s);
            mat3 sT;
            mtr(s.R, sT);
            const double w[3] = { s.a[0], s.a[1], s.a[2] + G0 };
            double f[3];
            mvec(sT, w, f);
            for (int i = 0; i < 3; i++) {
                dv[i] += gw[j] * dt * f[i];
            }
        }
        (void)m;
        for (int i = 0; i < 3; i++) {
            in.dTheta[i] = (float)dth[i];
            in.dVel[i] = (float)dv[i];
        }
        in.nowUs = (uint32_t)((k + 1) * 4000);
        posEkfPredict(&e, &in);
        double ep[3], ev[3], dq[3];
        for (int i = 0; i < 3; i++) {
            ep[i] = e.pos[i] - b.p[i];
            ev[i] = e.vel[i] - b.v[i];
        }
        attErr(b.R, e.q, dq);
        double dp = norm3(ep), dvn = norm3(ev);
        const double dpsi = fabs(wrap(posEkfYaw(&e) - yawOf(b.R)));
        const double tilt = tiltErrDeg(b.R, e.q);
        if (dp > maxP) maxP = dp;
        if (dvn > maxV) maxV = dvn;
        if (dpsi > maxPsi) maxPsi = dpsi;
        if (tilt > maxTilt) maxTilt = tilt;
        a = b;
    }
    printf("2 strapdown 10 s: max |p| err %.2g m, |v| err %.2g m/s, psi err %.2g deg, tilt err %.2g deg\n",
           maxP, maxV, maxPsi / DEG, maxTilt);
    CHECK(maxP < 3e-3, "strapdown position error %g", maxP);
    CHECK(maxV < 3e-3, "strapdown velocity error %g", maxV);
    CHECK(maxPsi < 0.05 * DEG, "strapdown heading error %g deg", maxPsi / DEG);
    CHECK(maxTilt < 0.05, "strapdown tilt error %g deg", maxTilt);
}

/* ---------------------------------------------------------------- 3: Jacobian against finite differences */

typedef struct { double p[3], v[3]; mat3 R; double ba[3], bg[3]; } dstate_t;

// the nominal step in double, an independent statement of the model in the header
static void refStep(dstate_t *s, const double dth[3], const double dvel[3], double dt, double thr, const posEkfParams_t *prm)
{
    double phi[3], f[3];
    for (int i = 0; i < 3; i++) {
        phi[i] = dth[i] - s->bg[i] * dt;
        f[i] = dvel[i] / dt - s->ba[i];
    }
    f[2] += prm->accThrK * fmax(0.0, thr - prm->accThrKnee);
    mat3 E, R1, Ra;
    expm(phi, E);
    mmul(s->R, E, R1);
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            Ra[i][j] = 0.5 * (s->R[i][j] + R1[i][j]);
        }
    }
    double a[3];
    mvec(Ra, f, a);
    a[2] -= G0;
    for (int i = 0; i < 3; i++) {
        s->p[i] += s->v[i] * dt + 0.5 * a[i] * dt * dt;
        s->v[i] += a[i] * dt;
    }
    memcpy(s->R, R1, sizeof(R1));
}

static void injectD(dstate_t *s, const double dx[15])
{
    mat3 E;
    expm(dx + 6, E);
    mmul(E, s->R, s->R);
    for (int i = 0; i < 3; i++) {
        s->p[i] += dx[i]; s->v[i] += dx[3 + i]; s->ba[i] += dx[9 + i]; s->bg[i] += dx[12 + i];
    }
}

static void errD(const dstate_t *t, const dstate_t *n, double dx[15])
{
    mat3 nT, D;
    mtr(n->R, nT);
    mmul(t->R, nT, D);
    logm(D, dx + 6);
    for (int i = 0; i < 3; i++) {
        dx[i] = t->p[i] - n->p[i]; dx[3 + i] = t->v[i] - n->v[i];
        dx[9 + i] = t->ba[i] - n->ba[i]; dx[12 + i] = t->bg[i] - n->bg[i];
    }
}

static void testJacobian(void)
{
    // the covariance step is taken over a block of POS_EKF_COV_DT of predicts: its F against the finite differences of
    // the nominal propagation over the same predicts (the reference is the exact product of the steps; the block F is
    // built from the block's mean R f and the last rotation)
    rng_t rg = rngSeed(3);
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    quiet(&prm);
    double worst = 0, worstSkew = 0;
    for (int trial = 0; trial < 12; trial++) {
        const double dt = 0.002 + 0.004 * urand(&rg);
        int nb = 0;
        for (float acc = 0.0f; acc < POS_EKF_COV_DT; acc += (float)dt) {
            nb++;               // predicts in a block of this dt
        }
        dstate_t s;
        memset(&s, 0, sizeof(s));
        eulerR((urand(&rg) - 0.5) * 6.0, (urand(&rg) - 0.5) * 1.0, (urand(&rg) - 0.5) * 1.0, s.R);
        for (int i = 0; i < 3; i++) {
            s.p[i] = 0.0; s.v[i] = nrand(&rg) * 0.5; s.ba[i] = nrand(&rg) * 0.1; s.bg[i] = nrand(&rg) * 0.01;
        }
        double dth[3], dvel[3];
        for (int i = 0; i < 3; i++) {
            dth[i] = nrand(&rg) * 2.0 * dt;
            dvel[i] = (nrand(&rg) * 1.5 + (i == 2 ? 9.8 : 0.0)) * dt;
        }
        const double thr = 0.2 + 0.6 * urand(&rg);

        double Ffd[15][15];
        const double h = 1e-5;
        for (int i = 0; i < 15; i++) {
            dstate_t sp = s, sm = s, nom = s;
            double d[15] = { 0 };
            d[i] = h;
            injectD(&sp, d);
            d[i] = -h;
            injectD(&sm, d);
            for (int k = 0; k < nb; k++) {
                refStep(&sp, dth, dvel, dt, thr, &prm);
                refStep(&sm, dth, dvel, dt, thr, &prm);
                refStep(&nom, dth, dvel, dt, thr, &prm);
            }
            double ep[15], em[15];
            errD(&sp, &nom, ep);
            errD(&sm, &nom, em);
            for (int j = 0; j < 15; j++) {
                Ffd[j][i] = (ep[j] - em[j]) / (2 * h);
            }
        }

        // the core's F: P = s e_i e_i' gives s F_ji in P'[i][j]; also the nominal propagation against the reference
        for (int i = 0; i < 15; i++) {
            posEkf_t e;
            posEkfInit(&e, &prm);
            for (int k = 0; k < 3; k++) {
                e.pos[k] = (float)s.p[k]; e.vel[k] = (float)s.v[k]; e.ba[k] = (float)s.ba[k]; e.bg[k] = (float)s.bg[k];
            }
            float q[4];
            matToQuat(s.R, q);
            posEkfSetQuat(&e, q);
            memset(e.P, 0, sizeof(e.P));
            const float sc = 1e-3f;
            e.P[i][i] = sc;
            posEkfInput_t in = makeIn(dt, 0);
            for (int k = 0; k < 3; k++) {
                in.dTheta[k] = (float)dth[k];
                in.dVel[k] = (float)dvel[k];
            }
            in.throttle = (float)thr;
            for (int k = 0; k < nb; k++) {
                in.nowUs = (uint32_t)lround((k + 1) * dt * 1e6);
                posEkfPredict(&e, &in);
            }
            posEkfSyncCov(&e);          // (the covariance step is items of its own)
            for (int j = 0; j < 15; j++) {
                if (j == i) {
                    continue;
                }
                const double Fc = e.P[i][j] / sc;
                const double d = fabs(Fc - Ffd[j][i]);
                const int blkj = j / 3, blki = i / 3;
                if (blkj == 1 && blki == 4) {
                    if (d > worstSkew) worstSkew = d;      // dv <- dbg: the dt^2 R [f]x terms the model drops
                } else if (d > worst) {
                    worst = d;
                }
                // dv <- dbg: the (block)^2/2 [Rf]x R term the block model leaves out (it is built up across blocks)
                CHECK(d < (blkj == 1 && blki == 4 ? 6e-3 : 1e-3), "F[%d][%d] core %.6g fd %.6g (dt %g)", j, i, Fc, Ffd[j][i], dt);
            }
            if (i == 0) {
                dstate_t n = s;
                for (int k = 0; k < nb; k++) {
                    refStep(&n, dth, dvel, dt, thr, &prm);
                }
                double dp = 0, dv = 0;
                for (int k = 0; k < 3; k++) {
                    dp = fmax(dp, fabs(e.pos[k] - n.p[k]));
                    dv = fmax(dv, fabs(e.vel[k] - n.v[k]));
                }
                CHECK(dp < 1e-5 && dv < 1e-4, "nominal propagation differs from the reference: p %g v %g", dp, dv);
            }
        }
    }
    printf("3 Jacobian (blocks of %.0f ms): max |F_core - F_fd| %.2g (dv<-dbg %.2g, the dropped dt^2 R[f]x terms)\n", POS_EKF_COV_DT * 1000.0, worst, worstSkew);
}

/* ---------------------------------------------------------------- 4: delayed fusion */

// constant attitude, constant acceleration, accelerometer and gyro biases: the linear case
typedef struct {
    posEkfParams_t prm;
    double dt;
    mat3 R;
    double a[3], p0[3], v0[3], ba[3], bg[3];
} cv_t;

static void cvTruthP(const cv_t *c, double t, double p[3])
{
    for (int i = 0; i < 3; i++) {
        p[i] = c->p0[i] + c->v0[i] * t + 0.5 * c->a[i] * t * t;
    }
}

static void cvInit(const cv_t *c, posEkf_t *e)
{
    posEkfInit(e, &c->prm);
    const double dthE[3] = { 0.02, -0.015, 0.03 };
    mat3 E, Re;
    double neg[3] = { -dthE[0], -dthE[1], -dthE[2] };
    expm(neg, E);
    mmul(E, c->R, Re);
    float q[4];
    matToQuat(Re, q);
    posEkfSetQuat(e, q);
    e->pos[0] = (float)(c->p0[0] + 0.03); e->pos[1] = (float)(c->p0[1] - 0.02); e->pos[2] = (float)(c->p0[2] + 0.01);
    e->vel[0] = (float)(c->v0[0] + 0.05); e->vel[1] = (float)(c->v0[1] - 0.04); e->vel[2] = (float)(c->v0[2] + 0.03);
    setP(e, 0.05, 0.1, 0.03, 0.05, 0.01);
    e->xy.initialised = e->z.initialised = true;
}

static void cvInput(const cv_t *c, posEkfInput_t *in)
{
    mat3 RT;
    mtr(c->R, RT);
    const double w[3] = { c->a[0], c->a[1], c->a[2] + G0 };
    double f[3];
    mvec(RT, w, f);
    for (int i = 0; i < 3; i++) {
        in->dVel[i] = (float)((f[i] + c->ba[i]) * c->dt);
        in->dTheta[i] = (float)(c->bg[i] * c->dt);
    }
}

static void cvSteps(const cv_t *c, posEkf_t *e, int *k, int n)
{
    posEkfInput_t in = makeIn(c->dt, 0);
    cvInput(c, &in);
    for (int i = 0; i < n; i++) {
        (*k)++;
        in.nowUs = (uint32_t)lround(*k * c->dt * 1e6);
        posEkfPredict(e, &in);
    }
}

static void compareStates(const posEkf_t *A, const posEkf_t *B, double *dp, double *dv, double *dth, double *db, double *dP)
{
    double ep[3], ev[3], th[3], eb[6];
    for (int i = 0; i < 3; i++) {
        ep[i] = A->pos[i] - B->pos[i]; ev[i] = A->vel[i] - B->vel[i];
        eb[i] = A->ba[i] - B->ba[i]; eb[3 + i] = A->bg[i] - B->bg[i];
    }
    mat3 Rb;
    quatToMat(B->q, Rb);
    attErr(Rb, A->q, th);
    *dp = norm3(ep); *dv = norm3(ev); *dth = norm3(th);
    *db = fmax(norm3(eb), norm3(eb + 3));
    double m = 0;
    for (int i = 0; i < 15; i++) {
        for (int j = 0; j < 15; j++) {
            const double sc = sqrt((double)A->P[i][i] * A->P[j][j]) + 1e-12;
            m = fmax(m, fabs((double)A->P[i][j] - B->P[i][j]) / sc);
        }
    }
    *dP = m;
}

// predicts with the constant-motion input until the fix queue is empty (the fixes are processed in stages, one per call)
static void cvDrain(const cv_t *c, posEkf_t *e, int *k, int maxSteps)
{
    for (int i = 0; i < maxSteps && posEkfFixPending(e); i++) {
        cvSteps(c, e, k, 1);
    }
}

static void delayedCase(int dSteps, double *worst)
{
    cv_t c;
    memset(&c, 0, sizeof(c));
    posEkfParamsDefaults(&c.prm);
    quiet(&c.prm);
    c.dt = 0.005;
    eulerR(0.5, 0.17, 0.09, c.R);
    const double a[3] = { 0.3, -0.2, 0.1 }, p0[3] = { 0, 0, 1 }, v0[3] = { 0.1, 0.05, 0 };
    const double ba[3] = { 0.05, -0.04, 0.03 }, bg[3] = { 0.004, -0.003, 0.002 };
    memcpy(c.a, a, sizeof(a)); memcpy(c.p0, p0, sizeof(p0)); memcpy(c.v0, v0, sizeof(v0));
    memcpy(c.ba, ba, sizeof(ba)); memcpy(c.bg, bg, sizeof(bg));
    posEkf_t A, B;
    cvInit(&c, &A);
    int k = 0;
    cvSteps(&c, &A, &k, 100);
    A.xy.lastRxUs = A.z.lastRxUs = A.xy.lastFixCapUs = A.z.lastFixCapUs = A.lastUs;    // fixes have been arriving
    B = A;
    const int kB0 = k;
    const uint32_t tc1 = A.lastUs;
    const int k2 = dSteps / 2;
    double pt[3];
    float z1[3], z2[3];
    cvTruthP(&c, kB0 * c.dt, pt);
    z1[0] = (float)(pt[0] + 0.04); z1[1] = (float)(pt[1] - 0.03); z1[2] = (float)(pt[2] + 0.02);
    cvTruthP(&c, (kB0 + k2) * c.dt, pt);
    z2[0] = (float)(pt[0] - 0.02); z2[1] = (float)(pt[1] + 0.025); z2[2] = (float)(pt[2] - 0.01);
    const uint32_t tc2 = (uint32_t)lround((kB0 + k2) * c.dt * 1e6);
    const int tail = 24;        // predicts after the last arrival: the stages and the covariance blocks in between
    // A: the fixes arrive dSteps late, both at once
    cvSteps(&c, &A, &k, dSteps);
    const bool q1 = posEkfFix(&A, z1, false, 0, tc1, 0.015f, A.lastUs);
    const bool q2 = posEkfFix(&A, z2, false, 0, tc2, 0.015f, A.lastUs);
    cvDrain(&c, &A, &k, 40);
    cvSteps(&c, &A, &k, tail - (k - (kB0 + dSteps)) > 0 ? tail - (k - (kB0 + dSteps)) : 0);
    const float innov1[3] = { A.xy.lastInnov[0], A.xy.lastInnov[1], A.z.lastInnov[2] };
    // B: each as it is captured (it is still processed a few predicts later), then forward
    int kb = kB0;
    const bool b1 = posEkfFix(&B, z1, false, 0, tc1, 0.015f, tc1);
    cvSteps(&c, &B, &kb, k2);
    const bool b2 = posEkfFix(&B, z2, false, 0, tc2, 0.015f, tc2);
    cvDrain(&c, &B, &kb, 40);
    const float binnov[3] = { B.xy.lastInnov[0], B.xy.lastInnov[1], B.z.lastInnov[2] };
    cvSteps(&c, &B, &kb, (kB0 + dSteps + tail) - kb);
    CHECK(q1 && q2 && b1 && b2 && A.fixSeq == 2 && B.fixSeq == 2 && A.lastFixFlags == 3 && B.lastFixFlags == 3,
          "delayed fixes queued %d %d %d %d done %d %d flags %d %d", q1, q2, b1, b2, A.fixSeq, B.fixSeq, A.lastFixFlags, B.lastFixFlags);
    CHECK(A.lastUs == B.lastUs, "time mismatch");
    double dp, dv, dth, db, dP, i2 = 0;
    compareStates(&A, &B, &dp, &dv, &dth, &db, &dP);
    for (int i = 0; i < 3; i++) {
        i2 = fmax(i2, fabs(innov1[i] - binnov[i]));
    }
    printf("4 delayed %3d ms: |dp| %.2g m |dv| %.2g m/s |dtilt| %.2g rad |dbias| %.2g dP/P %.2g, innov of the 2nd fix (corrected past) %.2g m\n",
           (int)(dSteps * c.dt * 1000 + 0.5), dp, dv, dth, db, dP, i2);
    // what is left: the D^3/6 [Rf]x R dbg term of the delayed Jacobian (sigma_bg 0.01: <= 0.3 mm at 250 ms), the
    // second-order terms of the injected rotation, and the covariance of the block (up to 3 predicts old) a fix is
    // fused with
    // (the budget of the work items is in proportion to the task's period, 3.6 times that of the default rate at these 4 ms
    // steps: a fix is fused sooner after its arrival, with a covariance a block older than the one it meets when it is processed
    // as captured, 30-60 % more difference than with one item per predict)
    CHECK(dp < 5e-3, "delayed p differs %g", dp);
    CHECK(dv < 2.5e-2, "delayed v differs %g", dv);
    CHECK(dth < 3e-3, "delayed attitude differs %g", dth);
    CHECK(db < 1.5e-3, "delayed bias differs %g", db);
    CHECK(dP < 0.12, "delayed P differs %g", dP);
    CHECK(i2 < 1e-3, "innovations differ %g", i2);
    *worst = fmax(*worst, dp);
}

static void yawDelayedCase(int dSteps, double *worst)
{
    // level hover turning at 0.8 rad/s about z with an unknown gyro bias z: the heading fix's delay moves bg
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    quiet(&prm);
    const double dt = 0.005, wz = 0.8, bgz = 0.01;
    posEkf_t A, B;
    posEkfInit(&A, &prm);
    mat3 Rt;
    double neg[3] = { 0, 0, -0.1 };
    mat3 E;
    rotZ(0.3, Rt);
    expm(neg, E);
    mmul(E, Rt, Rt);
    float q[4];
    matToQuat(Rt, q);
    posEkfSetQuat(&A, q);
    setP(&A, 0.05, 0.1, 0.03, 0.05, 0.01);
    A.P[8][8] = 0.1f * 0.1f;
    A.P[14][14] = 0.02f * 0.02f;
    A.yawInit = true;
    A.xy.initialised = A.z.initialised = true;
    posEkfInput_t in = makeIn(dt, 0);
    in.dVel[2] = (float)(G0 * dt);
    in.dTheta[2] = (float)((wz + bgz) * dt);
    int k = 0;
    for (int i = 0; i < 100; i++) {
        in.nowUs = (uint32_t)lround(++k * dt * 1e6);
        posEkfPredict(&A, &in);
    }
    B = A;
    const int kB0 = k, tail = 24;
    const double yawTrue = 0.3 + wz * k * dt;
    const uint32_t tc = A.lastUs;
    for (int i = 0; i < dSteps; i++) {
        in.nowUs = (uint32_t)lround(++k * dt * 1e6);
        posEkfPredict(&A, &in);
    }
    const float zz[3] = { 0, 0, 0 };
    // a yaw-only fix: no position channel to carry it
    const bool qa = posEkfFixMask(&A, zz, 0, true, (float)wrap(yawTrue), tc, 0.015f, A.lastUs);
    const bool qb = posEkfFixMask(&B, zz, 0, true, (float)wrap(yawTrue), tc, 0.015f, tc);
    while (k < kB0 + dSteps + tail) {
        in.nowUs = (uint32_t)lround(++k * dt * 1e6);
        posEkfPredict(&A, &in);
    }
    int kb = kB0;
    while (kb < kB0 + dSteps + tail) {
        in.nowUs = (uint32_t)lround(++kb * dt * 1e6);
        posEkfPredict(&B, &in);
    }
    CHECK(qa && qb && A.lastFixFlags == 4 && B.lastFixFlags == 4, "yaw fixes fused %d %d", A.lastFixFlags, B.lastFixFlags);
    const double dpsi = fabs(wrap(posEkfYaw(&A) - posEkfYaw(&B)));
    const double dbg = fabs(A.bg[2] - B.bg[2]);
    const double dP = fabs(A.P[8][8] - B.P[8][8]) / B.P[8][8];
    printf("4 delayed heading %3d ms: |dpsi| %.2g rad |dbg_z| %.2g, bg_z %.5f (truth %.5f), dP/P %.2g\n",
           (int)(dSteps * dt * 1000 + 0.5), dpsi, dbg, A.bg[2], bgz, dP);
    CHECK(dpsi < 3e-4, "delayed heading differs %g", dpsi);
    CHECK(dbg < 2e-4, "delayed gyro bias differs %g", dbg);
    CHECK(dP < 3e-2, "delayed heading variance differs %g", dP);
    *worst = fmax(*worst, dpsi);
}

static void testDelayed(void)
{
    double worst = 0, worstY = 0;
    const int steps[3] = { 12, 30, 50 };
    for (int i = 0; i < 3; i++) {
        delayedCase(steps[i], &worst);
        yawDelayedCase(steps[i], &worstY);
    }
}

/* ---------------------------------------------------------------- 5: gating and policy */

typedef struct {
    posEkf_t e;
    posEkfInput_t in;
    uint32_t us;
} hov_t;

static void hovInit(hov_t *h, const posEkfParams_t *prm)
{
    memset(h, 0, sizeof(*h));
    posEkfInit(&h->e, prm);
    h->e.pos[2] = 1.0f;
    h->in = makeIn(0.004, 0);
    h->in.dVel[2] = (float)(G0 * 0.004);
}

static void hovSteps(hov_t *h, int n)
{
    for (int i = 0; i < n; i++) {
        h->us += 4000;
        h->in.nowUs = h->us;
        posEkfPredict(&h->e, &h->in);
    }
    posEkfSyncCov(&h->e);       // (the covariance step and the last measurement's update are items of their own: the tests read and write P)
}

// queue a fix (captured delayUs ago) and step until it is complete; the flags of the fix
static uint8_t fixSync(posEkf_t *e, posEkfInput_t *in, uint32_t *us, const float p[3], uint8_t chanMask, bool hasYaw, double yaw,
                       uint32_t delayUs, float sigma)
{
    const uint16_t seq = e->fixSeq;
    posEkfFixMask(e, p, chanMask, hasYaw, (float)yaw, *us - delayUs, sigma, *us);
    for (int i = 0; i < 60 && e->fixSeq == seq; i++) {
        *us += 4000;
        in->nowUs = *us;
        posEkfPredict(e, in);
    }
    posEkfSyncCov(e);
    return e->fixSeq == seq ? 0xFF : e->lastFixFlags;
}

static uint8_t hovFix(hov_t *h, double x, double y, double z)
{
    const float p[3] = { (float)x, (float)y, (float)z };
    return fixSync(&h->e, &h->in, &h->us, p, 3, false, 0, 0, 0);
}

// a quad at (0, 0, 1) settled by n fixes at 25 Hz
static void hovSettle(hov_t *h, int n)
{
    for (int i = 0; i < n; i++) {
        hovSteps(h, 10);
        hovFix(h, 0, 0, 1);
    }
}

// a strict hover with the fixes of f(t) for n fixes (~60 ms apart): the time of the first fused / re-anchored fix, the
// largest position error against `hold` before it, the extremes of the position after it
typedef struct { double tFirst, devBefore, posMin, posMax; int fused; } runOut_t;

static runOut_t strictRun(hov_t *h, int axis, int n, double (*vis)(double t, int i), double hold)
{
    runOut_t o = { -1.0, 0.0, 1e9, -1e9, 0 };
    const uint32_t us0 = h->us;
    for (int i = 0; i < n; i++) {
        hovSteps(h, 10);
        const double t = (h->us - us0) * 1e-6;
        double p[3] = { 0.0, 0.0, 1.0 };
        p[axis] = vis(t, i);
        const uint8_t m = hovFix(h, p[0], p[1], p[2]);
        const bool fused = (m & (axis == 2 ? POS_EKF_FIX_Z : POS_EKF_FIX_XY)) != 0;
        const double pos = h->e.pos[axis] - (axis == 2 ? 1.0 : 0.0);
        if (o.tFirst < 0) {
            if (fused) {
                o.tFirst = t;
            } else {
                o.devBefore = fmax(o.devBefore, fabs(pos - hold));
            }
        }
        if (o.tFirst >= 0) {
            o.posMin = fmin(o.posMin, pos);
            o.posMax = fmax(o.posMax, pos);
        }
        o.fused += fused;
    }
    return o;
}

static double visStep03(double t, int i) { (void)t; (void)i; return 0.3; }
static double visStep05(double t, int i) { (void)t; (void)i; return 0.5; }
static double visStep02(double t, int i) { (void)t; (void)i; return 0.2; }
static double visZLow(double t, int i) { (void)t; (void)i; return 0.5; }       // the height reads 0.5 m low (z = 1.0 - 0.5)
static double visDescent(double t, int i) { (void)i; return 0.8 - 0.3 * t; }
static double visZigzag(double t, int i)
{
    // alternating 5-16 cm jumps per frame around the true position
    static const double mag[12] = { 0.11, 0.05, 0.16, 0.08, 0.12, 0.15, 0.06, 0.13, 0.09, 0.16, 0.07, 0.14 };
    (void)t;
    return ((i & 1) ? -1.0 : 1.0) * mag[i % 12];
}

// the hover with a vertical oscillation (1.5 Hz, +-10 cm) the IMU follows by `track` of its amplitude, the estimate 0.2 m
// off in z; the fixes see the true oscillation. Returns the time the channel is fused again (and the z error then)
static double oscRun(const posEkfParams_t *prm, double track, double offset, double *zErr)
{
    hov_t h;
    hovInit(&h, prm);
    hovSettle(&h, 50);
    h.in.strict = h.in.strictZ = true;
    const double w = 2.0 * M_PI * 1.5, dt = 0.004;
    h.e.pos[2] += (float)offset;
    h.e.vel[2] += (float)(0.1 * w * track);
    double t = 0, tRec = -1;
    for (int i = 0; i < 60 && tRec < 0; i++) {
        for (int k = 0; k < 10; k++) {
            t += dt;
            h.in.dVel[2] = (float)((G0 - 0.1 * w * w * sin(w * t) * track) * dt);
            h.us += 4000;
            h.in.nowUs = h.us;
            posEkfPredict(&h.e, &h.in);
        }
        const float p[3] = { 0, 0, (float)(1.0 + 0.1 * sin(w * t)) };
        const uint16_t seq = h.e.fixSeq;
        posEkfFix(&h.e, p, false, 0, h.us, 0, h.us);
        for (int k = 0; k < 20 && h.e.fixSeq == seq; k++) {
            t += dt;
            h.in.dVel[2] = (float)((G0 - 0.1 * w * w * sin(w * t) * track) * dt);
            h.us += 4000;
            h.in.nowUs = h.us;
            posEkfPredict(&h.e, &h.in);
        }
        const double err = fabs(h.e.pos[2] - (1.0 + 0.1 * sin(w * t)));
        if ((h.e.lastFixFlags & 2) && err < 0.08) {
            tRec = t;
            *zErr = err;
        }
    }
    return tRec;
}

static void testPolicy(void)
{
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    hov_t h;

    // first fix inits
    hovInit(&h, &prm);
    hovSteps(&h, 20);
    CHECK(!h.e.xy.initialised && !h.e.z.initialised, "initialised before a fix");
    const uint8_t m = hovFix(&h, 1.0, 2.0, 3.0);
    CHECK(m == 3 && h.e.xy.initialised && h.e.z.initialised, "first fix mask %d", m);
    CHECK(fabsf(h.e.pos[0] - 1.0f) < 1e-3f && fabsf(h.e.pos[1] - 2.0f) < 1e-3f && fabsf(h.e.pos[2] - 3.0f) < 1e-3f,
          "first fix position %g %g %g", h.e.pos[0], h.e.pos[1], h.e.pos[2]);
    CHECK(fabsf(h.e.P[0][0] - 0.015f * 0.015f) < 1e-5f && fabsf(h.e.P[0][1]) < 1e-9f && fabsf(h.e.P[0][3]) < 1e-4f, "first fix P_pp %g", h.e.P[0][0]);
    CHECK(h.e.xy.fused == 1 && h.e.z.fused == 1, "first fix counters");

    // a 0.5 m outlier is refused (z is fused), the position stays
    hovInit(&h, &prm);
    hovSettle(&h, 40);
    CHECK(h.e.xy.fused == 40 && h.e.xy.rejected == 0, "settle fused %d rejected %d", h.e.xy.fused, h.e.xy.rejected);
    hovSteps(&h, 10);
    const uint8_t mo = hovFix(&h, 0.5, 0.0, 1.0);
    CHECK((mo & 1) == 0 && (mo & 2) == 2, "outlier mask %d", mo);
    CHECK(h.e.xy.rejected == 1 && h.e.xy.rejectRun == 1 && fabsf(h.e.pos[0]) < 0.01f, "outlier: rejected %d x %g", h.e.xy.rejected, h.e.pos[0]);

    // strict policy v2 (replay failures):
    // a 0.3 m xy step of a smooth vision (030345): inside the xy cap (0.35 m), refused until the gate has widened (about a
    // second), then followed with nothing running away; a 0.5 m xy step is beyond it and stays refused for good
    hovInit(&h, &prm);
    hovSettle(&h, 50);
    h.in.strict = h.in.strictZ = true;
    runOut_t r = strictRun(&h, 0, 80, visStep03, 0.0);
    CHECK(r.tFirst > 0.3 && r.tFirst < 1.6 && r.devBefore < 0.02 && fabsf(h.e.pos[0] - 0.3f) < 0.04f && r.posMax < 0.38,
          "0.3 m xy step: followed from %.2f s, drift before %.3f m, x %g (max %g)", r.tFirst, r.devBefore, h.e.pos[0], r.posMax);
    printf("5 policy v2: 0.3 m xy step followed from %.2f s; ", r.tFirst);
    hovInit(&h, &prm);
    hovSettle(&h, 50);
    h.in.strict = h.in.strictZ = true;
    r = strictRun(&h, 0, 80, visStep05, 0.0);
    CHECK(r.tFirst < 0 && r.devBefore < 0.02 && fabsf(h.e.pos[0]) < 0.02f, "0.5 m xy step: fused at %.2f s, drift %.3f m, x %g", r.tFirst, r.devBefore, h.e.pos[0]);
    // the same at z: the height reading 0.5 m low stays refused (z gate 20 sigma or not)
    hovInit(&h, &prm);
    hovSettle(&h, 50);
    h.in.strict = h.in.strictZ = true;
    {
        runOut_t rz = strictRun(&h, 2, 80, visZLow, 1.0);
        CHECK(rz.tFirst < 0 && fabsf(h.e.pos[2] - 1.0f) < 0.02f, "z 0.5 m low: fused at %.2f s, z %g", rz.tFirst, h.e.pos[2]);
    }
    // 0.2 m off (inside the cap, a marginal 015608 fix): fused gradually in steps of at most dpFixMax
    hovInit(&h, &prm);
    hovSettle(&h, 50);
    h.in.strict = h.in.strictZ = true;
    r = strictRun(&h, 0, 40, visStep02, 0.0);
    CHECK(r.tFirst >= 0 && r.tFirst < 1.0 && fabsf(h.e.pos[0] - 0.2f) < 0.04f && r.posMax < 0.26, "0.2 m step: followed from %.2f s, x %g (max %g)", r.tFirst, h.e.pos[0], r.posMax);
    printf("0.5 m xy / z 0.5 m low stay refused, 0.2 m followed from %.2f s (max %.3f); ", r.tFirst, r.posMax);

    // a vision 13 cm off, agreeing: inside the widened gate, so fused in steps of at most dpFixMax
    hovInit(&h, &prm);
    hovSettle(&h, 50);
    h.in.strict = h.in.strictZ = true;
    float xPrev = h.e.pos[0], maxStep = 0.0f;
    int firstFused = -1;
    for (int i = 0; i < 12; i++) {
        hovSteps(&h, 10);
        const uint8_t mm = hovFix(&h, 0.13, 0.0, 1.0);
        maxStep = fmaxf(maxStep, fabsf(h.e.pos[0] - xPrev));
        xPrev = h.e.pos[0];
        if ((mm & 1) && firstFused < 0) firstFused = i;
    }
    CHECK(firstFused >= 0 && fabsf(h.e.pos[0] - 0.13f) < 0.04f && maxStep < 0.04f, "13 cm offset: first fused at fix %d, x %g, max step %g", firstFused, h.e.pos[0], maxStep);

    // a zigzag of 5-16 cm per frame: never fused, never re-anchored, the position stays
    hovInit(&h, &prm);
    hovSettle(&h, 50);
    h.in.strict = h.in.strictZ = true;
    const uint16_t fusedBefore = h.e.xy.fused;
    float zzMax = 0.0f;
    for (int i = 0; i < 12; i++) {
        hovSteps(&h, 10);
        hovFix(&h, visZigzag(0, i), 0.0, 1.0);
        zzMax = fmaxf(zzMax, fabsf(h.e.pos[0]));
    }
    CHECK(h.e.xy.fused == fusedBefore && zzMax <= 0.05f, "zigzag: fused %d (was %d) moved %.3f m", h.e.xy.fused, fusedBefore, zzMax);
    printf("zigzag moved %.3f m (%d fused); ", zzMax, h.e.xy.fused - fusedBefore);
    // the same zigzag in z (fixGateZ 20: the step check carries it)
    hovInit(&h, &prm);
    hovSettle(&h, 50);
    h.in.strict = h.in.strictZ = true;
    const uint16_t zFusedBefore = h.e.z.fused;
    float zzzMax = 0.0f;
    for (int i = 0; i < 12; i++) {
        hovSteps(&h, 10);
        hovFix(&h, 0.0, 0.0, 1.0 + visZigzag(0, i));
        zzzMax = fmaxf(zzzMax, fabsf(h.e.pos[2] - 1.0f));
    }
    CHECK(h.e.z.fused == zFusedBefore && zzzMax <= 0.05f, "z zigzag: fused %d (was %d) moved %.3f m", h.e.z.fused, zFusedBefore, zzzMax);
    printf("z zigzag moved %.3f m; ", zzzMax);

    // a smooth 0.3 m/s descent seen while the estimate hovers 20 cm off (201850 landing 2): z re-anchors
    hovInit(&h, &prm);
    hovSettle(&h, 50);
    h.in.strict = h.in.strictZ = true;
    const uint32_t usDesc0 = h.us;
    r = strictRun(&h, 2, 40, visDescent, 1.0);
    const double tDesc = r.tFirst;
    // (the run lasts as long as its fixes take to complete: the height to compare with is the vision's at the end of it)
    CHECK(tDesc >= 0 && tDesc < 0.6 && fabsf(h.e.pos[2] - (float)visDescent((h.us - usDesc0) * 1e-6, 0)) < 0.1f && fabsf(h.e.vel[2] + 0.3f) < 0.2f,
          "descent: followed from %.2f s, z %g v_z %g", tDesc, h.e.pos[2], h.e.vel[2]);
    printf("descent followed from %.2f s (v_z %.2f); ", tDesc, h.e.vel[2]);

    // an oscillating vertical (1.5 Hz, +-10 cm) with the estimate 20-30 cm off: the IMU follows it fully (a constant offset: the
    // run is a line) or half (the innovation oscillates: only the widening gate can bring the channel back)
    double zErrA = 0, zErrB = 0;
    const double tRecA = oscRun(&prm, 1.0, 0.2, &zErrA), tRecB = oscRun(&prm, 0.5, 0.2, &zErrB);
    CHECK(tRecA > 0 && tRecA < 1.5 && tRecB > 0 && tRecB < 1.7, "oscillation: recovered at %.2f s (IMU follows) and %.2f s (half)", tRecA, tRecB);
    printf("oscillation recovered at %.2f s (IMU follows) / %.2f s (half)\n", tRecA, tRecB);

    // not strict: 8 refused (1 m off), the next resets and frees the velocity and the bias (unchanged policy)
    hovInit(&h, &prm);
    hovSettle(&h, 40);
    for (int i = 0; i < 8; i++) {
        hovSteps(&h, 10);
        hovFix(&h, 1.0, 0.0, 1.0);
    }
    CHECK(h.e.xy.rejectRun == 8 && fabsf(h.e.pos[0]) < 0.02f, "non-strict run %d x %g", h.e.xy.rejectRun, h.e.pos[0]);
    const float pvvBefore = h.e.P[3][3];
    hovSteps(&h, 10);
    const uint8_t mr = hovFix(&h, 1.0, 0.0, 1.0);
    CHECK((mr & 1) && fabsf(h.e.pos[0] - 1.0f) < 1e-3f && h.e.xy.rejectRun == 0, "reset mask %d x %g", mr, h.e.pos[0]);
    CHECK(h.e.P[3][3] >= 0.25f - 1e-3f && h.e.P[9][9] >= 0.25f - 1e-3f && pvvBefore < 0.25f, "reset P_vv %g P_ba %g (before %g)", h.e.P[3][3], h.e.P[9][9], pvvBefore);

    // a gap beyond fixTimeout: the horizontal velocity restarts from rest (not strict: the fix is a first fix)
    for (int strict = 0; strict < 2; strict++) {
        hovInit(&h, &prm);
        hovSettle(&h, 40);
        h.in.strict = strict;
        h.e.vel[0] = 0.5f;
        h.e.vel[1] = 0.3f;
        h.e.P[3][3] = 1e-4f;
        hovSteps(&h, 250);              // 1 s without fixes
        const float xBefore = h.e.pos[0];
        const uint8_t mg = hovFix(&h, 0.0, 0.0, 1.0);
        CHECK(mg & 2, "gap: z fix mask %d", mg);
        CHECK(fabsf(h.e.vel[0]) < 0.1f && fabsf(h.e.vel[1]) < 0.1f && h.e.P[3][3] >= 0.2f, "gap: velocity %g %g P_vv %g", h.e.vel[0], h.e.vel[1], h.e.P[3][3]);
        if (!strict) {
            CHECK((mg & 1) && fabsf(h.e.pos[0]) < 6e-3f && xBefore > 0.4f, "gap non-strict: the fix is taken (x %g -> %g, mask %d)", xBefore, h.e.pos[0], mg);
        } else {
            CHECK(h.e.xy.initialised, "gap strict: stays initialised");
        }
    }

    // strict clamps dp, dv and dba of one fix (the limits lowered so that this P moves them)
    float dpStrict = 0, dvStrict = 0, dbaStrict = 0, dpLoose = 0, dvLoose = 0, dbaLoose = 0;
    for (int strict = 0; strict < 2; strict++) {
        posEkfParams_t pc = prm;
        pc.dpFixMax = 0.03f; pc.dvFixMax = 0.01f; pc.dbFixMax = 0.005f;
        hovInit(&h, &pc);
        hovSettle(&h, 40);
        h.in.strict = strict;
        hovSteps(&h, 6);
        while (h.e.blkDt > 0.005f) {
            hovSteps(&h, 1);            // (the phase of the covariance steps decides when this P is propagated: just after one)
        }
        memset(h.e.P, 0, sizeof(h.e.P));
        for (int i = 0; i < 15; i++) {
            h.e.P[i][i] = 1e-4f;
        }
        h.e.P[0][0] = 4.0f; h.e.P[3][3] = 1.0f; h.e.P[0][3] = h.e.P[3][0] = 1.9f; h.e.P[9][9] = 1.0f; h.e.P[0][9] = h.e.P[9][0] = 0.5f;
        h.e.xy.lastFixCapUs = h.us - 600000;
        h.e.xy.lastRxUs = h.us - 50000;
        const float x0 = h.e.pos[0], v0 = h.e.vel[0], b0 = h.e.ba[0];
        const uint8_t ms = hovFix(&h, 0.07, 0.0, 1.0);
        CHECK(ms & 1, "clamp case fixed? mask %d (strict %d)", ms, strict);
        if (strict) {
            dpStrict = h.e.pos[0] - x0; dvStrict = h.e.vel[0] - v0; dbaStrict = h.e.ba[0] - b0;
        } else {
            dpLoose = h.e.pos[0] - x0; dvLoose = h.e.vel[0] - v0; dbaLoose = h.e.ba[0] - b0;
        }
    }
    CHECK(fabsf(dpStrict) <= 0.03f + 3e-3f && fabsf(dpLoose) > 0.05f, "dp clamp: strict %g loose %g", dpStrict, dpLoose);
    CHECK(fabsf(dvStrict) <= 0.01f + 1e-3f && fabsf(dvLoose) > 0.02f, "dv clamp: strict %g loose %g", dvStrict, dvLoose);
    CHECK(fabsf(dbaStrict) <= 0.005f + 1e-4f && fabsf(dbaLoose) > 0.007f, "dba clamp: strict %g loose %g", dbaStrict, dbaLoose);
    printf("5 policy: clamps dp %.3f (loose %.3f) dv %.3f (loose %.3f) dba %.4f (loose %.4f)\n", dpStrict, dpLoose, dvStrict, dvLoose, dbaStrict, dbaLoose);

    // a fix from before the history, or from the future, is stale
    hovInit(&h, &prm);
    hovSettle(&h, 10);
    const float pz[3] = { 0, 0, 1 };
    const uint8_t mst = fixSync(&h.e, &h.in, &h.us, pz, 3, false, 0, 2000000, 0);
    {
        const uint16_t seq = h.e.fixSeq;
        posEkfFixMask(&h.e, pz, 3, false, 0, h.us + 30000, 0, h.us);
        hovSteps(&h, 12);
        CHECK(h.e.fixSeq == seq + 1 && h.e.lastFixFlags == 0, "future fix: seq %d flags %d", h.e.fixSeq, h.e.lastFixFlags);
    }
    CHECK(mst == 0 && h.e.staleFixes == 2, "stale fixes mask %d count %d", mst, h.e.staleFixes);

    // a masked-out channel keeps its counters and its last receive time
    hovInit(&h, &prm);
    hovSettle(&h, 10);
    hovSteps(&h, 10);
    const uint16_t xyFused = h.e.xy.fused;
    const uint32_t xyRx = h.e.xy.lastRxUs, zRx = h.e.z.lastRxUs;
    const uint8_t mz = fixSync(&h.e, &h.in, &h.us, pz, POS_EKF_FIX_Z, false, 0, 0, 0);
    CHECK(mz == POS_EKF_FIX_Z && h.e.xy.fused == xyFused && h.e.xy.lastRxUs == xyRx && h.e.z.lastRxUs != zRx && h.e.lastFixFlags == mz,
          "masked fix: mask %d xy fused %d (was %d) xy rx %u z rx %u", mz, h.e.xy.fused, xyFused, h.e.xy.lastRxUs, h.e.z.lastRxUs);

    // a full queue: the newest fix replaces the waiting one (a stale fix is worse than none) and it counts as dropped
    hovInit(&h, &prm);
    hovSettle(&h, 5);
    const bool q1 = posEkfFix(&h.e, pz, false, 0, h.us, 0, h.us), q2 = posEkfFix(&h.e, pz, false, 0, h.us, 0, h.us);
    const bool q3 = posEkfFix(&h.e, pz, false, 0, h.us, 0, h.us);
    const uint16_t seq0 = h.e.fixSeq;
    CHECK(q1 && q2 && q3 && h.e.fixDropped == 1 && posEkfFixPending(&h.e) == 2, "queue: %d %d %d dropped %d pending %d", q1, q2, q3, h.e.fixDropped, posEkfFixPending(&h.e));
    hovSteps(&h, 40);
    CHECK(posEkfFixPending(&h.e) == 0 && h.e.fixSeq == (uint16_t)(seq0 + 2), "queue not drained: pending %d, %d completed", posEkfFixPending(&h.e), h.e.fixSeq - seq0);

    // dragScale 2 with rpm == dragRpmRef is dragScale 0; rpm 0 falls back to 1 (f_z / g)
    {
        posEkfParams_t p0 = prm, p2 = prm, p1 = prm;
        p2.dragScale = 2; p1.dragScale = 1;
        hov_t a, b, c1, c2;
        hovInit(&a, &p0); hovInit(&b, &p2); hovInit(&c1, &p1); hovInit(&c2, &p2);
        hov_t *all[4] = { &a, &b, &c1, &c2 };
        for (int i = 0; i < 4; i++) {
            all[i]->in.airborne = true;
            all[i]->e.vel[0] = 0.6f;
            all[i]->e.vel[1] = -0.4f;
            all[i]->in.rpm = i == 1 ? p2.dragRpmRef : 0.0f;
            all[i]->in.dVel[2] *= 0.9f;                       // f_z / g = 0.9
            all[i]->in.dVel[0] = -0.4f * 0.004f;
            hovSteps(all[i], 200);
        }
        CHECK(a.e.vel[0] == b.e.vel[0] && a.e.ba[0] == b.e.ba[0] && a.e.dragFused == b.e.dragFused && a.e.dragFused > 3, "dragScale 2 at the reference rpm differs from 0: %g %g", a.e.vel[0], b.e.vel[0]);
        CHECK(c1.e.vel[0] == c2.e.vel[0] && c1.e.ba[1] == c2.e.ba[1] && a.e.ba[0] != c1.e.ba[0], "dragScale 2 without rpm differs from 1: %g %g", c1.e.vel[0], c2.e.vel[0]);
    }
}

/* ---------------------------------------------------------------- 8: heading fixes */

static void testYaw(void)
{
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    hov_t h;
    hovInit(&h, &prm);
    hovSteps(&h, 10);
    const float p[3] = { 0, 0, 1 };
    uint8_t m = fixSync(&h.e, &h.in, &h.us, p, 3, true, 3.0, 0, 0);
    CHECK((m & 4) && fabs(wrap(posEkfYaw(&h.e) - 3.0)) < 1e-3, "first yaw fix: mask %d yaw %g", m, posEkfYaw(&h.e));
    CHECK(fabsf(h.e.P[8][8] - 0.05f * 0.05f) < 2e-4f && h.e.yawInit, "first yaw fix: P_thz %g", h.e.P[8][8]);
    // across +-pi: measured -3.1 is 0.183 rad ahead of 3.0 going through pi
    hovSteps(&h, 10);
    m = fixSync(&h.e, &h.in, &h.us, p, 3, true, -3.1, 0, 0);
    const double expect = 3.0 + 0.5 * wrap(-3.1 - 3.0);
    CHECK((m & 4) && fabs(wrap(posEkfYaw(&h.e) - expect)) < 0.02, "wrap: mask %d yaw %g expected %g", m, posEkfYaw(&h.e), expect);
    // a jump beyond the gate is refused 8 times, then the heading resets
    const double target = wrap(posEkfYaw(&h.e) + 1.0);
    int refused = 0;
    for (int i = 0; i < 8; i++) {
        hovSteps(&h, 10);
        m = fixSync(&h.e, &h.in, &h.us, p, 3, true, target, 0, 0);
        refused += (m & 4) == 0;
    }
    CHECK(refused == 8 && h.e.yawRejected == 8 && fabs(wrap(posEkfYaw(&h.e) - (target - 1.0))) < 0.05, "yaw jump: refused %d count %d yaw %g", refused, h.e.yawRejected, posEkfYaw(&h.e));
    hovSteps(&h, 10);
    m = fixSync(&h.e, &h.in, &h.us, p, 3, true, target, 0, 0);
    CHECK((m & 4) && fabs(wrap(posEkfYaw(&h.e) - target)) < 1e-3 && h.e.yawRejectRun == 0, "yaw reset after 8 refusals: mask %d yaw %g target %g", m, posEkfYaw(&h.e), target);
    CHECK(fabsf(h.e.P[8][8] - 0.05f * 0.05f) < 2e-4f, "yaw reset: P_thz %g", h.e.P[8][8]);
    // a gap of more than twice fixTimeout resets as well
    hovSteps(&h, 400);
    m = fixSync(&h.e, &h.in, &h.us, p, 3, true, wrap(target + 0.4), 0, 0);
    CHECK((m & 4) && fabs(wrap(posEkfYaw(&h.e) - (target + 0.4))) < 1e-3, "yaw after a gap: mask %d yaw %g", m, posEkfYaw(&h.e));
    // the fix row of a tilted body: the heading moves by the amount the model predicts for its row (tilt part included)
    {
        posEkf_t e;
        posEkfInit(&e, &prm);
        mat3 Rt;
        eulerR(0.5, -0.7, 0.35, Rt);
        float q[4];
        matToQuat(Rt, q);
        posEkfSetQuat(&e, q);
        setP(&e, 0.01, 0.01, 0.1, 0.01, 0.001);
        e.yawInit = true;
        posEkfInput_t in = makeIn(0.004, 4000);
        in.dVel[2] = (float)(G0 * 0.004);
        uint32_t us = 4000;
        posEkfPredict(&e, &in);
        const double psi0 = posEkfYaw(&e);
        const double bx = e.R[0][0], by = e.R[1][0], bz = e.R[2][0], n = bx * bx + by * by;
        const double hx = -bz * bx / n, hy = -bz * by / n;
        const double y = 0.004;
        const float pp[3] = { e.pos[0], e.pos[1], e.pos[2] };
        fixSync(&e, &in, &us, pp, 0, true, psi0 + y, 0, 0);
        const double dpsi = wrap(posEkfYaw(&e) - psi0);
        const double var = 0.1 * 0.1 * (1 + hx * hx + hy * hy);
        const double Ry = 0.05 * 0.05;
        const double expectD = y * var / (var + Ry);
        const double expectZ = y * 0.01 / (0.01 + Ry);
        printf("8 yaw row on a tilted body (b_z %.2f): dpsi %.5f, with the tilt part %.5f, without %.5f\n", bz, dpsi, expectD, expectZ);
        CHECK(fabs(dpsi - expectD) < 0.04 * expectD && fabs(dpsi - expectZ) > 0.05 * expectZ, "tilted yaw row dpsi %g expected %g (e_z: %g)", dpsi, expectD, expectZ);
    }
}

/* ---------------------------------------------------------------- 9: ground alignment */

static void groundRun(int variant, double accN, double gyroN, bool report)
{
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    const double bgTrue[3] = { 0.012, -0.008, 0.005 };
    {
        rng_t rg = rngSeed(90 + variant);
        posEkf_t e;
        posEkfInit(&e, &prm);
        mat3 Rt, E;
        rotZ(0.4, Rt);
        // 3 deg tilt error about a world axis
        const double ax[3] = { 3.0 * DEG * 0.7071, 3.0 * DEG * 0.7071, 0 };
        double neg[3] = { -ax[0], -ax[1], -ax[2] };
        expm(neg, E);
        mat3 Re;
        mmul(E, Rt, Re);
        float q[4];
        matToQuat(Re, q);
        posEkfSetQuat(&e, q);
        e.tiltInit = variant < 2;
        if (variant == 1) {
            e.P[9][9] = e.P[10][10] = e.P[11][11] = 0.02f * 0.02f;     // a calibrated accelerometer
        }
        const double dt = 0.004;
        posEkfInput_t in = makeIn(dt, 0);
        in.onGround = true;
        mat3 RT;
        mtr(Rt, RT);
        const double up[3] = { 0, 0, G0 };
        double fb[3];
        mvec(RT, up, fb);
        double tilt0 = tiltErrDeg(Rt, e.q), tiltAt1 = 0;
        for (int k = 0; k < 2500; k++) {
            for (int i = 0; i < 3; i++) {
                in.dVel[i] = (float)(fb[i] * dt + accN * sqrt(dt) * nrand(&rg));
                in.dTheta[i] = (float)(bgTrue[i] * dt + gyroN * sqrt(dt) * nrand(&rg));
            }
            in.nowUs = (uint32_t)((k + 1) * 4000);
            posEkfPredict(&e, &in);
            if (k == 249) {
                tiltAt1 = tiltErrDeg(Rt, e.q);
            }
        }
        const double tilt = tiltErrDeg(Rt, e.q);
        double dth[3];
        attErr(Rt, e.q, dth);
        // what the accelerometer alone can see: g * tilt error + bias error
        const double obsX = G0 * (e.R[1][0] * dth[0] - e.R[0][0] * dth[1]) - e.ba[0];
        const double obsY = G0 * (e.R[1][1] * dth[0] - e.R[0][1] * dth[1]) - e.ba[1];
        double bgErr = 0;
        for (int i = 0; i < 3; i++) {
            bgErr = fmax(bgErr, fabs(e.bg[i] - bgTrue[i]));
        }
        if (report) {
            printf("9 ground (%s, noise %.2g): tilt %.2f deg at start, %.2f at 1 s, %.3f at 10 s; bg error %.4f rad/s; ba (%.3f %.3f); heading %.3f\n",
                   variant == 0 ? "prior ba 0.2" : (variant == 1 ? "ba 0.02" : "direct init"), accN, tilt0, tiltAt1, tilt, bgErr,
                   e.ba[0], e.ba[1], wrap(posEkfYaw(&e) - 0.4));
        }
        // at rest a tilt error and an accelerometer bias are one observable (g th + ba): with the bias prior of 0.2 m/s^2 the
        // tilt keeps about its share (the filter's own sigma is ~1 deg after the direct init), with a calibrated
        // accelerometer it converges
        CHECK(tilt < (variant == 0 ? 0.6 : (variant == 1 ? 0.4 : 1.5)), "ground tilt %g deg (variant %d)", tilt, variant);
        CHECK(bgErr < 0.0015, "ground gyro bias error %g (variant %d)", bgErr, variant);
        CHECK(fabs(obsX) < 0.06 && fabs(obsY) < 0.06, "ground: unseen accelerometer combination %g %g (variant %d)", obsX, obsY, variant);
        CHECK(fabsf(e.vel[0]) < 0.02f && fabsf(e.vel[1]) < 0.02f && fabsf(e.vel[2]) < 0.02f, "ground: velocity %g %g %g", e.vel[0], e.vel[1], e.vel[2]);
    }
}

static void testGround(void)
{
    for (int v = 0; v < 3; v++) {
        groundRun(v, 0.0, 0.0, true);       // ideal sensors
    }
    for (int v = 0; v < 3; v++) {
        groundRun(v, 0.02, 0.001, true);    // motors off
    }
}

/* ---------------------------------------------------------------- drag glitch (integration finding) */

// vision blind for 1.7 s, then a +2 m/s^2 body-x specific force glitch for 0.3 s, with a slight tilt error and a vertical
// velocity error: the drag update must not touch the vertical channel (z and v_z stay where the no-drag run has them)
static void dragGlitchRun(bool dragOn, float innovMax, float gate, float dvMax, double out[4], int *rejected)
{
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    prm.dragOn = dragOn;
    prm.dragInnovMax = innovMax;
    prm.dragGate = gate;
    prm.dragDvMax = dvMax;
    hov_t h;
    hovInit(&h, &prm);
    h.in.airborne = true;
    hovSettle(&h, 50);
    h.in.strict = h.in.strictZ = true;
    // a slight tilt error (1.5 deg about x, world) and 0.05 m/s of vertical velocity error
    {
        float P[15][15];
        memcpy(P, h.e.P, sizeof(P));
        mat3 E, Rc, Rn;
        const double dth[3] = { 1.5 * DEG, 0, 0 };
        expm(dth, E);
        quatToMat(h.e.q, Rc);
        mmul(E, Rc, Rn);
        float q[4];
        matToQuat(Rn, q);
        posEkfSetQuat(&h.e, q);
        memcpy(h.e.P, P, sizeof(P));
        h.e.vel[2] += 0.05f;
    }
    hovSteps(&h, 425);
    h.in.dVel[0] = (float)(2.0 * 0.004);
    hovSteps(&h, 75);
    h.in.dVel[0] = 0.0f;
    hovSteps(&h, 50);
    out[0] = h.e.vel[2]; out[1] = h.e.pos[2]; out[2] = h.e.vel[0]; out[3] = h.e.ba[2];
    *rejected = h.e.dragRejected;
}

static void testDragGlitch(void)
{
    double off[4], on[4], wide[4];
    int rOff, rOn, rWide;
    dragGlitchRun(false, 3.0f, 5.0f, 0.05f, off, &rOff);
    dragGlitchRun(true, 3.0f, 5.0f, 0.05f, on, &rOn);
    // the limits out of the way: only the consider-style update keeps the vertical channel safe
    dragGlitchRun(true, 0.0f, 50.0f, 0.0f, wide, &rWide);
    printf("drag glitch: no drag v_z %.3f z %.3f v_x %.3f | drag v_z %.3f z %.3f v_x %.3f (refused %d) | limits off v_z %.3f z %.3f ba_z %.3f (refused %d)\n",
           off[0], off[1], off[2], on[0], on[1], on[2], rOn, wide[0], wide[1], wide[3], rWide);
    CHECK(fabs(on[0] - off[0]) < 0.1 && fabs(on[1] - off[1]) < 0.05, "drag glitch moved the vertical channel: dv_z %g dz %g", on[0] - off[0], on[1] - off[1]);
    CHECK(fabs(wide[0] - off[0]) < 0.1 && fabs(wide[1] - off[1]) < 0.05 && fabs(wide[3]) < 0.05,
          "drag glitch without the limits moved the vertical channel: dv_z %g dz %g ba_z %g", wide[0] - off[0], wide[1] - off[1], wide[3]);
}

/* ---------------------------------------------------------------- 6, 7: drag observability and NEES */

typedef struct {
    bool fast;                  // trajectory: slow (<= 0.3 m/s) or faster (~0.8 m/s)
    double k;                   // the drag law of the simulated quad, f_b,xy = -k v_b,xy
    bool prior;                 // initial errors and biases drawn from the filter's priors (NEES), else the fixed ones
    double ba[3], bg[3];        // the biases when not drawn
    double tiltDeg;             // initial tilt error when not drawn (about the world x axis)
    double accNoise, gyroNoise, accBiasNoise, gyroBiasNoise;   // the truth's noise densities
    double fixSigma;
    double upErrDeg;            // Betaflight's attitude as the tilt anchor: its tilt error (Ornstein-Uhlenbeck, 3 s), 0: no anchor
    uint64_t seed;
    double tFix, tEnd;
    posEkfParams_t prm;
} sim_t;

typedef struct {
    double errP, errV;                  // at tEnd
    double tiltFix, baErrFix;           // at tFix: tilt error (deg), |ba_xy error|
    double tiltStart;
    double nees[12];
    int nNees;
    int fixes, refused;
    double tiltMax;                     // largest tilt error from 3 s to tFix
    int tiltResets, impacts;
} simOut_t;

static void simPose(const sim_t *c, double t, double k, tpose_t *o)
{
    const double A = c->fast ? 0.6 : 0.5, wx = c->fast ? 1.0 : 0.45, wy = c->fast ? 0.8 : 0.35;
    o->p[0] = A * sin(wx * t + 0.3); o->p[1] = A * sin(wy * t + 1.1); o->p[2] = 1.0 + 0.1 * sin(0.6 * t + 0.4);
    o->v[0] = A * wx * cos(wx * t + 0.3); o->v[1] = A * wy * cos(wy * t + 1.1); o->v[2] = 0.06 * cos(0.6 * t + 0.4);
    o->a[0] = -A * wx * wx * sin(wx * t + 0.3); o->a[1] = -A * wy * wy * sin(wy * t + 1.1); o->a[2] = -0.036 * sin(0.6 * t + 0.4);
    const double s[3] = { o->a[0], o->a[1], o->a[2] + G0 };
    double b3[3], n = norm3(s);
    for (int i = 0; i < 3; i++) {
        b3[i] = s[i] / n;
    }
    for (int it = 0; it < 6; it++) {
        const double vb = o->v[0] * b3[0] + o->v[1] * b3[1] + o->v[2] * b3[2];
        double F[3];
        for (int i = 0; i < 3; i++) {
            F[i] = s[i] + k * (o->v[i] - vb * b3[i]);
        }
        n = norm3(F);
        for (int i = 0; i < 3; i++) {
            b3[i] = F[i] / n;
        }
    }
    const double psi = 0.4 * sin(0.25 * t + 0.5);
    const double h[3] = { cos(psi), sin(psi), 0 };
    const double hb = h[0] * b3[0] + h[1] * b3[1] + h[2] * b3[2];
    double b1[3], b2[3];
    for (int i = 0; i < 3; i++) {
        b1[i] = h[i] - hb * b3[i];
    }
    n = norm3(b1);
    for (int i = 0; i < 3; i++) {
        b1[i] /= n;
    }
    b2[0] = b3[1] * b1[2] - b3[2] * b1[1];
    b2[1] = b3[2] * b1[0] - b3[0] * b1[2];
    b2[2] = b3[0] * b1[1] - b3[1] * b1[0];
    for (int i = 0; i < 3; i++) {
        o->R[i][0] = b1[i]; o->R[i][1] = b2[i]; o->R[i][2] = b3[i];
    }
}

// x' P^-1 x by Cholesky (n <= 9)
static double quadForm(const float P[15][15], const double *x, int n)
{
    double L[9][9] = { { 0 } }, y[9];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= i; j++) {
            double sum = P[i][j];
            for (int k = 0; k < j; k++) {
                sum -= L[i][k] * L[j][k];
            }
            if (i == j) {
                if (sum <= 0) return -1.0;
                L[i][i] = sqrt(sum);
            } else {
                L[i][j] = sum / L[j][j];
            }
        }
    }
    double q = 0;
    for (int i = 0; i < n; i++) {
        double sum = x[i];
        for (int k = 0; k < i; k++) {
            sum -= L[i][k] * y[k];
        }
        y[i] = sum / L[i][i];
        q += y[i] * y[i];
    }
    return q;
}

static void simulate(const sim_t *c, simOut_t *out)
{
    rng_t rg = rngSeed(c->seed);
    const posEkfParams_t *prm = &c->prm;
    memset(out, 0, sizeof(*out));
    const double dt = 0.004;
    const int nEnd = (int)lround(c->tEnd / dt), nFix = (int)lround(c->tFix / dt);
    tpose_t a;
    simPose(c, 0, c->k, &a);
    double ba[3], bg[3], dth0[3], ev[3], ep[3];
    if (c->prior) {
        for (int i = 0; i < 3; i++) {
            ba[i] = nrand(&rg) * prm->initSigmaBa;
            bg[i] = nrand(&rg) * prm->initSigmaBg;
            dth0[i] = nrand(&rg) * (i < 2 ? prm->initSigmaTilt : prm->initSigmaYaw);
            ev[i] = nrand(&rg) * prm->initSigmaV;
            ep[i] = nrand(&rg) * prm->initSigmaP;
        }
    } else {
        const double ev0[3] = { 0.05, -0.04, 0.02 };
        for (int i = 0; i < 3; i++) {
            ba[i] = c->ba[i]; bg[i] = c->bg[i]; ev[i] = ev0[i]; ep[i] = 0.05;
            dth0[i] = 0;
        }
        dth0[0] = c->tiltDeg * DEG;
    }
    posEkf_t e;
    posEkfInit(&e, prm);
    mat3 E, Re;
    double neg[3] = { -dth0[0], -dth0[1], -dth0[2] };
    expm(neg, E);
    mmul(E, a.R, Re);
    float q0[4];
    matToQuat(Re, q0);
    posEkfSetQuat(&e, q0);
    for (int i = 0; i < 3; i++) {
        e.pos[i] = (float)(a.p[i] + ep[i]);
        e.vel[i] = (float)(a.v[i] + ev[i]);
    }
    out->tiltStart = tiltErrDeg(a.R, e.q);
    posEkfInput_t in = makeIn(dt, 0);
    in.airborne = true;
    const int neesAt[6] = { 1000, 1500, 2000, 2500, 3000, 3500 };       // 4 .. 14 s
    uint16_t lastSeq = 0;
    double uerr[2] = { 0, 0 };
    if (c->upErrDeg > 0) {
        uerr[0] = c->upErrDeg * DEG * nrand(&rg);
        uerr[1] = c->upErrDeg * DEG * nrand(&rg);
    }
    for (int k = 0; k < nEnd; k++) {
        tpose_t b, m;
        simPose(c, (k + 1) * dt, c->k, &b);
        simPose(c, (k + 0.5) * dt, c->k, &m);
        mat3 aT, D;
        mtr(a.R, aT);
        mmul(aT, b.R, D);
        double dth[3], f[3];
        logm(D, dth);
        const double w[3] = { m.a[0], m.a[1], m.a[2] + G0 };
        mat3 mT;
        mtr(m.R, mT);
        mvec(mT, w, f);
        for (int i = 0; i < 3; i++) {
            ba[i] += c->accBiasNoise * sqrt(dt) * nrand(&rg);
            bg[i] += c->gyroBiasNoise * sqrt(dt) * nrand(&rg);
            in.dVel[i] = (float)((f[i] + ba[i]) * dt + c->accNoise * sqrt(dt) * nrand(&rg));
            in.dTheta[i] = (float)(dth[i] + bg[i] * dt + c->gyroNoise * sqrt(dt) * nrand(&rg));
        }
        if (c->upErrDeg > 0) {
            // Betaflight's attitude: the truth's tilt with a slowly wandering error, its up vector in the body frame
            const double tau = 3.0, sg = c->upErrDeg * DEG;
            for (int i = 0; i < 2; i++) {
                uerr[i] += -uerr[i] / tau * dt + sg * sqrt(2.0 * dt / tau) * nrand(&rg);
            }
            const double ne[3] = { -uerr[0], -uerr[1], 0.0 };
            mat3 En, Rb;
            expm(ne, En);
            mtr(b.R, aT);
            mmul(aT, En, Rb);
            in.upValid = true;
            for (int i = 0; i < 3; i++) {
                in.upBody[i] = (float)Rb[i][2];
            }
        }
        in.nowUs = (uint32_t)((k + 1) * 4000);
        posEkfPredict(&e, &in);
        if ((k + 1) % 10 == 0 && k + 1 <= nFix && in.nowUs > 100000) {
            tpose_t cp;
            simPose(c, (k + 1) * dt - 0.08, c->k, &cp);
            const float z[3] = { (float)(cp.p[0] + c->fixSigma * nrand(&rg)), (float)(cp.p[1] + c->fixSigma * nrand(&rg)),
                                 (float)(cp.p[2] + c->fixSigma * nrand(&rg)) };
            posEkfFix(&e, z, false, 0, in.nowUs - 80000, 0.0f, in.nowUs);
        }
        if (e.fixSeq != lastSeq) {
            lastSeq = e.fixSeq;
            out->fixes++;
            out->refused += (e.lastFixFlags & 3) != 3;
        }
        a = b;
        if (k + 1 > 750 && k + 1 <= nFix) {
            out->tiltMax = fmax(out->tiltMax, tiltErrDeg(b.R, e.q));
        }
        if (k + 1 == nFix) {
            out->tiltFix = tiltErrDeg(b.R, e.q);
            out->baErrFix = hypot(e.ba[0] - ba[0], e.ba[1] - ba[1]);
        }
        for (int j = 0; j < 6; j++) {
            if (k + 1 == neesAt[j] && out->nNees < 12) {
                double x[9], th[3];
                attErr(b.R, e.q, th);
                for (int i = 0; i < 3; i++) {
                    x[i] = b.p[i] - e.pos[i];
                    x[3 + i] = b.v[i] - e.vel[i];
                    x[6 + i] = th[i];
                }
                out->nees[out->nNees++] = quadForm(e.P, x, 9);
            }
        }
        if (k + 1 == nEnd) {
            out->tiltResets = e.tiltResets;
            out->impacts = e.impacts;
            double dp[3], dv[3];
            for (int i = 0; i < 3; i++) {
                dp[i] = b.p[i] - e.pos[i];
                dv[i] = b.v[i] - e.vel[i];
            }
            out->errP = norm3(dp);
            out->errV = norm3(dv);
        }
    }
}

static void simDefaults(sim_t *c, bool fast, bool dragOn)
{
    memset(c, 0, sizeof(*c));
    c->fast = fast;
    c->k = 0.75;
    posEkfParamsDefaults(&c->prm);
    c->prm.dragK[0] = c->prm.dragK[1] = 0.75f;
    c->prm.dragOff[0] = c->prm.dragOff[1] = 0.0f;
    c->prm.dragSigma = 0.4f;
    c->prm.dragOn = dragOn;
    c->ba[0] = c->ba[1] = 0.08;
    c->bg[0] = 0.003; c->bg[1] = -0.002; c->bg[2] = 0.002;
    c->tiltDeg = 1.0;
    // the truth's accelerometer noise is the one dragSigma 0.4 (a 20 ms mean) implies, 0.4 / sqrt(50 Hz) = 0.057 m/s^2/sqrt(Hz); the
    // filter's process noise accNoise 0.10 is the tuned, more cautious one. A truth as noisy as the filter's own (0.7 m/s^2 per
    // window against its 0.4) makes the drag update over-confident enough to lock the filter out.
    c->accNoise = 0.05; c->gyroNoise = c->prm.gyroNoise;
    c->accBiasNoise = c->prm.accBiasNoise; c->gyroBiasNoise = c->prm.gyroBiasNoise;
    c->fixSigma = 0.015;
    c->upErrDeg = 1.5;
    c->tFix = 15.0; c->tEnd = 19.0;
}

static void testDrag(void)
{
    const int nRuns = 12;
    double rmsP[2][2], rmsV[2][2], tilt[2][2], baErr[2][2], tilt0 = 0;
    for (int fast = 0; fast < 2; fast++) {
        for (int on = 0; on < 2; on++) {
            double sp = 0, sv = 0, st = 0, sb = 0;
            for (int r = 0; r < nRuns; r++) {
                sim_t c;
                simDefaults(&c, fast, on);
                c.seed = 100 + r;
                simOut_t o;
                simulate(&c, &o);
                sp += o.errP * o.errP; sv += o.errV * o.errV; st += o.tiltFix * o.tiltFix; sb += o.baErrFix * o.baErrFix;
                tilt0 = o.tiltStart;
            }
            rmsP[fast][on] = sqrt(sp / nRuns); rmsV[fast][on] = sqrt(sv / nRuns);
            tilt[fast][on] = sqrt(st / nRuns); baErr[fast][on] = sqrt(sb / nRuns);
        }
    }
    printf("6 drag (k 0.75, dragSigma 0.4, ba 0.08, tilt %.1f deg, fixes 25 Hz 1.5 cm 80 ms to 15 s, then 4 s blind; rms of %d runs):\n", tilt0, nRuns);
    for (int fast = 0; fast < 2; fast++) {
        for (int on = 1; on >= 0; on--) {
            printf("   %s trajectory, drag %s: blind end |p| err %.3f m |v| err %.3f m/s | at 15 s: tilt %.2f deg, |ba_xy| err %.3f\n",
                   fast ? "fast" : "slow", on ? "ON " : "off", rmsP[fast][on], rmsV[fast][on], tilt[fast][on], baErr[fast][on]);
        }
    }
    for (int fast = 0; fast < 2; fast++) {
        CHECK(rmsP[fast][1] < 0.6 * rmsP[fast][0] && rmsV[fast][1] < 0.6 * rmsV[fast][0],
              "drag not clearly better (%s): p %g vs %g, v %g vs %g", fast ? "fast" : "slow", rmsP[fast][1], rmsP[fast][0], rmsV[fast][1], rmsV[fast][0]);
        // the tilt error shrinks with the fixes (and without drag the bias is not observable: it drifts away)
        CHECK(tilt[fast][1] < 1.0 * tilt0 && tilt[fast][1] < tilt[fast][0], "tilt does not converge (%s): %g deg (start %g, no drag %g)", fast ? "fast" : "slow", tilt[fast][1], tilt0, tilt[fast][0]);
        // (0.6 before the work items were cut so small and paid by the task's period: the slow trajectory's bias error is
        // 0.087 -> 0.115 against 0.148 without drag; the position and velocity errors 0.70 -> 0.78 m, 0.35 -> 0.39 m/s; with the
        // items cut into slices of at most 800 instructions it is 0.116 against 0.151, still 0.8, not 0.6)
        CHECK(baErr[fast][1] < 0.8 * baErr[fast][0] && baErr[fast][1] < 0.12, "bias does not converge (%s): %g (no drag %g)", fast ? "fast" : "slow", baErr[fast][1], baErr[fast][0]);
    }
}

static double neesRun(float delayNoise, bool fast, double truthAccNoise, double perTime[6], int *badOut)
{
    const int nRuns = 30;
    double sum = 0, sumP = 0;
    int n = 0, bad = 0;
    for (int j = 0; j < 6; j++) {
        perTime[j] = 0;
    }
    for (int r = 0; r < nRuns; r++) {
        sim_t c;
        simDefaults(&c, fast, true);
        c.prm.fixDelayNoise = delayNoise;
        c.accNoise = truthAccNoise;
        c.prior = true;
        c.prm.initSigmaYaw = 0.1f;                   // the heading is known to a few degrees (a yaw fix at start)
        c.seed = 500 + r;
        simOut_t o;
        simulate(&c, &o);
        for (int j = 0; j < o.nNees; j++) {
            if (!(o.nees[j] >= 0.0)) {
                bad++;
                continue;
            }
            sum += o.nees[j];
            perTime[j] += o.nees[j];
            n++;
        }
        (void)sumP;
    }
    for (int j = 0; j < 6; j++) {
        perTime[j] /= nRuns;
    }
    *badOut = bad;
    return sum / n;
}

static void testNees(void)
{
    double pt[6], ptNo[6], ptFast[6], ptHot[6];
    int bad, badNo, badFast, badHot;
    const double mean = neesRun(1.0f, false, 0.05, pt, &bad);
    const double meanNo = neesRun(0.0f, false, 0.05, ptNo, &badNo);
    const double meanFast = neesRun(1.0f, true, 0.05, ptFast, &badFast);
    const double meanHot = neesRun(1.0f, false, 0.10, ptHot, &badHot);
    printf("7 NEES [p v th] (9 dof), 30 runs x 6 times (4,6,..,14 s), consistent = 9; truth accelerometer noise 0.05 (identified), the filter assumes 0.10:\n");
    printf("   slow trajectory, delay noise term on : mean %.2f  per time", mean);
    for (int j = 0; j < 6; j++) printf(" %.1f", pt[j]);
    printf("\n   slow trajectory, delay noise term off: mean %.2f  per time", meanNo);
    for (int j = 0; j < 6; j++) printf(" %.1f", ptNo[j]);
    printf("\n   fast trajectory, delay noise term on : mean %.2f  per time", meanFast);
    for (int j = 0; j < 6; j++) printf(" %.1f", ptFast[j]);
    printf("\n   slow trajectory, truth noise 0.10 (= the filter's, the drag sigma then 0.4 vs 0.7 m/s^2 per window): mean %.2f  per time", meanHot);
    for (int j = 0; j < 6; j++) printf(" %.1f", ptHot[j]);
    printf("\n");
    CHECK(bad == 0 && badNo == 0 && badFast == 0 && badHot == 0, "NEES: non-positive-definite covariances %d %d %d %d", bad, badNo, badFast, badHot);
    CHECK(mean > 4.0 && mean < 15.0, "NEES %g is grossly over/under-confident (consistent: 9)", mean);
    CHECK(meanFast > 4.0 && meanFast < 15.0, "NEES (fast) %g is grossly over/under-confident (consistent: 9)", meanFast);
    CHECK(meanHot > 5.0 && meanHot < 25.0, "NEES (truth noise = the filter's) %g is grossly over/under-confident", meanHot);
}

/* ---------------------------------------------------------------- 10: hygiene */

// the correlation matrix of P plus a little must factor: P is positive semi-definite up to rounding
static bool psdOk(const posEkf_t *e)
{
    double C[15][15], L[15][15] = { { 0 } };
    for (int i = 0; i < 15; i++) {
        for (int j = 0; j < 15; j++) {
            C[i][j] = e->P[i][j] / sqrt((double)e->P[i][i] * e->P[j][j]) + (i == j ? 1e-3 : 0.0);
        }
    }
    for (int i = 0; i < 15; i++) {
        for (int j = 0; j <= i; j++) {
            double sum = C[i][j];
            for (int k = 0; k < j; k++) {
                sum -= L[i][k] * L[j][k];
            }
            if (i == j) {
                if (sum <= 0) return false;
                L[i][i] = sqrt(sum);
            } else {
                L[i][j] = sum / L[j][j];
            }
        }
    }
    return true;
}

static void testHygiene(void)
{
    sim_t c;
    simDefaults(&c, false, true);
    posEkfParams_t prm = c.prm;
    posEkf_t e;
    posEkfInit(&e, &prm);
    rng_t rg = rngSeed(777);
    const double lo[5] = { 1e-6, 1e-6, 1e-7, 1e-6, 1e-9 };
    const double hi[5] = { 100.0, 4.0, 10.0, (double)prm.accBiasMax * prm.accBiasMax, (double)prm.gyroBiasMax * prm.gyroBiasMax };
    uint32_t us = 0xFFFFFFFFu - 100u * 1000000u;        // the clock wraps after 100 s
    double t = 0;
    tpose_t a;
    simPose(&c, 0, c.k, &a);
    posEkfInput_t in = makeIn(0.004, 0);
    in.airborne = true;
    long steps = 0, asym = 0, badDiag = 0, nonfinite = 0, biasOut = 0, notPsd = 0, psdChecks = 0, stale = 0, fixes = 0, yawFixes = 0;
    double nextFix = 0.05, nextToggle = 20.0;
    double worstQ = 0;
    const double tEnd = 600.0;
    while (t < tEnd) {
        const double dt = 0.0015 + 0.0045 * urand(&rg);
        tpose_t b, m;
        simPose(&c, t + dt, c.k, &b);
        simPose(&c, t + 0.5 * dt, c.k, &m);
        mat3 aT, D, mT;
        mtr(a.R, aT);
        mmul(aT, b.R, D);
        double dth[3], f[3];
        logm(D, dth);
        const double w[3] = { m.a[0], m.a[1], m.a[2] + G0 };
        mtr(m.R, mT);
        mvec(mT, w, f);
        for (int i = 0; i < 3; i++) {
            in.dVel[i] = (float)((f[i] + 0.05) * dt + 0.1 * sqrt(dt) * nrand(&rg));
            in.dTheta[i] = (float)(dth[i] + 0.003 * dt + 0.002 * sqrt(dt) * nrand(&rg));
        }
        if (urand(&rg) < 2e-4) {            // a spike
            in.dVel[(int)(urand(&rg) * 3)] += (float)(50.0 * dt * nrand(&rg));
            in.dTheta[(int)(urand(&rg) * 3)] += (float)(20.0 * dt * nrand(&rg));
        }
        in.dt = (float)dt;
        us += (uint32_t)lround(dt * 1e6);
        in.nowUs = us;
        in.throttle = (float)(0.5 + 0.5 * sin(0.7 * t));
        in.rpm = in.throttle * 30000.0f;
        if (t > nextToggle) {
            nextToggle += 5.0 + 20.0 * urand(&rg);
            const int mode = (int)(urand(&rg) * 4);
            in.onGround = mode == 0; in.airborne = mode != 0;
            in.strict = (mode & 1) != 0; in.strictZ = (mode & 2) != 0;
            if (mode == 0) in.throttle = 0.0f;
        }
        if (in.onGround) in.throttle = 0.0f;
        posEkfPredict(&e, &in);
        a = b;
        t += dt;
        steps++;
        if (t >= nextFix) {
            nextFix += 0.02 + 0.08 * urand(&rg);
            const double delay = 0.3 * urand(&rg) * (urand(&rg) < 0.98 ? 1.0 : 3.0);
            tpose_t cp;
            simPose(&c, fmax(0.0, t - delay), c.k, &cp);
            float z[3];
            const bool outlier = urand(&rg) < 0.05;
            for (int i = 0; i < 3; i++) {
                z[i] = (float)(cp.p[i] + 0.015 * nrand(&rg) + (outlier ? (0.3 + 1.7 * urand(&rg)) * (urand(&rg) < 0.5 ? -1 : 1) : 0.0));
            }
            const bool yawFix = urand(&rg) < 0.2;
            const double yawMeas = yawOf(cp.R) + 0.03 * nrand(&rg) + (urand(&rg) < 0.05 ? 0.7 : 0.0);
            const uint8_t chan = (uint8_t)(1 + (int)(urand(&rg) * 3));
            const uint32_t cap = us - (uint32_t)lround(delay * 1e6);
            fixes += posEkfFixMask(&e, z, chan > 3 ? 3 : chan, yawFix, (float)wrap(yawMeas), cap, urand(&rg) < 0.2 ? 0.0f : 0.02f, us);
            yawFixes += yawFix;
        }
        if (steps % 500 == 0) {
            bool fin = true;
            for (int i = 0; i < 3; i++) {
                fin = fin && finiteF(e.pos[i]) && finiteF(e.vel[i]) && finiteF(e.ba[i]) && finiteF(e.bg[i]);
                biasOut += fabsf(e.ba[i]) > prm.accBiasMax || fabsf(e.bg[i]) > prm.gyroBiasMax;
            }
            for (int i = 0; i < 15; i++) {
                for (int j = 0; j < 15; j++) {
                    fin = fin && finiteF(e.P[i][j]);
                    asym += e.P[i][j] != e.P[j][i];
                }
                const double d = e.P[i][i];
                // (the limits are applied by the last slice of a covariance step: P is read whole)
                badDiag += posEkfPSettled(&e) && (!(d >= lo[i / 3] * 0.999) || d > hi[i / 3] * 1.001);
            }
            nonfinite += !fin;
            const double qn = (double)e.q[0] * e.q[0] + (double)e.q[1] * e.q[1] + (double)e.q[2] * e.q[2] + (double)e.q[3] * e.q[3];
            worstQ = fmax(worstQ, fabs(qn - 1.0));
            if (steps % 5000 == 0 && fin) {
                psdChecks++;
                notPsd += !psdOk(&e);
            }
        }
    }
    stale = e.staleFixes;
    printf("10 hygiene: %.0f s, %ld steps (dt 1.5-6 ms, clock wrap), %ld fixes queued (%ld with yaw, %ld stale, %d dropped, %d completed), %ld PSD checks\n", tEnd, steps, fixes, yawFixes, stale, e.fixDropped, e.fixSeq, psdChecks);
    CHECK(nonfinite == 0, "non-finite values %ld times", nonfinite);
    CHECK(asym == 0, "P asymmetric %ld entries", asym);
    CHECK(badDiag == 0, "diagonal outside its limits %ld times", badDiag);
    CHECK(biasOut == 0, "bias beyond its clamp %ld times", biasOut);
    CHECK(worstQ < 1e-5, "quaternion norm off by %g", worstQ);
    CHECK(notPsd == 0, "P not positive semi-definite %ld of %ld checks", notPsd, psdChecks);
}

/* ---------------------------------------------------------------- 11: cost */

static double nowNs(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1e9 + ts.tv_nsec;
}

static void testCost(void)
{
    // host timing of the call mix of a flight: predict with a drag item, 25 Hz fixes with a heading, the covariance step;
    // the Cortex-M4 instruction counts (the budget: <= 5k per call, <= 3.5k average, a fix call <= 1k) are measured by
    // qemu/run_bench.sh, see the commit message
    sim_t c;
    simDefaults(&c, false, true);
    posEkfParams_t prm = c.prm;
    hov_t h;
    hovInit(&h, &prm);
    hovSettle(&h, 20);
    h.in.airborne = true;
    h.in.strict = h.in.strictZ = true;
    const int n = 200000;
    double tPred = 0, tPredMax = 0, tFix = 0;
    int nFix = 0;
    for (int i = 0; i < n; i++) {
        h.us += 4000;
        h.in.nowUs = h.us;
        if (i % 10 == 4) {
            const float p[3] = { 0, 0, 1 };
            const double t0 = nowNs();
            posEkfFix(&h.e, p, true, 0.0f, h.us - 80000, 0.0f, h.us);
            tFix += nowNs() - t0;
            nFix++;
        }
        const double t0 = nowNs();
        posEkfPredict(&h.e, &h.in);
        const double d = nowNs() - t0;
        tPred += d;
        if (d > tPredMax) tPredMax = d;
    }
    printf("11 cost, host: predict %.0f ns avg, %.0f ns max (%d fixes with heading, %.0f ns to queue one); %d fixes completed, %d dropped\n",
           tPred / n, tPredMax, nFix, tFix / nFix, h.e.fixSeq, h.e.fixDropped);
    CHECK(h.e.xy.fused > 100 && h.e.fixDropped == 0, "fixes were not processed: fused %d dropped %d", h.e.xy.fused, h.e.fixDropped);
}

/* ---------------------------------------------------------------- zero velocity while taking off */

// the loop still calls it on the ground while the quad is already rising (take-off above 0.9 hover): the zero-velocity
// update must not push the accelerometer's real upward reading into ba_z; with zuptKeepBias it pulls v and leaves the biases
static void zuptRun(bool keep, double *baZ, double *vZ, double *bgMax)
{
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    hov_t h;
    hovInit(&h, &prm);
    h.e.tiltInit = true;
    h.in.onGround = true;
    h.in.throttle = 0.5f;
    h.in.zuptKeepBias = keep;
    hovSteps(&h, 250);                          // on the ground, at rest
    h.in.dVel[2] = (float)((G0 + 0.8) * 0.004); // rising: a_z = 0.8 m/s^2
    hovSteps(&h, 250);                          // 1 s
    *baZ = h.e.ba[2];
    *vZ = h.e.vel[2];
    *bgMax = fmax(fabs(h.e.bg[0]), fmax(fabs(h.e.bg[1]), fabs(h.e.bg[2])));
}

static void testZuptKeepBias(void)
{
    double baOff, vOff, bgOff, baOn, vOn, bgOn;
    zuptRun(false, &baOff, &vOff, &bgOff);
    zuptRun(true, &baOn, &vOn, &bgOn);
    printf("zupt while rising (a_z 0.8 m/s^2, 1 s): ba_z %.3f / v_z %.3f without, ba_z %.3f / v_z %.3f with zuptKeepBias\n", baOff, vOff, baOn, vOn);
    CHECK(fabs(baOn) < 0.05 && fabs(bgOn) < 1e-4, "zuptKeepBias: ba_z %g bg %g moved", baOn, bgOn);
    CHECK(fabs(baOff) > 0.1, "without it the zero-velocity update moves ba_z only %g (the test would prove nothing)", baOff);
    CHECK(vOn < 0.6 && vOn > 0.0, "zuptKeepBias: v_z %g (still pulled towards zero)", vOn);
}

/* ---------------------------------------------------------------- the floor forbids (20261211_083544, after the battery swap) */

// Carried by hand with the motors off the climb rate passed the vertical zero-velocity update's gate, was refused from then
// on, ran to -28 m/s and took the height to -32 m; every fix was refused or reset the height onto a state falling at
// 28 m/s, and the take-off went up on it. On the floor, disarmed, with a 0.3 m/s^2 accelerometer error and no fixes for
// 10 s: shaken by hand for 1 s (+-4 m/s^2 at 3 Hz) and put down; then thrown far off (z -30 m, v_z -28 m/s, v_x 3 m/s);
// then the fixes come. And armed at lifting thrust: a sinking estimate is the floor's to zero, a climbing one is gated
static void testFloorForbids(void)
{
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    hov_t h;
    hovInit(&h, &prm);
    h.e.tiltInit = true;
    h.e.pos[2] = 0.0f;
    h.in.onGround = true;
    h.in.throttle = 0.0f;
    rng_t r = rngSeed(7);
    double vMax = 0.0;
    for (int k = 0; k < 2500; k++) {
        const double t = k * 0.004;
        const double shake = t > 1.0 && t < 2.0 ? 4.0 * sin(2.0 * M_PI * 3.0 * t) : 0.0;
        h.in.dVel[2] = (float)((G0 + 0.3 + shake + 0.3 * nrand(&r)) * 0.004);
        hovSteps(&h, 1);
        if (t > 3.0) {
            vMax = fmax(vMax, fabs(h.e.vel[2]));
        }
    }
    printf("on the floor, disarmed, shaken for 1 s, 0.3 m/s^2 accelerometer error, no fixes for 10 s: |v_z| after it at most "
           "%.3f m/s, z %.3f m, %u velocity restarts\n", vMax, h.e.pos[2], h.e.velResets);
    CHECK(vMax < 0.05 && fabsf(h.e.pos[2]) < 0.5f, "the floor holds the climb rate without fixes: |v_z| %.3f, z %.3f", vMax,
          h.e.pos[2]);

    h.e.pos[2] = -30.0f;
    h.e.vel[2] = -28.0f;
    h.e.vel[0] = 3.0f;
    const uint8_t resets0 = h.e.velResets;
    h.in.dVel[2] = (float)(G0 * 0.004);
    hovSteps(&h, 50);
    printf("thrown to z -30 m, v_z -28 m/s, v_x 3 m/s: v (%.3f %.3f %.3f) after 0.2 s, %u restarts, ba (%.3f %.3f %.3f)\n", h.e.vel[0],
           h.e.vel[1], h.e.vel[2], (uint8_t)(h.e.velResets - resets0), h.e.ba[0], h.e.ba[1], h.e.ba[2]);
    CHECK(fabsf(h.e.vel[2]) < 0.05f && fabsf(h.e.vel[0]) < 0.05f && (uint8_t)(h.e.velResets - resets0) == 2,
          "a velocity the floor forbids restarts at zero (v_x %.3f v_z %.3f)", h.e.vel[0], h.e.vel[2]);
    CHECK(fabsf(h.e.ba[2]) < 0.45f && fabsf(h.e.ba[0]) < 0.1f, "... without going into the biases (%.3f %.3f)", h.e.ba[0], h.e.ba[2]);
    int nFix = 0;
    for (; nFix < 30 && !(fabsf(h.e.pos[2] - 0.02f) < 0.03f && h.e.z.rejectRun == 0); nFix++) {
        hovSteps(&h, 8);
        const float p[3] = { 0.0f, 0.0f, 0.02f };
        fixSync(&h.e, &h.in, &h.us, p, POS_EKF_FIX_XY | POS_EKF_FIX_Z, false, 0, 80000, 0.0f);
    }
    hovSteps(&h, 250);
    printf("   then fixes at z 0.02 m: the height is theirs after %d of them, z %.3f v_z %.3f a second later\n", nFix, h.e.pos[2],
           h.e.vel[2]);
    CHECK(nFix <= 12 && fabsf(h.e.pos[2] - 0.02f) < 0.03f && fabsf(h.e.vel[2]) < 0.05f,
          "the height comes back from the fixes (%d fixes, z %.3f)", nFix, h.e.pos[2]);

    // armed, spooling up (throttle 0.35): the estimate sinking past the gate is zeroed, climbing past it is left (a lift-off)
    for (int up = 0; up < 2; up++) {
        hovInit(&h, &prm);
        h.e.tiltInit = true;
        h.e.pos[2] = 0.0f;
        h.in.onGround = true;
        h.in.throttle = 0.35f;
        hovSteps(&h, 250);
        h.e.vel[2] = up ? 0.4f : -0.4f;
        hovSteps(&h, 25);
        printf("   armed at 0.35 throttle on the floor, v_z set to %+.1f m/s: %.3f after 0.1 s\n", up ? 0.4 : -0.4, h.e.vel[2]);
        if (up) {
            CHECK(h.e.vel[2] > 0.3f, "a climb past the gate is not the floor's to zero (%.3f)", h.e.vel[2]);
        } else {
            CHECK(fabsf(h.e.vel[2]) < 0.05f, "the floor: it cannot sink (%.3f)", h.e.vel[2]);
        }
    }
}

/* ---------------------------------------------------------------- a lift-off under the ground updates (HIL 20261203 take-off) */

// armed on the floor (onGround), the quad rises at a_z = aUp from t = 1 s: the climb rate after 0.5 s (the truth: 0.5 aUp)
static double liftoffVz(float gate, double aUp, double accNoise, uint64_t seed)
{
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    prm.zuptGate = gate;
    hov_t h;
    hovInit(&h, &prm);
    h.e.tiltInit = true;
    h.e.pos[2] = 0.0f;
    h.in.onGround = true;
    h.in.throttle = 0.35f;
    rng_t r = rngSeed(seed);
    for (int k = 0; k < 375; k++) {
        const double a = k < 250 ? 0.0 : aUp;
        h.in.dVel[2] = (float)((G0 + a + accNoise * nrand(&r)) * 0.004);
        hovSteps(&h, 1);
    }
    return h.e.vel[2];
}

// a delayed height fix 5 cm above the estimate after the velocity variance was opened (the loops' lift-off: P_vv 0.3^2): the
// climb rate it moves, with the delay's covariance (posEkfInflate's delay) and without
static double inflatedFixDv(float delay)
{
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    hov_t h;
    hovInit(&h, &prm);
    h.e.tiltInit = true;
    hovSettle(&h, 20);
    hovSteps(&h, 100);
    const float varV[3] = { 0.0f, 0.0f, 0.09f }, varB[3] = { 0.0f, 0.0f, 0.0f };
    posEkfInflate(&h.e, varV, varB, delay);
    const float v0 = h.e.vel[2];
    const float p[3] = { 0.0f, 0.0f, h.e.pos[2] + 0.05f };
    fixSync(&h.e, &h.in, &h.us, p, POS_EKF_FIX_Z, false, 0, 170000, 0.0f);
    return h.e.vel[2] - v0;
}

static void testLiftoff(void)
{
    // (1) the vertical zero-velocity update lets a real lift-off through: 3 m/s^2 for 0.5 s is 1.5 m/s
    const double vGate = liftoffVz(3.0f, 3.0, 0.2, 1), vNone = liftoffVz(0.0f, 3.0, 0.2, 1);
    printf("lift-off under the zero-velocity update (3 m/s^2 for 0.5 s, truth 1.5 m/s): v_z %.2f gated, %.2f without the gate\n", vGate, vNone);
    CHECK(vGate > 1.0, "gated update: v_z %g after the lift-off (truth 1.5)", vGate);
    CHECK(vNone < 0.5, "without the gate the zero-velocity update holds v_z at %g (the test would prove nothing)", vNone);
    // (2) ... and still holds a quad that is not rising: a 0.3 m/s^2 error and noise on the floor stay at ~0
    double worst = 0.0;
    for (int k = 0; k < 4; k++) {
        worst = fmax(worst, fabs(liftoffVz(3.0f, 0.3, 0.3, 10 + k)));
    }
    printf("   on the floor with a 0.3 m/s^2 accelerometer error and noise: |v_z| after 1.5 s at most %.3f\n", worst);
    CHECK(worst < 0.08, "the gated update still holds a quad at rest: |v_z| %g", worst);
    // (3) an update armed by the ground window and still waiting when the mode changes is dropped (it would take the climb out)
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    hov_t h;
    hovInit(&h, &prm);
    h.e.tiltInit = true;
    h.in.onGround = true;
    hovSteps(&h, 50);
    h.e.gndPend = true;                 // armed by the last window, behind other work
    h.e.gndNext = 2;                    // the vertical one
    h.e.gndFm[0] = h.e.gndFm[1] = 0.0f;
    h.e.gndFm[2] = (float)G0;
    h.e.vel[2] = 0.6f;
    h.e.P[5][5] = 0.09f;
    h.in.onGround = false;
    h.in.airborne = true;
    hovSteps(&h, 1);
    printf("   a pending ground update after the lift-off: v_z %.3f (0.6 before), still pending %d\n", h.e.vel[2], h.e.gndPend);
    CHECK(!h.e.gndPend && h.e.vel[2] > 0.55, "stale ground update executed after the mode change: v_z %g pending %d", h.e.vel[2], h.e.gndPend);
    // (4) the velocity variance opened at the lift-off comes with the position it has built over the fixes' delay
    const double dvPlain = inflatedFixDv(0.0f), dvDelay = inflatedFixDv(0.17f);
    printf("   a 5 cm fix, 0.17 s old, after P_vv is opened to 0.3^2: dv_z %.3f without the delay's covariance, %.3f with it\n", dvPlain, dvDelay);
    CHECK(dvPlain < -0.1, "without the delay the fix moves v_z by %g (the test would prove nothing)", dvPlain);
    CHECK(dvDelay > -0.03, "with the delay the fix moves v_z by %g (a climb that has happened is not read as a slower one)", dvDelay);
    // (5) the gate does not keep a wrong velocity after a touchdown with no fixes: the refused updates leave P_vv to grow
    // (and a landing opens it), so the zero-velocity update takes it back within 3 s, whichever way it was wrong
    double worstTd = 0.0;
    for (int k = 0; k < 4; k++) {
        static const double VE[4] = { 0.4, -0.4, 0.8, 0.25 };
        hov_t t;
        hovInit(&t, &prm);
        t.e.tiltInit = true;
        t.in.airborne = true;
        t.in.throttle = 0.4f;
        hovSettle(&t, 40);
        t.in.airborne = false;
        t.in.onGround = true;
        t.in.throttle = 0.0f;
        t.e.vel[2] = (float)VE[k];
        hovSteps(&t, 750);
        worstTd = fmax(worstTd, fabs(t.e.vel[2]));
    }
    printf("   touchdown with v_z wrong by 0.25 to 0.8 m/s and no fixes: |v_z| after 3 s at most %.3f\n", worstTd);
    CHECK(worstTd < 0.05, "the gated update takes a wrong velocity back after a touchdown without fixes: |v_z| %g", worstTd);
}

/* ---------------------------------------------------------------- tilt anchor to Betaflight's attitude */

static void upOf(const mat3 R, float up[3]) { for (int i = 0; i < 3; i++) up[i] = (float)R[2][i]; }

static void testTiltAnchor(void)
{
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    mat3 Rt;
    eulerR(0.7, 0.0, 0.0, Rt);              // level, heading 0.7
    float upTrue[3];
    upOf(Rt, upTrue);

    // a tilt 15 deg off (beyond tiltResetMax): hard reset onto Betaflight's tilt, heading kept, velocity opened up
    {
        hov_t h;
        hovInit(&h, &prm);
        mat3 E, Re;
        const double dth[3] = { -0.3, 0.2, 0.0 };         // 0.36 rad = 21 deg, world frame
        expm(dth, E);
        mmul(E, Rt, Re);
        float q[4];
        matToQuat(Re, q);
        posEkfSetQuat(&h.e, q);
        h.e.yawInit = true;
        const double psi0 = posEkfYaw(&h.e);
        const double tilt0 = tiltErrDeg(Rt, h.e.q);
        h.in.upValid = true;
        memcpy(h.in.upBody, upTrue, sizeof(upTrue));
        hovSteps(&h, 300);                  // the anchor runs once a second
        const double tilt1 = tiltErrDeg(Rt, h.e.q);
        printf("tilt anchor: %.1f deg off -> %.2f deg after the reset (resets %d), heading moved %.4f rad, P_vv %.3f\n", tilt0, tilt1, h.e.tiltResets, wrap(posEkfYaw(&h.e) - psi0), h.e.P[3][3]);
        CHECK(h.e.tiltResets == 1 && tilt1 < 0.5 && fabs(wrap(posEkfYaw(&h.e) - psi0)) < 0.02, "tilt reset: resets %d tilt %g heading %g", h.e.tiltResets, tilt1, wrap(posEkfYaw(&h.e) - psi0));
        CHECK(h.e.P[3][3] >= 0.09f - 1e-3f || h.e.tiltRefFused > 0, "tilt reset: P_vv %g", h.e.P[3][3]);
    }
    // a 3 deg error (inside the gate): fused, and the tilt follows Betaflight's
    {
        hov_t h;
        hovInit(&h, &prm);
        mat3 E, Re;
        const double dth[3] = { 0.03, -0.04, 0.0 };
        expm(dth, E);
        mmul(E, Rt, Re);
        float q[4];
        matToQuat(Re, q);
        posEkfSetQuat(&h.e, q);
        h.in.upValid = true;
        memcpy(h.in.upBody, upTrue, sizeof(upTrue));
        const double tilt0 = tiltErrDeg(Rt, h.e.q);
        hovSteps(&h, 2000);
        const double tilt1 = tiltErrDeg(Rt, h.e.q);
        CHECK(h.e.tiltRefFused >= 5 && h.e.tiltResets == 0 && tilt1 < 0.8 * tilt0, "tilt anchor: fused %d resets %d tilt %g -> %g", h.e.tiltRefFused, h.e.tiltResets, tilt0, tilt1);
    }
    // a collapsed tilt covariance (0.06 deg) with Betaflight 14 deg away (inside the reset limit): the anchor still has its say
    {
        hov_t h;
        hovInit(&h, &prm);
        mat3 E, Re;
        const double dth[3] = { 0.0, 0.24, 0.0 };
        expm(dth, E);
        mmul(E, Rt, Re);
        float q[4];
        matToQuat(Re, q);
        posEkfSetQuat(&h.e, q);
        for (int i = 6; i < 9; i++) {
            h.e.P[i][i] = 1e-6f;
        }
        h.in.upValid = true;
        memcpy(h.in.upBody, upTrue, sizeof(upTrue));
        const double tilt0 = tiltErrDeg(Rt, h.e.q);
        hovSteps(&h, 2000);
        const double tilt1 = tiltErrDeg(Rt, h.e.q);
        CHECK(h.e.tiltResets == 0 && tilt1 < 0.7 * tilt0, "collapsed tilt: resets %d tilt %g -> %g", h.e.tiltResets, tilt0, tilt1);
    }
    // upValid false: nothing happens
    {
        hov_t h;
        hovInit(&h, &prm);
        hovSteps(&h, 300);
        CHECK(h.e.tiltRefFused == 0 && h.e.tiltResets == 0 && h.e.tiltRefRejected == 0, "tilt anchor without a valid attitude acted");
    }
}

// the lock-out: the fast trajectory with an accelerometer as noisy as the filter's own (0.10: 0.7 m/s^2 per drag window
// against dragSigma 0.4) drove the tilt to 25 deg without an anchor; with Betaflight's attitude (1.5 deg wandering error) it
// stays below the anchor's reset limit
static void testLockout(void)
{
    const int nSeeds = 24;
    int divergedOff = 0, divergedOn = 0;
    double tiltMaxOn = 0, tiltMaxOff = 0, pOn = 0;
    int resets = 0, impacts = 0;
    for (int anchor = 0; anchor < 2; anchor++) {
        for (int r = 0; r < nSeeds; r++) {
            sim_t c;
            simDefaults(&c, true, true);
            c.accNoise = 0.10;
            c.prm.dragSigma = 0.4f;
            c.upErrDeg = anchor ? 1.5 : 0.0;
            c.seed = 100 + r;
            simOut_t o;
            simulate(&c, &o);
            if (anchor) {
                divergedOn += o.errP > 3.0;
                tiltMaxOn = fmax(tiltMaxOn, o.tiltMax);
                pOn += o.errP * o.errP;
                resets += o.tiltResets;
                impacts += o.impacts;
            } else {
                divergedOff += o.errP > 3.0;
                tiltMaxOff = fmax(tiltMaxOff, o.tiltMax);
            }
        }
    }
    printf("lock-out check (fast, truth noise 0.10, dragSigma 0.4, %d seeds): no anchor: %d diverged, tilt up to %.1f deg; anchor: %d diverged, tilt up to %.1f deg, blind-end |p| rms %.2f m, %d resets, %d impacts in %d s of flight\n",
           nSeeds, divergedOff, tiltMaxOff, divergedOn, tiltMaxOn, sqrt(pOn / nSeeds), resets, impacts, nSeeds * 19);
    // the anchor (5 deg sigma, reset at 15 deg) is a divergence guard, not a tilt source: no seed ends at the tilt of the lock-out
    // (one seed of margin: seed 106 ends at 2.9 m against the 3 m limit with the covariance work in one item per predict and
    // 3.1 m with it in items of their own, 1.9 to 3.1 m for any budget; over 200 seeds both versions have 2-3 that diverge,
    // with or without the anchor, and the same rms)
    CHECK(divergedOn <= divergedOff + 1 && tiltMaxOn < 15.0, "lock-out with the anchor: %d diverged (%d without), tilt up to %g deg", divergedOn, divergedOff, tiltMaxOn);
}

/* ---------------------------------------------------------------- a slower (or faster) task */

// the scheduling is by time: a task at 500..60 Hz with 30 Hz fixes (heading in every other one), the drag and the anchor
// on: nothing dropped, every fix processed, the hover held, the windows and the anchor running at their rates
static void testSlowTask(void)
{
    static const double dts[7] = { 0.001, 0.002, 0.004, 0.006, 0.008, 0.012, 0.016 };
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    for (int v = 0; v < 7; v++) {
        const double dt = dts[v];
        hov_t h;
        hovInit(&h, &prm);
        h.in.dt = (float)dt;
        h.in.dVel[2] = (float)(G0 * dt);
        h.in.airborne = true;
        h.in.strict = h.in.strictZ = true;
        h.in.upValid = true;
        h.in.upBody[2] = 1.0f;
        rng_t rg = rngSeed(40 + v);
        const double tEnd = 12.0;
        double t = 0, nextFix = 0.1;
        int queued = 0;
        double maxErr = 0;
        uint32_t us = 0;
        while (t < tEnd) {
            t += dt;
            us += (uint32_t)lround(dt * 1e6);
            h.in.nowUs = us;
            h.in.rpm = 0.0f;
            posEkfPredict(&h.e, &h.in);
            if (t >= nextFix) {
                nextFix += 1.0 / 30.0;
                const float p[3] = { (float)(0.01 * nrand(&rg)), (float)(0.01 * nrand(&rg)), (float)(1.0 + 0.01 * nrand(&rg)) };
                queued += posEkfFix(&h.e, p, (queued & 1) != 0, 0.0f, us - 80000, 0.0f, us);
            }
            if (t > 3.0) {
                maxErr = fmax(maxErr, hypot(h.e.pos[0], h.e.pos[1]));
            }
        }
        const int pending = posEkfFixPending(&h.e);
        printf("   slow task dt %2.0f ms: %d fixes queued, %d completed (+%d pending), %d dropped, drag fused %d, anchor %d, hold error %.3f m, hist %d entries\n",
               dt * 1000, queued, h.e.fixSeq, pending, h.e.fixDropped, h.e.dragFused, h.e.tiltRefFused, maxErr, h.e.histCount);
        CHECK(h.e.fixDropped == 0 && h.e.fixSeq + pending == queued, "dt %g: dropped %d completed %d pending %d queued %d", dt, h.e.fixDropped, h.e.fixSeq, pending, queued);
        CHECK(maxErr < 0.03 && h.e.dragFused > 100 && h.e.tiltRefFused >= 8, "dt %g: hold %g drag %d anchor %d", dt, maxErr, h.e.dragFused, h.e.tiltRefFused);
    }
}

/* ---------------------------------------------------------------- impact (030345: a hop, a wrong v, the xy locked out) */

static void impactRun(float impactAcc, bool spike, double *tRec, double *vy, int *impacts)
{
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    prm.impactAcc = impactAcc;
    hov_t h;
    hovInit(&h, &prm);
    h.in.airborne = true;
    hovSettle(&h, 50);
    h.in.strict = h.in.strictZ = true;
    if (spike) {
        h.in.dVel[0] = (float)(15.0 * 0.004);           // |f| 9.8 -> 18: the hop's impact
        hovSteps(&h, 1);
        h.in.dVel[0] = 0.0f;
    }
    h.e.vel[1] = 0.5f;                                  // what the hop left: a wrong velocity
    const uint32_t us0 = h.us;
    *tRec = -1.0;
    for (int i = 0; i < 20 && *tRec < 0; i++) {
        hovSteps(&h, 6);
        const double t = (h.us - us0) * 1e-6;
        hovFix(&h, 0.0, 0.3, 1.0);                      // the vision, 0.3 m away and consistent
        if (fabsf(h.e.pos[1] - 0.3f) < 0.06f && fabsf(h.e.vel[1]) < 0.25f) {
            *tRec = t + (h.us - us0) * 1e-6 - t;
        }
    }
    *vy = h.e.vel[1];
    *impacts = h.e.impacts;
}

static void testImpact(void)
{
    double tOn, vOn, tOff, vOff, tNo, vNo;
    int nOn, nOff, nNo;
    impactRun(4.0f, true, &tOn, &vOn, &nOn);            // the detector on, the hop with its spike
    impactRun(1e6f, true, &tOff, &vOff, &nOff);         // no detector: the old behaviour
    impactRun(4.0f, false, &tNo, &vNo, &nNo);           // the detector on, no impact: the same vision stays refused
    printf("impact: 0.3 m / wrong v: recovered at %.2f s with the detector (%d impacts), %s without it, %s with no impact\n", tOn, nOn,
           tOff < 0 ? "not within 1.2 s" : "later", tNo < 0 ? "not (refused)" : "followed");
    CHECK(nOn == 1 && tOn > 0 && tOn < 0.5, "impact: recovered at %g s (impacts %d)", tOn, nOn);
    CHECK(tOff < 0 || tOff > tOn + 0.2, "without the detector it recovers at %g s", tOff);
    CHECK(nNo == 0 && (tNo < 0 || tNo > 0.5), "no impact, no opening: recovered at %g s (impacts %d)", tNo, nNo);
}

/* ---------------------------------------------------------------- the cost of a call (HIL: ARMING_DISABLED_LOAD) */

// Betaflight blocks arming with ARMING_DISABLED_LOAD when more than 1 % of the non-gyro task runs overrun the time the
// scheduler anticipated, and a cooperative task has ~60 us in a 125 us gyro cycle: the HIL runs (EKF task 199 Hz, vision fixes
// over CRSF) overran in 25 % of the EKF's calls. A call is the nominal step plus work items; lastCost is the cost model's total
// for it in Cortex-M4F instructions (POS_EKF_PRED_COST + the items it ran, see itemCost in pos_ekf_core.c; qemu/run_bench.sh
// measures the real counts). Bound: the nominal step plus POS_EKF_CALL_BUDGET, and never more than twice the average call.
typedef struct {
    const char *name;
    double dtMean, dtJit;       // the task's period and its jitter (fraction)
    double fixHz, fixAge;       // vision fixes: rate, age at arrival (s)
    int yawEvery;               // a heading in every n-th fix (0 none)
    int mode;                   // 0 hover, 1 armed on the floor, take-off, climb, 2 hover with refused fixes, an impact, a tilt reset
} costScn_t;

typedef struct { uint32_t maxCost, minCost; double avgCost; int calls, queued, completed, dropped, over; double holdErr; } costOut_t;

static void costRun(const costScn_t *c, costOut_t *o)
{
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    hov_t h;
    hovInit(&h, &prm);
    h.e.tiltInit = true;
    h.in.upValid = true;
    h.in.upBody[2] = 1.0f;
    rng_t rg = rngSeed(900 + (uint64_t)(c->dtMean * 1e4) + (uint64_t)(c->fixAge * 1e3) + (uint64_t)c->mode);
    memset(o, 0, sizeof(*o));
    o->minCost = UINT32_MAX;
    const double tEnd = 14.0;
    double t = 0.0, nextFix = 0.3, sum = 0.0;
    uint32_t us = 1000000;
    int nFix = 0;
    h.e.lastUs = us;
    while (t < tEnd) {
        const double dt = c->dtMean * (1.0 + c->dtJit * (2.0 * urand(&rg) - 1.0));
        t += dt;
        us += (uint32_t)lround(dt * 1e6);
        h.in.dt = (float)dt;
        h.in.nowUs = us;
        const double z = 1.0;
        // the accelerometer's integral: hover (a_z = 0) with a little noise; the climb of the take-off below
        double az = 0.0;
        if (c->mode == 1) {
            h.in.onGround = t < 4.0;
            h.in.airborne = t >= 4.0;
            h.in.strict = h.in.strictZ = t >= 5.0;
            h.in.zuptKeepBias = t >= 3.0 && t < 4.0;
            h.in.throttle = t < 1.0 ? 0.0f : 0.35f;
            az = t >= 3.5 && t < 4.5 ? 2.0 : 0.0;
        } else {
            h.in.onGround = false;
            h.in.airborne = true;
            h.in.strict = h.in.strictZ = true;
            h.in.throttle = 0.4f;
        }
        for (int i = 0; i < 3; i++) {
            h.in.dVel[i] = (float)(((i == 2 ? G0 + az : 0.0) + 0.15 * nrand(&rg)) * dt);
            h.in.dTheta[i] = (float)(0.01 * nrand(&rg) * dt);
        }
        if (c->mode == 2) {
            if (fabs(t - 7.0) < 0.5 * dt) {
                h.in.dVel[0] = (float)(18.0 * dt);              // an impact
            }
            // Betaflight's attitude 20 deg off for 0.2 s: the anchor's reset
            h.in.upBody[0] = t > 9.0 && t < 9.2 ? 0.34f : 0.0f;
            h.in.upBody[2] = t > 9.0 && t < 9.2 ? 0.94f : 1.0f;
        }
        posEkfPredict(&h.e, &h.in);
        if (t > 1.0) {
            const uint32_t k = h.e.lastCost;
            // the bound: the nominal step and the budget (in proportion to the period of a task slower than POS_EKF_REF_DT)
            const double sc = fmin(8.0, fmax(1.0, h.e.dtAvg / POS_EKF_REF_DT));
            const uint32_t bound = POS_EKF_PRED_COST + (uint32_t)(POS_EKF_CALL_BUDGET * sc);
            o->calls++;
            sum += k;
            o->maxCost = k > o->maxCost ? k : o->maxCost;
            o->minCost = k < o->minCost ? k : o->minCost;
            o->over += k > bound;
            if (t > 6.0 && c->mode != 1) {
                o->holdErr = fmax(o->holdErr, hypot(h.e.pos[0], h.e.pos[1]));
            }
        }
        if (t >= nextFix) {
            nextFix += 1.0 / c->fixHz;
            // a fix of the hover; in mode 2 the vision is 0.5 m off for 1 s (refused, then the re-anchor) from 11 s
            const bool wrong = c->mode == 2 && t > 11.0 && t < 12.0;
            const bool strangeZ = c->mode == 1 && t < 4.0;
            const float p[3] = { (float)(0.01 * nrand(&rg) + (wrong ? 0.5 : 0.0)), (float)(0.01 * nrand(&rg)),
                                 (float)(z + 0.01 * nrand(&rg) - (strangeZ ? 1.0 : 0.0)) };
            const bool yaw = c->yawEvery && (nFix % c->yawEvery) == 0;
            o->queued += posEkfFix(&h.e, p, yaw, (float)(0.01 * nrand(&rg)), us - (uint32_t)lround((c->fixAge + 0.004 * (urand(&rg) - 0.5)) * 1e6), 0.0f, us);
            nFix++;
        }
    }
    posEkfSyncCov(&h.e);
    o->avgCost = sum / o->calls;
    o->completed = h.e.fixSeq;
    o->dropped = h.e.fixDropped;
}

static void testCallCost(void)
{
    static const costScn_t scn[] = {
        { "1000 Hz (jitter 30%), VO 30 Hz + heading, fixes 0.03 s old", 0.001, 0.3, 30, 0.03, 1, 0 },
        { "1000 Hz (jitter 30%), VO 30 Hz + heading, fixes 0.24 s old", 0.001, 0.3, 30, 0.24, 1, 0 },
        { "1000 Hz (jitter 30%), VO 15 Hz, heading every 2nd, 0.17 s old", 0.001, 0.3, 15, 0.17, 2, 0 },
        { "1000 Hz, floor, take-off and climb, VO 30 Hz + heading, 0.17 s old", 0.001, 0.3, 30, 0.17, 1, 1 },
        { "1000 Hz, hover, impact, refused fixes and a tilt reset", 0.001, 0.3, 30, 0.08, 1, 2 },
        { "706 Hz (jitter 30%), VO 30 Hz + heading, fixes 0.17 s old", 0.001416, 0.3, 30, 0.17, 1, 0 },
        { "500 Hz (jitter 10%), VO 30 Hz + heading, fixes 0.12 s old", 0.002, 0.1, 30, 0.12, 1, 0 },
        { "250 Hz (jitter 10%), VO 30 Hz + heading, fixes 0.12 s old", 0.004, 0.1, 30, 0.12, 1, 0 },
        { "199 Hz (jitter 30%), VO 30 Hz + heading, fixes 0.17 s old", 0.00502, 0.3, 30, 0.17, 1, 0 },
    };
    uint32_t worst = 0;
    double worstRatio = 0.0;
    for (size_t i = 0; i < sizeof(scn) / sizeof(scn[0]); i++) {
        costOut_t o;
        costRun(&scn[i], &o);
        const double ratio = o.maxCost / o.avgCost;
        if (scn[i].dtMean <= POS_EKF_REF_DT) {
            worst = o.maxCost > worst ? o.maxCost : worst;
            worstRatio = ratio > worstRatio ? ratio : worstRatio;
        }
        printf("   %-66s: call cost max %5u avg %6.0f min %u instr (max/avg %.2f), %d of %d fixes completed, %d dropped, hold %.3f m\n",
               scn[i].name, o.maxCost, o.avgCost, o.minCost, ratio, o.completed, o.queued + o.dropped, o.dropped, o.holdErr);
        CHECK(o.over == 0, "%s: %d calls above the bound (max %u)", scn[i].name, o.over, o.maxCost);
        // the bound of a task at 800 Hz and faster: the nominal step and the budget, 1.8k modelled instructions (2.2k with the link,
        // the 3.7k of before); at 700 Hz (the rate the board achieves of 1 kHz) the budget is that of its period, 1.17 times
        CHECK(scn[i].dtMean > POS_EKF_REF_DT || o.maxCost <= POS_EKF_PRED_COST + POS_EKF_CALL_BUDGET, "%s: max %u at the default rate", scn[i].name, o.maxCost);
        CHECK(scn[i].dtMean > 0.00145 || o.maxCost <= POS_EKF_PRED_COST + POS_EKF_CALL_BUDGET * 1.32, "%s: max %u above 690 Hz", scn[i].name, o.maxCost);
        // (a task slower than the default rate gets its budget in proportion to its period: its calls are bigger, not
        // more even)
        CHECK(ratio <= 2.0 || scn[i].dtMean > 0.0025, "%s: the worst call is %.2f times the average", scn[i].name, ratio);
        CHECK(o.dropped <= (o.queued + o.dropped) / 100 && o.completed >= o.queued - 2,
              "%s: %d fixes completed of %d queued, %d dropped", scn[i].name, o.completed, o.queued, o.dropped);
        CHECK(o.holdErr < 0.06 || scn[i].mode != 0, "%s: hold error %g m", scn[i].name, o.holdErr);
    }
    printf("12 call cost: worst call %u instr at the default rate (bound %u), worst max/avg %.2f\n", worst, POS_EKF_PRED_COST + POS_EKF_CALL_BUDGET, worstRatio);
    CHECK(worst <= 1800 && POS_EKF_PRED_COST + POS_EKF_CALL_BUDGET <= 1800 && worstRatio <= 2.0, "the call bound grew: worst %u, bound %u, max/avg %.2f", worst, POS_EKF_PRED_COST + POS_EKF_CALL_BUDGET, worstRatio);
}

/* ---------------------------------------------------------------- main */

// later tests are added below
int main(void)
{
    testStatic();
    testStrapdown();
    testJacobian();
    testDelayed();
    testPolicy();
    testYaw();
    testGround();
    testDragGlitch();
    testZuptKeepBias();
    testFloorForbids();
    testLiftoff();
    testTiltAnchor();
    testLockout();
    testSlowTask();
    testImpact();
    testDrag();
    testNees();
    testHygiene();
    testCost();
    testCallCost();
    printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
