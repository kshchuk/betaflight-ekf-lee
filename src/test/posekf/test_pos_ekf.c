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
    rng_t rg = rngSeed(3);
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    quiet(&prm);
    double worst = 0, worstSkew = 0;
    for (int trial = 0; trial < 12; trial++) {
        const double dt = 0.002 + 0.004 * urand(&rg);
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

        // finite differences of the double reference
        double Ffd[15][15];
        const double h = 1e-5;
        for (int i = 0; i < 15; i++) {
            dstate_t sp = s, sm = s, nom = s;
            double d[15] = { 0 };
            d[i] = h;
            injectD(&sp, d);
            d[i] = -h;
            injectD(&sm, d);
            refStep(&sp, dth, dvel, dt, thr, &prm);
            refStep(&sm, dth, dvel, dt, thr, &prm);
            refStep(&nom, dth, dvel, dt, thr, &prm);
            double ep[15], em[15];
            errD(&sp, &nom, ep);
            errD(&sm, &nom, em);
            for (int j = 0; j < 15; j++) {
                Ffd[j][i] = (ep[j] - em[j]) / (2 * h);
            }
        }

        // the core's F: P = s e_i e_i' gives s F_ji in P'[i][j]; also the nominal step against the reference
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
            posEkfInput_t in = makeIn(dt, 4000);
            for (int k = 0; k < 3; k++) {
                in.dTheta[k] = (float)dth[k];
                in.dVel[k] = (float)dvel[k];
            }
            in.throttle = (float)thr;
            posEkfPredict(&e, &in);
            for (int j = 0; j < 15; j++) {
                if (j == i) {
                    continue;
                }
                const double Fc = e.P[i][j] / sc;
                const double d = fabs(Fc - Ffd[j][i]);
                const int blkj = j / 3, blki = i / 3;
                if (blkj == 1 && blki == 4) {
                    if (d > worstSkew) worstSkew = d;      // dv <- dbg: the 0.5 dt^2 R [f]x term the model drops
                } else if (d > worst) {
                    worst = d;
                }
                CHECK(d < 3e-4, "F[%d][%d] core %.6g fd %.6g (dt %g)", j, i, Fc, Ffd[j][i], dt);
            }
            if (i == 0) {
                dstate_t n = s;
                refStep(&n, dth, dvel, dt, thr, &prm);
                double dp = 0, dv = 0;
                for (int k = 0; k < 3; k++) {
                    dp = fmax(dp, fabs(e.pos[k] - n.p[k]));
                    dv = fmax(dv, fabs(e.vel[k] - n.v[k]));
                }
                CHECK(dp < 2e-6 && dv < 2e-5, "nominal step differs from the reference: p %g v %g", dp, dv);
            }
        }
    }
    printf("3 Jacobian: max |F_core - F_fd| %.2g (dv<-dbg %.2g, the dropped 0.5 dt^2 R[f]x term)\n", worst, worstSkew);
}

/* ---------------------------------------------------------------- main */

// later tests are added below
int main(void)
{
    testStatic();
    testStrapdown();
    testJacobian();
    printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
