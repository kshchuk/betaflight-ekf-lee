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
    // A: the fixes arrive dSteps late, both at once
    cvSteps(&c, &A, &k, dSteps);
    const uint8_t m1 = posEkfFix(&A, z1, false, 0, tc1, 0.015f, A.lastUs);
    const float innov1[3] = { A.xy.lastInnov[0], A.xy.lastInnov[1], A.z.lastInnov[2] };
    const uint8_t m2 = posEkfFix(&A, z2, false, 0, tc2, 0.015f, A.lastUs);
    const float innov2[3] = { A.xy.lastInnov[0], A.xy.lastInnov[1], A.z.lastInnov[2] };
    // B: each at its capture time, then forward
    int kb = kB0;
    const uint8_t b1 = posEkfFix(&B, z1, false, 0, tc1, 0.015f, tc1);
    const float binnov1[3] = { B.xy.lastInnov[0], B.xy.lastInnov[1], B.z.lastInnov[2] };
    cvSteps(&c, &B, &kb, k2);
    const uint8_t b2 = posEkfFix(&B, z2, false, 0, tc2, 0.015f, B.lastUs);
    const float binnov2[3] = { B.xy.lastInnov[0], B.xy.lastInnov[1], B.z.lastInnov[2] };
    cvSteps(&c, &B, &kb, dSteps - k2);
    CHECK(m1 == 3 && m2 == 3 && b1 == 3 && b2 == 3, "delayed fixes fused %d %d %d %d", m1, m2, b1, b2);
    CHECK(A.lastUs == B.lastUs, "time mismatch");
    double dp, dv, dth, db, dP, i1 = 0, i2 = 0;
    compareStates(&A, &B, &dp, &dv, &dth, &db, &dP);
    for (int i = 0; i < 3; i++) {
        i1 = fmax(i1, fabs(innov1[i] - binnov1[i]));
        i2 = fmax(i2, fabs(innov2[i] - binnov2[i]));
    }
    printf("4 delayed %3d ms: |dp| %.2g m |dv| %.2g m/s |dtilt| %.2g rad |dbias| %.2g dP/P %.2g, innov1 %.2g innov2 (corrected past) %.2g m\n",
           (int)(dSteps * c.dt * 1000 + 0.5), dp, dv, dth, db, dP, i1, i2);
    // what is left: the D^3/6 [Rf]x R dbg term of the delayed Jacobian (sigma_bg 0.01: <= 0.3 mm at 250 ms) and the
    // second-order terms of the injected rotation
    CHECK(dp < 3e-4, "delayed p differs %g", dp);
    CHECK(dv < 3e-3, "delayed v differs %g", dv);
    CHECK(dth < 5e-4, "delayed attitude differs %g", dth);
    CHECK(db < 5e-4, "delayed bias differs %g", db);
    CHECK(dP < 3e-2, "delayed P differs %g", dP);
    CHECK(i1 < 1e-5 && i2 < 5e-4, "innovations differ %g %g", i1, i2);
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
    const double yawTrue = 0.3 + wz * k * dt;
    const uint32_t tc = A.lastUs;
    for (int i = 0; i < dSteps; i++) {
        in.nowUs = (uint32_t)lround(++k * dt * 1e6);
        posEkfPredict(&A, &in);
    }
    const float z[3] = { 0, 0, 0 };
    float zz[3] = { A.pos[0], A.pos[1], A.pos[2] };
    (void)z;
    // the position fix is left out of the comparison: a yaw-only fix has no position channel to carry it
    const uint8_t ma = posEkfFixMask(&A, zz, 0, true, (float)wrap(yawTrue), tc, 0.015f, A.lastUs);
    const uint8_t mb = posEkfFixMask(&B, zz, 0, true, (float)wrap(yawTrue), tc, 0.015f, tc);
    int kb = k - dSteps;
    for (int i = 0; i < dSteps; i++) {
        in.nowUs = (uint32_t)lround(++kb * dt * 1e6);
        posEkfPredict(&B, &in);
    }
    CHECK(ma == 4 && mb == 4, "yaw fixes fused %d %d", ma, mb);
    const double dpsi = fabs(wrap(posEkfYaw(&A) - posEkfYaw(&B)));
    const double dbg = fabs(A.bg[2] - B.bg[2]);
    const double dP = fabs(A.P[8][8] - B.P[8][8]) / B.P[8][8];
    printf("4 delayed heading %3d ms: |dpsi| %.2g rad |dbg_z| %.2g, bg_z %.5f (truth %.5f), dP/P %.2g\n",
           (int)(dSteps * dt * 1000 + 0.5), dpsi, dbg, A.bg[2], bgz, dP);
    CHECK(dpsi < 2e-4, "delayed heading differs %g", dpsi);
    CHECK(dbg < 1e-4, "delayed gyro bias differs %g", dbg);
    CHECK(dP < 1e-2, "delayed heading variance differs %g", dP);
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
}

static uint8_t hovFix(hov_t *h, double x, double y, double z)
{
    const float p[3] = { (float)x, (float)y, (float)z };
    return posEkfFix(&h->e, p, false, 0, h->us, 0, h->us);
}

// a quad at (0, 0, 1) settled by n fixes at 25 Hz
static void hovSettle(hov_t *h, int n)
{
    for (int i = 0; i < n; i++) {
        hovSteps(h, 10);
        hovFix(h, 0, 0, 1);
    }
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
    CHECK(fabsf(h.e.pos[0] - 1.0f) < 1e-4f && fabsf(h.e.pos[1] - 2.0f) < 1e-4f && fabsf(h.e.pos[2] - 3.0f) < 1e-4f,
          "first fix position %g %g %g", h.e.pos[0], h.e.pos[1], h.e.pos[2]);
    CHECK(fabsf(h.e.P[0][0] - 0.015f * 0.015f) < 1e-6f && h.e.P[0][1] == 0.0f && h.e.P[0][3] == 0.0f, "first fix P_pp %g", h.e.P[0][0]);
    CHECK(h.e.xy.fused == 1 && h.e.z.fused == 1, "first fix counters");

    // a 0.5 m outlier is refused (z is fused), the position stays
    hovInit(&h, &prm);
    hovSettle(&h, 40);
    CHECK(h.e.xy.fused == 40 && h.e.xy.rejected == 0, "settle fused %d rejected %d", h.e.xy.fused, h.e.xy.rejected);
    hovSteps(&h, 10);
    const uint8_t mo = hovFix(&h, 0.5, 0.0, 1.0);
    CHECK((mo & 1) == 0 && (mo & 2) == 2, "outlier mask %d", mo);
    CHECK(h.e.xy.rejected == 1 && h.e.xy.rejectRun == 1 && fabsf(h.e.pos[0]) < 0.01f, "outlier: rejected %d x %g", h.e.xy.rejected, h.e.pos[0]);

    // strict: 8 agreeing fixes 13 cm off are refused, the next re-anchors
    hovInit(&h, &prm);
    hovSettle(&h, 40);
    h.in.strict = h.in.strictZ = true;
    int fusedBefore = h.e.xy.fused, refused = 0;
    for (int i = 0; i < 8; i++) {
        hovSteps(&h, 10);
        refused += (hovFix(&h, 0.13, 0.0, 1.0) & 1) == 0;
    }
    CHECK(refused == 8 && h.e.xy.fused == fusedBefore && h.e.xy.rejectRun == 8, "strict run refused %d fused %d run %d", refused, h.e.xy.fused, h.e.xy.rejectRun);
    CHECK(fabsf(h.e.pos[0]) < 0.02f, "strict: the refused fixes moved the position to %g", h.e.pos[0]);
    hovSteps(&h, 10);
    const uint8_t ma = hovFix(&h, 0.13, 0.0, 1.0);
    CHECK((ma & 1) == 1 && fabsf(h.e.pos[0] - 0.13f) < 1e-3f && h.e.xy.rejectRun == 0, "strict re-anchor mask %d x %g", ma, h.e.pos[0]);

    // strict: 12 scattered fixes (+-13 cm) stay refused
    hovInit(&h, &prm);
    hovSettle(&h, 40);
    h.in.strict = h.in.strictZ = true;
    int fusedScat = 0;
    for (int i = 0; i < 12; i++) {
        hovSteps(&h, 10);
        fusedScat += hovFix(&h, (i & 1) ? -0.13 : 0.13, 0.0, 1.0) & 1;
    }
    CHECK(fusedScat == 0 && h.e.xy.rejectRun == 12 && fabsf(h.e.pos[0]) < 0.02f, "scattered run fused %d run %d x %g", fusedScat, h.e.xy.rejectRun, h.e.pos[0]);

    // not strict: 8 refused (1 m off), the next resets and frees the velocity and the bias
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
    CHECK(h.e.P[3][3] >= 0.25f - 1e-4f && h.e.P[9][9] >= 0.25f - 1e-4f && pvvBefore < 0.25f, "reset P_vv %g P_ba %g (before %g)", h.e.P[3][3], h.e.P[9][9], pvvBefore);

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
        CHECK(h.e.vel[0] == 0.0f && h.e.vel[1] == 0.0f && h.e.P[3][3] >= 0.25f - 1e-4f, "gap: velocity %g %g P_vv %g", h.e.vel[0], h.e.vel[1], h.e.P[3][3]);
        if (!strict) {
            CHECK((mg & 1) && fabsf(h.e.pos[0]) < 1e-3f && xBefore > 0.4f, "gap non-strict: the fix is taken (x %g -> %g, mask %d)", xBefore, h.e.pos[0], mg);
        } else {
            CHECK(h.e.xy.initialised, "gap strict: stays initialised");
        }
    }

    // strict clamps dv and dba of one fix
    float dvStrict = 0, dbaStrict = 0, dvLoose = 0, dbaLoose = 0;
    for (int strict = 0; strict < 2; strict++) {
        hovInit(&h, &prm);
        hovSettle(&h, 40);
        h.in.strict = strict;
        hovSteps(&h, 10);
        memset(h.e.P, 0, sizeof(h.e.P));
        for (int i = 0; i < 15; i++) {
            h.e.P[i][i] = 1e-4f;
        }
        h.e.P[0][0] = 4.0f; h.e.P[3][3] = 1.0f; h.e.P[0][3] = h.e.P[3][0] = 1.9f; h.e.P[9][9] = 1.0f; h.e.P[0][9] = h.e.P[9][0] = 0.5f;
        h.e.xy.lastFixCapUs = h.us - 600000;
        h.e.xy.lastRxUs = h.us - 50000;
        const float v0 = h.e.vel[0], b0 = h.e.ba[0];
        const uint8_t ms = hovFix(&h, 0.3, 0.0, 1.0);
        CHECK(ms & 1, "clamp case fixed? mask %d (strict %d)", ms, strict);
        if (strict) {
            dvStrict = h.e.vel[0] - v0; dbaStrict = h.e.ba[0] - b0;
        } else {
            dvLoose = h.e.vel[0] - v0; dbaLoose = h.e.ba[0] - b0;
        }
    }
    CHECK(fabsf(dvStrict) <= 0.1f + 1e-6f && fabsf(dvLoose) > 0.12f, "dv clamp: strict %g loose %g", dvStrict, dvLoose);
    CHECK(fabsf(dbaStrict) <= 0.02f + 1e-6f && fabsf(dbaLoose) > 0.03f, "dba clamp: strict %g loose %g", dbaStrict, dbaLoose);
    printf("5 policy: clamps dv %.3f (loose %.3f) dba %.4f (loose %.4f)\n", dvStrict, dvLoose, dbaStrict, dbaLoose);

    // a fix from before the history, or from the future, is stale
    hovInit(&h, &prm);
    hovSettle(&h, 10);
    const float pz[3] = { 0, 0, 1 };
    const uint8_t mst = posEkfFix(&h.e, pz, false, 0, h.us - 2000000, 0, h.us);
    const uint8_t mfu = posEkfFix(&h.e, pz, false, 0, h.us + 30000, 0, h.us);
    CHECK(mst == 0 && mfu == 0 && h.e.staleFixes == 2, "stale fixes mask %d %d count %d", mst, mfu, h.e.staleFixes);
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
    uint8_t m = posEkfFix(&h.e, p, true, 3.0f, h.us, 0, h.us);
    CHECK((m & 4) && fabs(wrap(posEkfYaw(&h.e) - 3.0)) < 1e-4, "first yaw fix: mask %d yaw %g", m, posEkfYaw(&h.e));
    CHECK(fabsf(h.e.P[8][8] - 0.05f * 0.05f) < 1e-5f && h.e.yawInit, "first yaw fix: P_thz %g", h.e.P[8][8]);
    // across +-pi: measured -3.1 is 0.183 rad ahead of 3.0 going through pi
    hovSteps(&h, 10);
    m = posEkfFix(&h.e, p, true, -3.1f, h.us, 0, h.us);
    const double expect = 3.0 + 0.5 * wrap(-3.1 - 3.0);
    CHECK((m & 4) && fabs(wrap(posEkfYaw(&h.e) - expect)) < 0.01, "wrap: mask %d yaw %g expected %g", m, posEkfYaw(&h.e), expect);
    // a jump beyond the gate is refused 8 times, then the heading resets
    const double target = wrap(posEkfYaw(&h.e) + 1.0);
    int refused = 0;
    for (int i = 0; i < 8; i++) {
        hovSteps(&h, 10);
        m = posEkfFix(&h.e, p, true, (float)target, h.us, 0, h.us);
        refused += (m & 4) == 0;
    }
    CHECK(refused == 8 && h.e.yawRejected == 8 && fabs(wrap(posEkfYaw(&h.e) - (target - 1.0))) < 0.05, "yaw jump: refused %d count %d yaw %g", refused, h.e.yawRejected, posEkfYaw(&h.e));
    hovSteps(&h, 10);
    m = posEkfFix(&h.e, p, true, (float)target, h.us, 0, h.us);
    CHECK((m & 4) && fabs(wrap(posEkfYaw(&h.e) - target)) < 1e-4 && h.e.yawRejectRun == 0, "yaw reset after 8 refusals: mask %d yaw %g target %g", m, posEkfYaw(&h.e), target);
    CHECK(fabsf(h.e.P[8][8] - 0.05f * 0.05f) < 1e-5f, "yaw reset: P_thz %g", h.e.P[8][8]);
    // a gap of more than twice fixTimeout resets as well
    hovSteps(&h, 400);
    m = posEkfFix(&h.e, p, true, (float)wrap(target + 0.4), h.us, 0, h.us);
    CHECK((m & 4) && fabs(wrap(posEkfYaw(&h.e) - (target + 0.4))) < 1e-4, "yaw after a gap: mask %d yaw %g", m, posEkfYaw(&h.e));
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
        posEkfPredict(&e, &in);
        const double psi0 = posEkfYaw(&e);
        const double bx = e.R[0][0], by = e.R[1][0], bz = e.R[2][0], n = bx * bx + by * by;
        const double hx = -bz * bx / n, hy = -bz * by / n;
        const double y = 0.004;
        const float pp[3] = { e.pos[0], e.pos[1], e.pos[2] };
        posEkfFixMask(&e, pp, 0, true, (float)(psi0 + y), e.lastUs, 0, e.lastUs);
        const double dpsi = wrap(posEkfYaw(&e) - psi0);
        const double var = 0.1 * 0.1 * (1 + hx * hx + hy * hy) + (double)e.P[8][8] * 0;
        const double Ry = 0.05 * 0.05;
        const double expectD = y * var / (var + Ry);
        const double expectZ = y * 0.01 / (0.01 + Ry);
        printf("8 yaw row on a tilted body (b_z %.2f): dpsi %.5f, with the tilt part %.5f, without %.5f\n", bz, dpsi, expectD, expectZ);
        CHECK(fabs(dpsi - expectD) < 0.02 * expectD && fabs(dpsi - expectZ) > 0.05 * expectZ, "tilted yaw row dpsi %g expected %g (e_z: %g)", dpsi, expectD, expectZ);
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
        CHECK(tilt < (variant == 0 ? 0.6 : (variant == 1 ? 0.25 : 1.5)), "ground tilt %g deg (variant %d)", tilt, variant);
        CHECK(bgErr < 0.0015, "ground gyro bias error %g (variant %d)", bgErr, variant);
        CHECK(fabs(obsX) < 0.03 && fabs(obsY) < 0.03, "ground: unseen accelerometer combination %g %g (variant %d)", obsX, obsY, variant);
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
    dragGlitchRun(false, 1.2f, 5.0f, 0.05f, off, &rOff);
    dragGlitchRun(true, 1.2f, 5.0f, 0.05f, on, &rOn);
    // the limits out of the way: only the consider-style update keeps the vertical channel safe
    dragGlitchRun(true, 0.0f, 50.0f, 0.0f, wide, &rWide);
    printf("drag glitch: no drag v_z %.3f z %.3f v_x %.3f | drag v_z %.3f z %.3f v_x %.3f (refused %d) | limits off v_z %.3f z %.3f ba_z %.3f (refused %d)\n",
           off[0], off[1], off[2], on[0], on[1], on[2], rOn, wide[0], wide[1], wide[3], rWide);
    CHECK(fabs(on[0] - off[0]) < 0.1 && fabs(on[1] - off[1]) < 0.05, "drag glitch moved the vertical channel: dv_z %g dz %g", on[0] - off[0], on[1] - off[1]);
    CHECK(rOn > 0, "the glitch should be refused by the innovation limit (%d)", rOn);
    CHECK(fabs(wide[0] - off[0]) < 0.1 && fabs(wide[1] - off[1]) < 0.05 && fabs(wide[3]) < 0.05,
          "drag glitch without the limits moved the vertical channel: dv_z %g dz %g ba_z %g", wide[0] - off[0], wide[1] - off[1], wide[3]);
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
    printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
