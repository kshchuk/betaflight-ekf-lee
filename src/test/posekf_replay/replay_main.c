/*
 * Offline replay of the flight controller's position/height estimators on a recorded event stream (IMU steps and
 * vision fixes on the FC clock), side by side:
 *   KF   the firmware's today: Betaflight's Mahony attitude, altLoopEstPredict/altLoopEstFuse per axis (x, y through
 *        posLoopCore as posLoopCoreInit sets it, z with altLoopParamsDefaults), posLoopCoreFix's gap/reset logic
 *   EKF  pos_ekf_core (posEkfInit/posEkfPredict/posEkfFix), when built with -DHAVE_EKF
 * plus a coast mode: at listed packets both estimators are copied and run on the IMU alone for H = 0.5, 1, 2, 4 s.
 *
 *   replay_main EVENTS.ev OUT.rec [--est kf,ekf] [--coast LIST.txt] [key=value ...]
 *
 * Keys: kfz.NAME (altLoopParams_t of the height KF), kfxy.NAME (altLoopParams_t of x, y after posLoopCoreInit),
 * kf.NAME (both), kfpos.NAME (posLoopParams_t, before posLoopCoreInit), ekf.NAME or bare NAME (posEkfParams_t),
 * drv.sub (micro-steps per IMU step, default 4), drv.ekfAir (1: the EKF's airborne = physically in the air, 0: the
 * FC's FLY/LAND), drv.ekfThr (1: the EKF gets the throttle lagged by drv.thrTau, default 0.04 s; 0: the raw one). Array values: a,b,c.
 * Events: see ev_t; records: see rec_t and replay.py (it lists the field indices).
 */

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "flight/alt_loop_core.h"
#include "flight/pos_loop_core.h"
#ifdef HAVE_EKF
#include "flight/pos_ekf_core.h"
#endif

enum { PK_F, PK_B, PK_U8, PK_U16, PK_U32, PK_I, PK_I16, PK_I8 };
typedef struct { const char *name; size_t off; int count; int kind; } paramEntry_t;
#include "params_table.h"

#define G ALT_LOOP_GRAVITY

/* ------------------------------------------------------------------ files */
enum { EV_IMU = 0, EV_FIX = 1 };
enum { F_ARMED = 1, F_FLOOR = 2, F_AIR = 4, F_PHYS = 8, F_PKEND = 16 };
typedef struct {
    uint8_t type, flags, hasYaw, nsub;     // IMU: flags; F_PKEND on the last sub-step of a packet
    uint32_t us, capUs;                    // IMU: step end; FIX: arrival (nowUs), capture
    double t;                              // IMU: step end (s); FIX: arrival (s)
    float dt;
    float a[3], b[3];                      // IMU: dTheta (rad), dVel (m/s) body FLU; FIX: a = pos
    float thr, yaw, sigma;                 // thr 0..1 (NaN: unknown, treated as 0 on the ground, hover guess in the air)
    float pad;
} ev_t;

enum { R_STEP = 1, R_FIX = 2, R_COAST = 3 };
typedef struct { int32_t type, tag; double t; float f[64]; } rec_t;

static FILE *outF;
static void emit(int type, int tag, double t, const float *f, int n)
{
    rec_t r;
    memset(&r, 0, sizeof(r));
    r.type = type;
    r.tag = tag;
    r.t = t;
    memcpy(r.f, f, (size_t)n * sizeof(float));
    fwrite(&r, sizeof(r), 1, outF);
}

/* ------------------------------------------------------------ parameters */
static bool applyParam(const paramEntry_t *tab, void *base, const char *key, const char *val)
{
    for (const paramEntry_t *e = tab; e->name; e++) {
        if (strcmp(e->name, key)) {
            continue;
        }
        char *s = strdup(val), *save = NULL;
        int n = 0;
        for (char *tok = strtok_r(s, ",", &save); tok && n < e->count; tok = strtok_r(NULL, ",", &save), n++) {
            const double v = atof(tok);
            char *p = (char *)base + e->off;
            switch (e->kind) {
            case PK_F: ((float *)p)[n] = (float)v; break;
            case PK_B: ((bool *)p)[n] = v != 0.0; break;
            case PK_U8: ((uint8_t *)p)[n] = (uint8_t)v; break;
            case PK_U16: ((uint16_t *)p)[n] = (uint16_t)v; break;
            case PK_U32: ((uint32_t *)p)[n] = (uint32_t)v; break;
            case PK_I: ((int *)p)[n] = (int)v; break;
            case PK_I16: ((int16_t *)p)[n] = (int16_t)v; break;
            default: ((int8_t *)p)[n] = (int8_t)v; break;
            }
        }
        free(s);
        return true;
    }
    return false;
}

typedef struct { char key[64], val[256]; } kv_t;
static kv_t kvs[256];
static int nkv;
static int drvSub = 4;
static int drvEkfAir = 1;
static int drvEkfThr = 1;
static float drvThrTau = 0.04f;

/* --------------------------------------------------------------- Mahony */
// Betaflight 4.5 src/main/flight/imu.c: imuMahonyAHRSupdate with imu_dcm_kp 2500 (0.25), imu_dcm_ki 0, no mag/GPS,
// imuCalcKpGain's arm/disarm gain schedule and imuIsAccelerometerHealthy (0.9..1.1 g). Run at the packets' 10 ms
// sub-steps (the attitude task's 100 Hz); the body frame is FLU as everywhere here.
#define DCM_KP 0.25f
typedef struct {
    float q[4], R[3][3];
    int arState;                // 0 armed, 1 restart, 2 quiet, 3 reset, 4 disarmed
    int64_t timeout;
    bool init;
} mahony_t;

static void mahonyR(mahony_t *m)
{
    const float w = m->q[0], x = m->q[1], y = m->q[2], z = m->q[3];
    const float xx = x * x, yy = y * y, zz = z * z, xy = x * y, xz = x * z, yz = y * z, wx = w * x, wy = w * y, wz = w * z;
    m->R[0][0] = 1.0f - 2.0f * yy - 2.0f * zz; m->R[0][1] = 2.0f * (xy - wz);          m->R[0][2] = 2.0f * (xz + wy);
    m->R[1][0] = 2.0f * (xy + wz);             m->R[1][1] = 1.0f - 2.0f * xx - 2.0f * zz; m->R[1][2] = 2.0f * (yz - wx);
    m->R[2][0] = 2.0f * (xz - wy);             m->R[2][1] = 2.0f * (yz + wx);          m->R[2][2] = 1.0f - 2.0f * xx - 2.0f * yy;
}

static void mahonyInitFromAcc(mahony_t *m, const float f[3])
{
    // roll/pitch from gravity, heading 0 (the vision yaw offset absorbs the heading)
    const float n = sqrtf(f[0] * f[0] + f[1] * f[1] + f[2] * f[2]);
    memset(m, 0, sizeof(*m));
    m->q[0] = 1.0f;
    if (n > 1.0f) {
        const float ax = f[0] / n, ay = f[1] / n, az = f[2] / n;
        const float roll = atan2f(ay, az), pitch = atan2f(-ax, sqrtf(ay * ay + az * az));
        const float cr = cosf(roll / 2), sr = sinf(roll / 2), cp = cosf(pitch / 2), sp = sinf(pitch / 2);
        m->q[0] = cr * cp; m->q[1] = sr * cp; m->q[2] = cr * sp; m->q[3] = -sr * sp;
    }
    m->arState = 4;
    m->init = true;
    mahonyR(m);
}

static float mahonyGain(mahony_t *m, int64_t nowUs, bool armed, bool useAcc, const float gyroDps[3])
{
    if (armed) {
        m->arState = 0;
        return DCM_KP;
    }
    if (fabsf(gyroDps[0]) > 15 || fabsf(gyroDps[1]) > 15 || fabsf(gyroDps[2]) > 15 || !useAcc) {
        m->arState = 1;
    }
    switch (m->arState) {
    default:
    case 0:
    case 1:
        m->timeout = nowUs + 250000;
        m->arState = 2;
        // fallthrough
    case 2:
        if (nowUs - m->timeout >= 0) {
            m->timeout = nowUs + 500000;
            m->arState = 3;
        }
        return DCM_KP;
    case 3:
        if (nowUs - m->timeout >= 0) {
            m->arState = 4;
        }
        return DCM_KP * 100.0f;
    case 4:
        return DCM_KP * 10.0f;
    }
}

static void mahonyUpdate(mahony_t *m, int64_t nowUs, float dt, const float w[3], const float f[3], bool armed)
{
    const float gDps[3] = { w[0] * 57.29578f, w[1] * 57.29578f, w[2] * 57.29578f };
    const float n2 = f[0] * f[0] + f[1] * f[1] + f[2] * f[2];
    const bool useAcc = n2 > 0.81f * G * G && n2 < 1.21f * G * G;
    const float kp = mahonyGain(m, nowUs, armed, useAcc, gDps);
    float ex = 0, ey = 0, ez = 0;
    if (useAcc && n2 > 0.01f) {
        const float r = 1.0f / sqrtf(n2);
        const float ax = f[0] * r, ay = f[1] * r, az = f[2] * r;
        ex += ay * m->R[2][2] - az * m->R[2][1];
        ey += az * m->R[2][0] - ax * m->R[2][2];
        ez += ax * m->R[2][1] - ay * m->R[2][0];
    }
    const float gx = (w[0] + kp * ex) * 0.5f * dt, gy = (w[1] + kp * ey) * 0.5f * dt, gz = (w[2] + kp * ez) * 0.5f * dt;
    const float qw = m->q[0], qx = m->q[1], qy = m->q[2], qz = m->q[3];
    m->q[0] += (-qx * gx - qy * gy - qz * gz);
    m->q[1] += (+qw * gx + qy * gz - qz * gy);
    m->q[2] += (+qw * gy - qx * gz + qz * gx);
    m->q[3] += (+qw * gz + qx * gy - qy * gx);
    const float rn = 1.0f / sqrtf(m->q[0] * m->q[0] + m->q[1] * m->q[1] + m->q[2] * m->q[2] + m->q[3] * m->q[3]);
    for (int i = 0; i < 4; i++) {
        m->q[i] *= rn;
    }
    mahonyR(m);
}

/* ------------------------------------------------------------ simulation */
typedef struct {
    mahony_t mh;
    posLoopCore_t kf;               // x, y (est[0], est[1]) and the yaw offset
    altLoopParams_t zP;
    altLoopEst_t z;                 // height
    float thrLag, thrLagE;
    float airTime;
    bool kfOn;
    uint8_t settleE;
#ifdef HAVE_EKF
    posEkf_t ekf;
    bool ekfOn;
    // fixes the EKF has queued (posEkfFix is asynchronous): their records wait for the result
    struct { float o[40]; double t; int tag; uint16_t expect; } pend[16];
    int npend;
    bool noEmit;
    int curTag;
#endif
} sim_t;

static uint32_t usOf(double t) { return (uint32_t)(uint64_t)llround(t * 1e6); }

static void simInit(sim_t *s, bool kfOn, bool ekfOn)
{
    memset(s, 0, sizeof(*s));
    s->kfOn = kfOn;
    posLoopParams_t pp;
    posLoopParamsDefaults(&pp);
    altLoopParamsDefaults(&s->zP);
    for (int i = 0; i < nkv; i++) {
        const char *k = kvs[i].key, *v = kvs[i].val;
        if (!strncmp(k, "kfpos.", 6)) {
            applyParam(posParams, &pp, k + 6, v);
        } else if (!strncmp(k, "kfz.", 4)) {
            applyParam(altParams, &s->zP, k + 4, v);
        } else if (!strncmp(k, "kf.", 3)) {
            applyParam(altParams, &s->zP, k + 3, v);
        }
    }
    posLoopCoreInit(&s->kf, &pp);
    for (int i = 0; i < nkv; i++) {
        const char *k = kvs[i].key, *v = kvs[i].val;
        if (!strncmp(k, "kfxy.", 5)) {
            applyParam(altParams, &s->kf.estP, k + 5, v);
        } else if (!strncmp(k, "kf.", 3)) {
            applyParam(altParams, &s->kf.estP, k + 3, v);
        }
    }
    altLoopEstInit(&s->z, &s->zP, 0.0f);
#ifdef HAVE_EKF
    s->ekfOn = ekfOn;
    posEkfParams_t ep;
    posEkfParamsDefaults(&ep);
    for (int i = 0; i < nkv; i++) {
        const char *k = kvs[i].key, *v = kvs[i].val;
        if (!strncmp(k, "ekf.", 4)) {
            if (!applyParam(ekfParams, &ep, k + 4, v)) {
                fprintf(stderr, "unknown EKF parameter %s\n", k + 4);
                exit(2);
            }
        } else if (!strchr(k, '.') && strncmp(k, "drv", 3)) {
            if (!applyParam(ekfParams, &ep, k, v)) {
                fprintf(stderr, "unknown parameter %s\n", k);
                exit(2);
            }
        }
    }
    posEkfInit(&s->ekf, &ep);
#else
    (void)ekfOn;
#endif
}

#ifdef HAVE_EKF
static void ekfFillFix(sim_t *s, float *o, uint8_t mask)
{
    o[20] = mask;
    o[21] = s->ekf.xy.lastInnov[0]; o[22] = s->ekf.xy.lastInnov[1]; o[23] = s->ekf.z.lastInnov[2];
    o[24] = s->ekf.xy.rejectRun; o[25] = s->ekf.z.rejectRun;
    o[26] = s->ekf.xy.fused; o[27] = s->ekf.xy.rejected; o[28] = s->ekf.z.fused; o[29] = s->ekf.z.rejected;
    o[30] = s->ekf.xy.lastNis; o[31] = s->ekf.z.lastNis;
    o[32] = s->ekf.yawFused; o[33] = s->ekf.yawRejected; o[34] = s->ekf.dragFused; o[35] = s->ekf.dragRejected;
}

// emit the records of the queued fixes that have completed
static void ekfCollect(sim_t *s)
{
    while (s->npend && (int16_t)(s->ekf.fixSeq - s->pend[0].expect) >= 0) {
        const uint8_t mask = s->ekf.lastFixFlags;
        if (mask & 1) {
            if (s->settleE < 255) {
                s->settleE++;
            }
        }
        if (!s->ekf.xy.initialised) {
            s->settleE = 0;
        }
        if (!s->noEmit) {
            ekfFillFix(s, s->pend[0].o, mask);
            emit(R_FIX, s->pend[0].tag, s->pend[0].t, s->pend[0].o, 40);
        }
        memmove(&s->pend[0], &s->pend[1], (size_t)(s->npend - 1) * sizeof(s->pend[0]));
        s->npend--;
    }
}
#endif

// one IMU micro-step: the packet's sub-step divided into drvSub parts, at the FC's control rate
static void simMicro(sim_t *s, const ev_t *e, double tEnd, float dt, const float dth[3], const float dv[3])
{
    const uint32_t nowUs = usOf(tEnd);
    const bool floorF = e->flags & F_FLOOR, air = e->flags & F_AIR;
#ifdef HAVE_EKF
    const bool phys = e->flags & F_PHYS;
#else
    (void)dth;
#endif
    const float thr = isfinite(e->thr) ? e->thr : 0.0f;
    // the motors' thrust: the first-order lag the vertical channel's accelerometer offset uses
    s->thrLag += (thr - s->thrLag) * dt / (s->zP.motorTau + dt);
    s->thrLagE += (thr - s->thrLagE) * dt / (drvThrTau + dt);
    s->airTime = air ? s->airTime + dt : 0.0f;
    const bool zStrict = air && s->airTime > 1.0f;
    float f[3] = { dv[0] / dt, dv[1] / dt, dv[2] / dt };
    if (s->kfOn) {
        const float (*R)[3] = s->mh.R;
        const float accUp = R[2][0] * f[0] + R[2][1] * f[1] + R[2][2] * f[2] - G;
        const float aE0 = R[0][0] * f[0] + R[0][1] * f[1] + R[0][2] * f[2];
        const float aE1 = R[1][0] * f[0] + R[1][1] * f[1] + R[1][2] * f[2];
        const float co = cosf(s->kf.yawOffset), so = sinf(s->kf.yawOffset);
        altLoopEstPredict(&s->z, &s->zP, accUp, s->thrLag, dt, nowUs);
        altLoopEstPredict(&s->kf.est[0], &s->kf.estP, co * aE0 - so * aE1, 0.0f, dt, nowUs);
        altLoopEstPredict(&s->kf.est[1], &s->kf.estP, so * aE0 + co * aE1, 0.0f, dt, nowUs);
        s->kf.yawHist[s->kf.est[0].head] = atan2f(R[1][0], R[0][0]);
        s->z.strict = zStrict;
        for (int i = 0; i < 2; i++) {
            s->kf.est[i].strict = !floorF && zStrict && s->kf.settle[i] >= s->kf.p.settleFixes;
        }
        if (floorF) {
            altLoopEstZeroVelocity(&s->z, &s->zP);
            altLoopEstZeroVelocity(&s->kf.est[0], &s->kf.estP);
            altLoopEstZeroVelocity(&s->kf.est[1], &s->kf.estP);
        }
    }
#ifdef HAVE_EKF
    if (s->ekfOn) {
        posEkfInput_t in;
        memset(&in, 0, sizeof(in));
        in.dt = dt;
        in.nowUs = nowUs;
        for (int i = 0; i < 3; i++) {
            in.dTheta[i] = dth[i];
            in.dVel[i] = dv[i];
        }
        in.throttle = drvEkfThr ? s->thrLagE : thr;
        in.onGround = floorF;
        in.airborne = drvEkfAir ? (air || phys) : air;
        in.upValid = true;                  // Betaflight's earth-up in body FLU: the Mahony's rMat row 2
        for (int i = 0; i < 3; i++) {
            in.upBody[i] = s->mh.R[2][i];
        }
        in.strictZ = zStrict;
        in.strict = zStrict && s->settleE >= 4;
        posEkfPredict(&s->ekf, &in);
        ekfCollect(s);
    }
#endif
}

static void simStep(sim_t *s, const ev_t *e)
{
    // e: one IMU sub-step (10 ms): attitude first, then drvSub micro-steps
    const float w[3] = { e->a[0] / e->dt, e->a[1] / e->dt, e->a[2] / e->dt };
    const float f[3] = { e->b[0] / e->dt, e->b[1] / e->dt, e->b[2] / e->dt };
    if (!s->mh.init) {
        mahonyInitFromAcc(&s->mh, f);
    }
    mahonyUpdate(&s->mh, (int64_t)e->us, e->dt, w, f, e->flags & F_ARMED);
    const float dt = e->dt / (float)drvSub;
    float dth[3], dv[3];
    for (int i = 0; i < 3; i++) {
        dth[i] = e->a[i] / (float)drvSub;
        dv[i] = e->b[i] / (float)drvSub;
    }
    for (int m = 0; m < drvSub; m++) {
        simMicro(s, e, e->t - (double)e->dt + (double)(m + 1) * (double)dt, dt, dth, dv);
    }
}

static int simFix(sim_t *s, const ev_t *e, float *o)
{
    const uint32_t nowUs = e->us, capUs = e->capUs;
    const float pos[3] = { e->a[0], e->a[1], e->a[2] };
    memset(o, 0, 40 * sizeof(float));
    o[0] = pos[0]; o[1] = pos[1]; o[2] = pos[2]; o[3] = e->yaw; o[4] = e->sigma;
    o[5] = (float)((int32_t)(nowUs - capUs) * 1e-6);
    if (s->kfOn) {
        const uint16_t fx0 = s->kf.est[0].fused, fz0 = s->z.fused, fy0 = s->kf.yawFused;
        posLoopCoreFix(&s->kf, NULL, pos, e->hasYaw, e->yaw, capUs, e->sigma, nowUs);
        altLoopEstFuse(&s->z, &s->zP, pos[2], capUs, e->sigma, nowUs);
        o[6] = s->kf.est[0].fused != fx0;
        o[7] = s->z.fused != fz0;
        o[8] = s->kf.yawFused != fy0;
        o[9] = s->kf.est[0].lastInnov; o[10] = s->kf.est[1].lastInnov; o[11] = s->z.lastInnov;
        o[12] = s->kf.est[0].rejectRun; o[13] = s->z.rejectRun;
        o[14] = s->kf.est[0].fused; o[15] = s->kf.est[0].rejected; o[16] = s->z.fused; o[17] = s->z.rejected;
    }
#ifdef HAVE_EKF
    if (s->ekfOn) {
        const int32_t gapUs = (int32_t)(s->ekf.p.fixTimeout * 1e6f);
        if (s->ekf.xy.initialised && (int32_t)(nowUs - s->ekf.xy.lastRxUs) > gapUs) {
            s->settleE = 0;
        }
        if (s->npend < 16 && posEkfFix(&s->ekf, pos, e->hasYaw, e->yaw, capUs, e->sigma, nowUs)) {
            const int i = s->npend++;
            memcpy(s->pend[i].o, o, 40 * sizeof(float));
            s->pend[i].t = e->t;
            s->pend[i].tag = s->curTag;
            s->pend[i].expect = (uint16_t)(s->ekf.fixSeq + posEkfFixPending(&s->ekf));
            return -1;                  // the record is emitted when the fix completes (ekfCollect)
        }
        o[20] = 0;
    }
#endif
    return 40;
}

static int simState(const sim_t *s, float *o)
{
    memset(o, 0, 64 * sizeof(float));
    if (s->kfOn) {
        o[0] = s->kf.est[0].x[0]; o[1] = s->kf.est[1].x[0]; o[2] = s->z.x[0];
        o[3] = s->kf.est[0].x[1]; o[4] = s->kf.est[1].x[1]; o[5] = s->z.x[1];
        o[6] = s->kf.est[0].x[2]; o[7] = s->kf.est[1].x[2]; o[8] = s->z.x[2];
        o[9] = s->kf.yawOffset;
        o[10] = atan2f(s->mh.R[1][0], s->mh.R[0][0]);
        for (int i = 0; i < 9; i++) {
            o[11 + i] = s->mh.R[i / 3][i % 3];
        }
        o[20] = s->z.strict;
        o[21] = s->kf.settle[0];
        o[22] = sqrtf(s->z.P[0][0]); o[23] = sqrtf(s->kf.est[0].P[0][0]);
        o[24] = sqrtf(s->z.P[1][1]); o[25] = sqrtf(s->kf.est[0].P[1][1]);
        o[26] = s->kf.est[0].initialised; o[27] = s->z.initialised;
    }
#ifdef HAVE_EKF
    if (s->ekfOn) {
        for (int i = 0; i < 3; i++) {
            o[30 + i] = s->ekf.pos[i];
            o[33 + i] = s->ekf.vel[i];
            o[40 + i] = s->ekf.ba[i];
            o[43 + i] = s->ekf.bg[i];
        }
        for (int i = 0; i < 4; i++) {
            o[36 + i] = s->ekf.q[i];
        }
        o[46] = posEkfYaw(&s->ekf);
        o[47] = sqrtf(s->ekf.P[0][0]); o[48] = sqrtf(s->ekf.P[2][2]);
        o[49] = sqrtf(s->ekf.P[3][3]); o[50] = sqrtf(s->ekf.P[5][5]);
        o[51] = s->settleE;
        o[56] = s->ekf.dragInnov[0]; o[57] = s->ekf.dragInnov[1]; o[58] = s->ekf.dragFused; o[59] = s->ekf.dragRejected;
        o[60] = s->ekf.yawRejected; o[61] = sqrtf(s->ekf.P[8][8]); o[62] = sqrtf(s->ekf.P[6][6]); o[63] = s->ekf.dragNis;
    }
#endif
    o[52] = s->thrLag;
    o[53] = s->airTime;
    o[55] = s->thrLagE;
    return 64;
}

/* ----------------------------------------------------------------- main */
static const float HS[4] = { 0.5f, 1.0f, 2.0f, 4.0f };

static void coast(const sim_t *s0, const ev_t *evs, size_t n, size_t from, int tag)
{
    sim_t *s = malloc(sizeof(*s));
    memcpy(s, s0, sizeof(*s));
#ifdef HAVE_EKF
    s->noEmit = true;
#endif
    const double tStart = evs[from - 1].t;
    int next = 0;
    float st[64], o[64];
    simState(s0, st);
    for (size_t i = from; i < n && next < 4; i++) {
        if (evs[i].type != EV_IMU) {
            continue;                       // no fixes in a dropout
        }
        simStep(s, &evs[i]);
        const double tc = evs[i].t - tStart;
        while (next < 4 && tc >= HS[next] - 1e-9) {
            simState(s, o);
            float rec[40];
            memset(rec, 0, sizeof(rec));
            rec[0] = HS[next];
            rec[1] = (float)tc;
            for (int k = 0; k < 6; k++) {
                rec[2 + k] = o[k];           // KF p, v
                rec[8 + k] = o[30 + k];      // EKF p, v
                rec[14 + k] = st[k];         // KF start
                rec[20 + k] = st[30 + k];    // EKF start
            }
            emit(R_COAST, tag, evs[i].t, rec, 40);
            next++;
        }
    }
    free(s);
}

int main(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "usage: %s EVENTS.ev OUT.rec [--est kf,ekf] [--coast LIST.txt] [key=value ...]\n", argv[0]);
        return 2;
    }
    bool kfOn = true, ekfOn = false;
    const char *coastFile = NULL;
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "--est") && i + 1 < argc) {
            const char *l = argv[++i];
            kfOn = strstr(l, "kf") != NULL;
            ekfOn = strstr(l, "ekf") != NULL;
        } else if (!strcmp(argv[i], "--coast") && i + 1 < argc) {
            coastFile = argv[++i];
        } else if (strchr(argv[i], '=') && nkv < 256) {
            char *eq = strchr(argv[i], '=');
            snprintf(kvs[nkv].key, sizeof(kvs[nkv].key), "%.*s", (int)(eq - argv[i]), argv[i]);
            snprintf(kvs[nkv].val, sizeof(kvs[nkv].val), "%s", eq + 1);
            if (!strcmp(kvs[nkv].key, "drv.sub")) {
                drvSub = atoi(eq + 1);
            } else if (!strcmp(kvs[nkv].key, "drv.ekfAir")) {
                drvEkfAir = atoi(eq + 1);
            } else if (!strcmp(kvs[nkv].key, "drv.ekfThr")) {
                drvEkfThr = atoi(eq + 1);
            } else if (!strcmp(kvs[nkv].key, "drv.thrTau")) {
                drvThrTau = (float)atof(eq + 1);
            }
            nkv++;
        } else {
            fprintf(stderr, "bad argument %s\n", argv[i]);
            return 2;
        }
    }
#ifndef HAVE_EKF
    if (ekfOn) {
        fprintf(stderr, "built without the EKF core\n");
        return 3;
    }
#endif
    FILE *in = fopen(argv[1], "rb");
    if (!in) {
        perror(argv[1]);
        return 1;
    }
    fseek(in, 0, SEEK_END);
    const long sz = ftell(in);
    fseek(in, 0, SEEK_SET);
    const size_t n = (size_t)sz / sizeof(ev_t);
    ev_t *evs = malloc(n * sizeof(ev_t));
    if (fread(evs, sizeof(ev_t), n, in) != n) {
        return 1;
    }
    fclose(in);
    outF = fopen(argv[2], "wb");
    if (!outF) {
        perror(argv[2]);
        return 1;
    }
    // coast list: "tag packetIndex" per line, sorted by packet index
    long *cTag = NULL, *cPk = NULL;
    size_t nc = 0, ic = 0;
    if (coastFile) {
        FILE *cf = fopen(coastFile, "r");
        long a, b;
        while (cf && fscanf(cf, "%ld %ld", &a, &b) == 2) {
            cTag = realloc(cTag, (nc + 1) * sizeof(long));
            cPk = realloc(cPk, (nc + 1) * sizeof(long));
            cTag[nc] = a;
            cPk[nc++] = b;
        }
        if (cf) {
            fclose(cf);
        }
    }
    sim_t *s = malloc(sizeof(*s));
    simInit(s, kfOn, ekfOn);
    long pk = 0;
    float o[64];
    for (size_t i = 0; i < n; i++) {
        const ev_t *e = &evs[i];
        if (e->type == EV_IMU) {
            simStep(s, e);
            if (e->flags & F_PKEND) {
                const int k = simState(s, o);
                o[54] = (float)(e->flags & 15);
                emit(R_STEP, (int)pk, e->t, o, k);
                while (ic < nc && cPk[ic] == pk) {
                    coast(s, evs, n, i + 1, (int)cTag[ic]);
                    ic++;
                }
                pk++;
            }
        } else {
            s->curTag = (int)pk;
            const int k = simFix(s, e, o);
            if (k > 0) {
                emit(R_FIX, (int)pk, e->t, o, k);
            }
        }
    }
    fclose(outF);
    return 0;
}
