/*
 * Host tests of the on-board position loop (USE_POS_LOOP): make -C src/test/posloop
 *
 * - FDCL oracle: fdcl_vectors.h, generated from FDCL's own C++ position_control() (gen/, MIT, see the header): the
 *   same inputs give the same F, f, Rc, integral and e_R.
 * - The ANGLE-mode conversion against Betaflight's Euler extraction (imu.c), the tilt and force limits, the RATE path's
 *   signs, the decoupled yaw at 180 deg.
 * - A closed loop on the host: rigid body with a first-order rate loop, thrust lag, the accelerometer, vision fixes
 *   100 ms late with noise, a yaw offset between Betaflight's and the vision frame; the vertical channel (alt_loop_core)
 *   runs as on board. Hold, a 0.5 m step, a 180 deg yaw turn, vision and host loss, for RATE and ANGLE.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "flight/pos_loop_core.h"

#include "fdcl_vectors.h"

static int checks, failures;

#define CHECK(cond, ...) do { checks++; if (!(cond)) { failures++; printf("FAIL %s:%d: ", __FILE__, __LINE__); \
    printf(__VA_ARGS__); printf("\n"); } } while (0)

static float urand(unsigned *s) { *s = *s * 1103515245u + 12345u; return ((*s >> 8) & 0xffffff) / 16777216.0f; }
static float nrand(unsigned *s) { float a = 0; for (int i = 0; i < 12; i++) { a += urand(s); } return a - 6.0f; }

/* ---------------------------------------------------------------- oracle */

static void testOracle(void)
{
    double maxErr[6] = { 0 };   // F, f, Rc, eI, eR, eR(own Rc)
    for (int s = 0; s < fdclNumSeqs; s++) {
        const fdclSeq_t *q = &fdclSeqs[s];
        posLoopGains_t k;
        memset(&k, 0, sizeof(k));
        k.m = q->m;
        k.g = q->g;
        for (int i = 0; i < 3; i++) {
            k.kx[i] = q->kx[i];
            k.kv[i] = q->kv[i];
            k.ki[i] = q->ki;
            k.iSat[i] = q->isat;
        }
        k.c1 = q->c1;
        posLoopInteg_t I;
        memset(&I, 0, sizeof(I));
        for (int n = 0; n < q->nsteps; n++) {
            const fdclStep_t *t = &fdclSteps[q->first + n];
            float x[3], v[3], xd[3], vd[3], ad[3], b1d[3], R[3][3];
            for (int i = 0; i < 3; i++) {
                x[i] = t->x[i]; v[i] = t->v[i]; xd[i] = t->xd[i]; vd[i] = t->vd[i]; ad[i] = t->ad[i];
                b1d[i] = t->b1d[i];
                for (int j = 0; j < 3; j++) {
                    R[i][j] = t->R[i][j];
                }
            }
            posLoopLeeOut_t o;
            posLoopLee(&k, x, v, xd, vd, ad, b1d, R, q->dt, &I, &o);
            // float32 against double: errors relative to the force's size (the feedback terms can dwarf m g)
            const double Fn = sqrt(t->F[0] * t->F[0] + t->F[1] * t->F[1] + t->F[2] * t->F[2]);
            const double scale = Fn > q->m * q->g ? Fn : q->m * q->g;
            double e;
            for (int i = 0; i < 3; i++) {
                e = fabs(o.F[i] - t->F[i]) / scale; if (e > maxErr[0]) maxErr[0] = e;
                e = fabs(I.e[i] - t->eI[i]); if (e > maxErr[3]) maxErr[3] = e;
                for (int j = 0; j < 3; j++) {
                    e = fabs(o.Rc[i][j] - t->Rc[i][j]); if (e > maxErr[2]) maxErr[2] = e;
                }
            }
            e = fabs(o.f - t->f) / scale; if (e > maxErr[1]) maxErr[1] = e;
            float Rc[3][3], eR[3], eR2[3];
            for (int i = 0; i < 3; i++) {
                for (int j = 0; j < 3; j++) {
                    Rc[i][j] = t->Rc[i][j];
                }
            }
            posLoopAttError(Rc, R, eR);
            posLoopAttError(o.Rc, R, eR2);
            for (int i = 0; i < 3; i++) {
                e = fabs(eR[i] - t->eR[i]); if (e > maxErr[4]) maxErr[4] = e;
                e = fabs(eR2[i] - t->eR[i]); if (e > maxErr[5]) maxErr[5] = e;
            }
        }
    }
    printf("FDCL oracle, %d sequences, %d steps: max error F %.2e (of max(|F|, m g)), f %.2e, Rc %.2e, eI %.2e, "
           "eR %.2e (oracle Rc) %.2e (own Rc)\n", fdclNumSeqs, fdclNumSteps, maxErr[0], maxErr[1], maxErr[2],
           maxErr[3], maxErr[4], maxErr[5]);
    CHECK(maxErr[0] < 2e-6, "F %.3g", maxErr[0]);
    CHECK(maxErr[1] < 2e-6, "f %.3g", maxErr[1]);
    CHECK(maxErr[2] < 1e-5, "Rc %.3g", maxErr[2]);
    CHECK(maxErr[3] < 2e-6, "eI %.3g", maxErr[3]);
    CHECK(maxErr[4] < 2e-6, "eR %.3g", maxErr[4]);
    CHECK(maxErr[5] < 5e-6, "eR own %.3g", maxErr[5]);
}

/* ------------------------------------------------------------ rotations */

static void rotZYX(float yaw, float pitch, float roll, float R[3][3])
{
    const float cy = cosf(yaw), sy = sinf(yaw), cp = cosf(pitch), sp = sinf(pitch), cr = cosf(roll), sr = sinf(roll);
    // Rz(yaw) Ry(pitch) Rx(roll), FLU: positive pitch is nose down
    R[0][0] = cy * cp; R[0][1] = cy * sp * sr - sy * cr; R[0][2] = cy * sp * cr + sy * sr;
    R[1][0] = sy * cp; R[1][1] = sy * sp * sr + cy * cr; R[1][2] = sy * sp * cr - cy * sr;
    R[2][0] = -sp;     R[2][1] = cp * sr;                R[2][2] = cp * cr;
}

static void testAngles(void)
{
    unsigned seed = 7;
    float worst = 0, worstBf = 0;
    for (int n = 0; n < 2000; n++) {
        const float tilt = urand(&seed) * 45.0f * 0.0174533f, dir = urand(&seed) * 6.2831853f;
        const float yaw = (urand(&seed) - 0.5f) * 6.2831853f;
        const float b3c[3] = { sinf(tilt) * cosf(dir), sinf(tilt) * sinf(dir), cosf(tilt) };
        float roll, pitch, R[3][3];
        posLoopTiltAngles(b3c, yaw, &roll, &pitch);
        rotZYX(yaw, pitch, roll, R);
        for (int i = 0; i < 3; i++) {
            const float e = fabsf(R[i][2] - b3c[i]);
            worst = e > worst ? e : worst;
        }
        // Betaflight's imuUpdateEulerAngles: roll = atan2(R21, R22), pitch = pi/2 - acos(-R20), heading = -atan2(R10, R00)
        const float rollBf = atan2f(R[2][1], R[2][2]);
        const float pitchBf = 1.5707963f - acosf(-R[2][0]);
        const float headBf = -atan2f(R[1][0], R[0][0]);
        float e = fabsf(rollBf - roll) + fabsf(pitchBf - pitch) + fabsf(posLoopWrapPi(headBf + yaw));
        worstBf = e > worstBf ? e : worstBf;
    }
    printf("ANGLE conversion: R(yaw, pitch, roll) e3 vs b3c max %.2e, Betaflight Euler extraction max %.2e rad\n",
           worst, worstBf);
    CHECK(worst < 1e-5f, "b3c %.3g", worst);
    CHECK(worstBf < 2e-3f, "bf %.3g", worstBf);
    // signs: forward thrust is nose down (pitch > 0), leftward thrust is left side down (roll < 0)
    float roll, pitch;
    const float fwd[3] = { 0.2f, 0.0f, 0.98f }, left[3] = { 0.0f, 0.2f, 0.98f };
    posLoopTiltAngles(fwd, 0.0f, &roll, &pitch);
    CHECK(pitch > 0.15f && fabsf(roll) < 1e-6f, "forward: roll %f pitch %f", roll, pitch);
    posLoopTiltAngles(left, 0.0f, &roll, &pitch);
    CHECK(roll < -0.15f && fabsf(pitch) < 1e-6f, "left: roll %f pitch %f", roll, pitch);
    posLoopTiltAngles(left, 1.5707963f, &roll, &pitch);     // facing +y, +y thrust is forward
    CHECK(pitch > 0.15f && fabsf(roll) < 1e-5f, "left at 90: roll %f pitch %f", roll, pitch);
}

static void testLimits(void)
{
    posLoopParams_t p;
    posLoopParamsDefaults(&p);
    posLoopInteg_t I;
    memset(&I, 0, sizeof(I));
    posLoopLeeOut_t o;
    float R[3][3];
    rotZYX(0, 0, 0, R);
    const float x[3] = { 3.0f, 0, 0 }, z3[3] = { 0, 0, 0 }, b1d[3] = { 1, 0, 0 };
    posLoopLee(&p.k, x, z3, z3, z3, z3, b1d, R, 0.002f, &I, &o);
    const float tilt = atan2f(sqrtf(o.F[0] * o.F[0] + o.F[1] * o.F[1]), o.F[2]);
    CHECK(o.limited && fabsf(tilt - p.k.tiltMax) < 1e-4f && o.F[0] < 0, "tilt %f", tilt);
    CHECK(fabsf(o.F[2] - p.k.g) < 0.05f, "vertical kept %f", o.F[2]);
    const float xz[3] = { 0, 0, -3.0f };
    posLoopLee(&p.k, xz, z3, z3, z3, z3, b1d, R, 0.002f, &I, &o);
    CHECK(fabsf(o.F[2] - p.k.fzMax) < 1e-4f, "fz max %f", o.F[2]);
    // fence and speed limit
    p.fence[0] = -1; p.fence[1] = 1; p.fence[2] = -2; p.fence[3] = 2; p.fence[4] = 1.5f;
    posLoopSetpoint_t sp = { { 3, -3, 2 }, { 2, 0, 0 }, { 1, 1, 0 }, 0, 0 };
    uint8_t f = 0;
    posLoopLimitSetpoint(&p, &sp, &f);
    CHECK(sp.p[0] == 1 && sp.p[1] == -2 && sp.p[2] == 1.5f && sp.v[0] == 0 && (f & POS_FLAG_FENCE), "fence");
    posLoopSetpoint_t sp2 = { { 0, 0, 1 }, { 3, 4, 0 }, { 0, 0, 0 }, 0, 0 };
    posLoopLimitSetpoint(&p, &sp2, &f);
    CHECK(fabsf(sqrtf(sp2.v[0] * sp2.v[0] + sp2.v[1] * sp2.v[1]) - p.vMax) < 1e-5f, "speed");
}

static void testRateSigns(void)
{
    // body tilted 20 deg nose down at yaw 2 rad, wanted level: the rate must pitch the nose up (negative body y rate)
    float R[3][3], Rc[3][3], eR[3];
    rotZYX(2.0f, 0.35f, 0.0f, R);
    const float b3c[3] = { 0, 0, 1 };
    const float b1[3] = { R[0][0], R[1][0], R[2][0] };
    posLoopRc(b3c, b1, Rc);
    posLoopAttError(Rc, R, eR);
    CHECK(-eR[1] < -0.3f && fabsf(eR[0]) < 1e-5f && fabsf(eR[2]) < 1e-5f, "eR %f %f %f", eR[0], eR[1], eR[2]);
    // a 180 deg heading error does not tilt: the heading-matched Rc keeps roll/pitch errors zero
    rotZYX(3.0f, 0.1f, -0.05f, R);
    float Rd[3][3], eRfull[3];
    const float b1d[3] = { cosf(0.0f), sinf(0.0f), 0 };
    const float b3c2[3] = { R[0][2], R[1][2], R[2][2] };    // thrust direction already right
    posLoopRc(b3c2, b1d, Rd);
    posLoopAttError(Rd, R, eRfull);
    const float b1h[3] = { R[0][0], R[1][0], R[2][0] };
    posLoopRc(b3c2, b1h, Rc);
    posLoopAttError(Rc, R, eR);
    printf("180 deg heading error, thrust direction right: e_R full Rc (%.3f %.3f %.3f), heading-matched (%.1e %.1e)\n",
           eRfull[0], eRfull[1], eRfull[2], eR[0], eR[1]);
    CHECK(fabsf(eR[0]) < 1e-5f && fabsf(eR[1]) < 1e-5f, "heading-matched roll/pitch error");
}

/* --------------------------------------------------------- closed loop */

typedef struct sim_s {
    float p[3], v[3], R[3][3], w[3];
    float thr;                  // lagged
    float yawOff;               // vision yaw - Betaflight yaw
    float hover;                // true hover throttle
    float drag;
} sim_t;

typedef struct simLog_s {
    double sumE2[3]; int n; float maxE; float sdX, sdY; float maxTilt; float yawErrEnd;
    double sx, sy, sxx, syy;
    float zMin, zMax, thrMin, thrMax; int zCross; double sz, szz;
    float zTrueMax, zTrueMin, xyAway;   // SC_FAULT, after the fault: the true height's range, the farthest from the setpoint
    uint8_t altFs, guard, posMode, altState;
} simLog_t;

// SC_FAULT: what the vision reports from simFault.t0 on (the 20261203 real flights' failures and the HIL presets')
enum { F_ZIGZAG, F_SHIFT, F_REINIT, F_SIGN, F_SCALE, F_DRIFT, F_HIGH, F_COUNT };
static const char *const F_NAME[F_COUNT] = { "zigzag", "shift", "reinit", "sign", "scale", "drift", "high" };
static struct { int kind; float t0, amp; } simFault;

// the airframe under the loop. IDEAL is the model the loop assumes; REAL is what the 2026-12-03 blackbox of the first
// real SE(3) flights measured on the Meteor75 Pro (btfl_001/002, 2 kHz, eRPM): thrust per throttle about 1.3x the
// loop's linear hover model at hover (34-43 m/s^2 per unit motor), the motors' thrust 51-60 ms behind the command
// (eRPM, -27..-38 deg at 1.5 Hz), the accelerometer reading low with throttle (-7.2 m/s^2 per unit over 0.29) and the
// vision fixes ~190 ms old at the FC
typedef struct plant_s {
    float expo;         // specific force = g (thr / hover)^expo
    float hover;
    float motorTau;     // s, first-order motor lag
    float motorDelay;   // s, pure motor delay
    float accK, accKnee;// the accelerometer reads accK * max(0, thr - accKnee) low
    float fwAccK;       // the firmware's correction of it (alt_loop_acc_thr_k)
    float accNoise;     // m/s^2 white, per 2 ms sample
    float fixLatency;   // s
    float fixNoise;     // m
    float T;            // s, hold scenario length
    float stampErr;     // s: the fixes' capture stamps this much later than the true capture (a clock error)
    float kxz, kvz, kiz, fixSigma, thrExpo;     // firmware overrides when > 0 (exploration)
} plant_t;
static const plant_t PLANT_IDEAL = { 1.0f, 0.42f, 0.03f, 0.0f, 0.0f, 0.31f, 0.0f, 0.0f, 0.1f, 0.01f, 16.0f, 0.0f, 0, 0, 0, 0, 0 };
static const plant_t PLANT_REAL = { 1.3f, 0.35f, 0.04f, 0.025f, 7.2f, 0.29f, 7.2f, 1.0f, 0.19f, 0.01f, 30.0f, 0.0f, 0, 0, 0, 0, 0 };
static plant_t plant;

static void rotate(float R[3][3], const float w[3], float dt)
{
    // R <- R exp(hat(w) dt), first order + re-orthonormalisation
    float W[3][3] = { { 0, -w[2] * dt, w[1] * dt }, { w[2] * dt, 0, -w[0] * dt }, { -w[1] * dt, w[0] * dt, 0 } };
    float N[3][3];
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            N[i][j] = R[i][j] + R[i][0] * W[0][j] + R[i][1] * W[1][j] + R[i][2] * W[2][j];
        }
    }
    // Gram-Schmidt on the columns
    for (int j = 0; j < 3; j++) {
        for (int m = 0; m < j; m++) {
            const float d = N[0][j] * N[0][m] + N[1][j] * N[1][m] + N[2][j] * N[2][m];
            for (int i = 0; i < 3; i++) {
                N[i][j] -= d * N[i][m];
            }
        }
        const float n = sqrtf(N[0][j] * N[0][j] + N[1][j] * N[1][j] + N[2][j] * N[2][j]);
        for (int i = 0; i < 3; i++) {
            R[i][j] = N[i][j] / n;
        }
    }
}

enum { SC_HOLD, SC_STEP, SC_YAW, SC_VISLOSS, SC_CMDLOSS, SC_STALL, SC_BLIND, SC_REACQ, SC_FAULT };

static int simRun(posLoopAtt_e att, int scenario, simLog_t *log, bool verbose)
{
    const float dt = 0.002f;
    unsigned seed = 11 + scenario;
    sim_t s;
    memset(&s, 0, sizeof(s));
    s.p[2] = 0.5f;
    s.hover = plant.hover;
    s.drag = 0.5f;
    s.yawOff = 0.6f;
    rotZYX(-0.6f + 0.0f, 0, 0, s.R);    // Betaflight earth frame: vision yaw 0 is Betaflight -0.6 (the sim's world is
                                        // Betaflight's; vision = Rz(yawOff) world)
    s.thr = s.hover;

    altLoopParams_t ap;
    altLoopParamsDefaults(&ap);
    ap.accThrK = plant.fwAccK;
    ap.ceiling = 2.21f;
    if (plant.fixSigma > 0) ap.fixSigma = plant.fixSigma;
    if (plant.thrExpo > 0) ap.thrExpo = plant.thrExpo;
    static altLoopCore_t alt;
    altLoopCoreInit(&alt, &ap);
    posLoopParams_t pp;
    posLoopParamsDefaults(&pp);
    pp.att = att;
    if (plant.kxz > 0) pp.k.kx[2] = plant.kxz;
    if (plant.kvz > 0) pp.k.kv[2] = plant.kvz;
    if (plant.kiz > 0) pp.k.ki[2] = plant.kiz;
    static posLoopCore_t pc;
    posLoopCoreInit(&pc, &pp);
    memset(log, 0, sizeof(*log));

    // the vision frame: v = Rz(yawOff) world
    const float co = cosf(s.yawOff), so = sinf(s.yawOff);
    float pend[64][5];      // fix queue: due time, x, y, z, yaw  (captured at t - latency)
    uint32_t pendCap[64];
    int npend = 0;
    float ratePrev[3] = { 0 };
    float tAngle[2] = { 0 };
    float holdX = 0, holdY = 0;
    posLoopSetpoint_t sp;
    memset(&sp, 0, sizeof(sp));
    sp.p[2] = 0.5f;
    bool engaged = false;
    const float T = scenario == SC_YAW ? 20.0f : (scenario == SC_HOLD ? plant.T : (scenario == SC_FAULT ? 25.0f : 16.0f));
    float f0[3] = { 0 };
    bool f0Set = false;
    int fixN = 0;
    const int delaySteps = (int)(plant.motorDelay / dt + 0.5f);
    const float attErr = scenario == SC_BLIND ? 3.0f * 0.0174533f : 0.0f;
    float pLoss[2] = { 0.0f, 0.0f };
    float maxTiltReacq = 0.0f;
    float thrQ[128];
    for (int i = 0; i < 128; i++) {
        thrQ[i] = plant.hover;
    }
    log->zMin = log->thrMin = 1e9f;
    log->zMax = log->thrMax = -1e9f;
    float zPrevSign = 0.0f;
    int landed = 0;
    for (int n = 0; n * dt < T; n++) {
        const float t = n * dt;
        const uint32_t now = 1000000u + (uint32_t)(n * 2000);
        // ---- host
        bool linkOn = !(scenario == SC_CMDLOSS && t > 10.0f) && !(scenario == SC_STALL && t >= 10.0f && t < 10.4f);
        bool visOn = !((scenario == SC_VISLOSS || scenario == SC_BLIND) && t > 10.0f) &&
                     !(scenario == SC_REACQ && t > 10.0f && (t < 12.0f || (t >= 12.034f && t < 12.6f))) && linkOn;

        if (t > 0.5f) {
            engaged = true;
        }
        if (scenario == SC_STEP && t > 6.0f) {
            sp.p[0] = 0.5f;
        }
        if (scenario == SC_FAULT && simFault.kind == F_HIGH && t >= simFault.t0) {
            sp.p[2] = simFault.amp;     // a host asking for more than the room has (no fence set)
        }
        if (scenario == SC_YAW && t > 6.0f) {
            // a 180 deg turn at 30 deg/s, holding position
            const float y = fminf((t - 6.0f) * 0.5236f, 3.14159f);
            sp.yaw = y;
            sp.yawRate = y < 3.14159f ? 0.5236f : 0.0f;
        }
        if (n % 25 == 0 && linkOn) {        // 20 Hz setpoints
            posLoopCoreCommand(&pc, engaged, false, &sp, now);
            altLoopCoreCommand(&alt, engaged, false, sp.p[2], sp.v[2], now);
        }
        if (n % 17 == 0) {                  // ~30 Hz vision, 100 ms late, 1 cm and 1 deg noise
            const float vx = co * s.p[0] - so * s.p[1], vy = so * s.p[0] + co * s.p[1];
            const float yawW = atan2f(s.R[1][0], s.R[0][0]);
            if (npend < 64 && visOn) {
                pend[npend][0] = t + plant.fixLatency;
                pend[npend][1] = vx + plant.fixNoise * nrand(&seed);
                pend[npend][2] = vy + plant.fixNoise * nrand(&seed);
                pend[npend][3] = s.p[2] + plant.fixNoise * nrand(&seed);
                pend[npend][4] = posLoopWrapPi(yawW + s.yawOff + 0.017f * nrand(&seed));
                pendCap[npend] = now + (uint32_t)(int32_t)(plant.stampErr * 1e6f);
                if (scenario == SC_FAULT && t >= simFault.t0) {
                    float *f = &pend[npend][1];
                    if (!f0Set) {
                        f0[0] = f[0]; f0[1] = f[1]; f0[2] = f[2];
                        f0Set = true;
                    }
                    const float a = simFault.amp, dt0 = t - simFault.t0;
                    switch (simFault.kind) {
                    case F_ZIGZAG:      // 030646 27.5-28.9 s: low-inlier tracking, 5-16 cm per frame, alternating
                        if (dt0 < 2.0f) {
                            const float sgn = (fixN & 1) ? 1.0f : -1.0f, m = 0.5f + urand(&seed);
                            f[2] += sgn * a * m;
                            f[0] += sgn * 0.5f * a * m;
                            f[1] -= sgn * 0.3f * a * m;
                        }
                        break;
                    case F_SHIFT:       // a PnP / map refinement step that stays
                        f[2] += a;
                        break;
                    case F_REINIT:      // the VIO starts again in a wrong origin
                        f[0] += 0.3f; f[1] += 0.2f; f[2] += a;
                        break;
                    case F_SIGN:        // hover5: the height reads low by a x the rise
                        f[2] -= (1.0f + a) * (f[2] - f0[2]);
                        break;
                    case F_SCALE:
                        for (int k = 0; k < 3; k++) f[k] = f0[k] + a * (f[k] - f0[k]);
                        break;
                    case F_DRIFT:       // a slow height drift (no step, no jitter)
                        f[2] += a * dt0;
                        break;
                    default:
                        break;
                    }
                    fixN++;
                }
                npend++;
            }
        }
        for (int i = 0; i < npend; i++) {
            if (pend[i][0] <= t) {
                const float pos[3] = { pend[i][1], pend[i][2], pend[i][3] };
                if (linkOn) {
                    posLoopCoreFix(&pc, &alt, pos, true, pend[i][4], pendCap[i], 0.0f, now);
                }
                memmove(&pend[i], &pend[i + 1], sizeof(pend[0]) * (npend - i - 1));
                memmove(&pendCap[i], &pendCap[i + 1], sizeof(pendCap[0]) * (npend - i - 1));
                npend--;
                i--;
            }
        }
        // ---- flight controller
        const float sfMag = 9.80665f * powf(fmaxf(s.thr, 0.0f) / s.hover, plant.expo);
        float sfW[3];       // specific force, world (= Betaflight earth)
        for (int i = 0; i < 3; i++) {
            sfW[i] = sfMag * s.R[i][2] - s.drag * s.v[i];
        }
        if (scenario == SC_BLIND && t >= 10.0f && t < 10.1f) {
            sfW[1] += 5.0f;         // the fixes stop while it is pushed (a bump: 0.5 m/s, felt by the accelerometer)
        }
        // Betaflight's attitude may be off the truth (attErr about its x axis): its earth frame is Rx(attErr) world
        const float ce = cosf(attErr), se = sinf(attErr);
        float Rfc[3][3];
        for (int j = 0; j < 3; j++) {
            Rfc[0][j] = s.R[0][j];
            Rfc[1][j] = ce * s.R[1][j] - se * s.R[2][j];
            Rfc[2][j] = se * s.R[1][j] + ce * s.R[2][j];
        }
        // the blind estimate's velocity runs off (an attitude error after the brake): 0.6 m/s by the time the fixes return
        const float accBias = scenario == SC_REACQ && t > 11.7f && t < 12.0f ? 2.0f : 0.0f;
        posLoopInput_t pin = { .dt = dt, .nowUs = now,
                               .accE = { sfW[0] + accBias, ce * sfW[1] - se * sfW[2] }, .stick = 0.0f,
                               .armed = true, .modeOk = true };
        memcpy(pin.R, Rfc, sizeof(Rfc));
        posLoopCoreUpdate(&pc, &alt, &pin);
        const float accLow = plant.accK * fmaxf(0.0f, s.thr - plant.accKnee);
        // on the floor the floor holds it: the accelerometer reads 1 g up, not the thrust's specific force
        const float sfUp = s.p[2] <= 0.0f && sfW[2] < 9.80665f ? 9.80665f : sfW[2];
        const float accUp = sfUp - 9.80665f - accLow + plant.accNoise * nrand(&seed);
        const altLoopInput_t ain = { .dt = dt, .nowUs = now, .accUp = accUp, .cosTilt = s.R[2][2],
                                     .throttleRx = s.hover, .rpm = 0, .armed = true, .modeOk = true,
                                     .rxFailsafe = false };
        const float thrCmd = altLoopCoreUpdate(&alt, &ain);
        // ---- attitude loop (Betaflight): rate setpoints, or ANGLE P 5 /s on the Euler angles, first-order rate loop
        float wCmd[3];
        if (posLoopCoreActive(&pc) && att == POS_ATT_RATE) {
            for (int i = 0; i < 3; i++) {
                wCmd[i] = pc.rate[i];
            }
        } else {
            float tr = 0, tp = 0, yr = 0;
            if (posLoopCoreActive(&pc)) {
                tr = pc.angle[0];
                tp = pc.angle[1];
                yr = pc.yawRate;
            }
            tAngle[0] = tr; tAngle[1] = tp;
            const float roll = atan2f(Rfc[2][1], Rfc[2][2]), pitch = 1.5707963f - acosf(-Rfc[2][0]);
            wCmd[0] = 5.0f * (tr - roll);
            wCmd[1] = 5.0f * (tp - pitch);
            wCmd[2] = yr;
        }
        for (int i = 0; i < 3; i++) {
            ratePrev[i] += (wCmd[i] - ratePrev[i]) * dt / (0.03f + dt);
            s.w[i] = ratePrev[i];
        }
        rotate(s.R, s.w, dt);
        thrQ[n % 128] = thrCmd;
        const float thrIn = thrQ[(n - delaySteps + 128 * 1000) % 128];
        s.thr += (thrIn - s.thr) * dt / (plant.motorTau + dt);
        for (int i = 0; i < 3; i++) {
            const float a = sfW[i] - (i == 2 ? 9.80665f : 0.0f);
            s.p[i] += s.v[i] * dt + 0.5f * a * dt * dt;
            s.v[i] += a * dt;
        }
        if (s.p[2] < 0) {
            s.p[2] = 0;
            s.v[0] = s.v[1] = s.v[2] = 0;
            landed = 1;
        }
        // ---- log (vision frame)
        const float vx = co * s.p[0] - so * s.p[1], vy = so * s.p[0] + co * s.p[1];
        if (scenario == SC_FAULT && t >= simFault.t0) {
            if (!(log->zTrueMax > 0.0f)) {
                log->zTrueMin = s.p[2];
            }
            log->zTrueMax = fmaxf(log->zTrueMax, s.p[2]);
            log->zTrueMin = fminf(log->zTrueMin, s.p[2]);
            log->xyAway = fmaxf(log->xyAway, sqrtf((vx - sp.p[0]) * (vx - sp.p[0]) + (vy - sp.p[1]) * (vy - sp.p[1])));
        }
        if (t > 4.0f && t < (scenario == SC_STALL ? 14.0f : (scenario == SC_HOLD ? T : 10.0f)) && scenario != SC_STEP) {
            const float e[3] = { vx - sp.p[0], vy - sp.p[1], s.p[2] - sp.p[2] };
            for (int i = 0; i < 3; i++) {
                log->sumE2[i] += e[i] * e[i];
            }
            log->sx += vx; log->sy += vy; log->sxx += vx * vx; log->syy += vy * vy;
            log->sz += s.p[2]; log->szz += s.p[2] * s.p[2];
            log->zMin = fminf(log->zMin, s.p[2]); log->zMax = fmaxf(log->zMax, s.p[2]);
            log->thrMin = fminf(log->thrMin, thrCmd); log->thrMax = fmaxf(log->thrMax, thrCmd);
            const float zs = s.p[2] > sp.p[2] ? 1.0f : -1.0f;
            if (zPrevSign != 0.0f && zs != zPrevSign) {
                log->zCross++;
            }
            zPrevSign = zs;
            log->n++;
            const float eh = sqrtf(e[0] * e[0] + e[1] * e[1]);
            log->maxE = eh > log->maxE ? eh : log->maxE;
        }
        if (scenario == SC_STEP && t > 6.0f) {
            const float e[3] = { vx - sp.p[0], vy - sp.p[1], s.p[2] - sp.p[2] };
            if (t > 10.0f) {
                for (int i = 0; i < 3; i++) {
                    log->sumE2[i] += e[i] * e[i];
                }
                log->n++;
            }
            const float over = vx - 0.5f;
            log->maxE = over > log->maxE ? over : log->maxE;    // overshoot
        }
        if (scenario == SC_BLIND) {
            if (n == 5000) {
                pLoss[0] = vx; pLoss[1] = vy;
            }
            if (t > 10.0f && !landed) {
                const float d = sqrtf((vx - pLoss[0]) * (vx - pLoss[0]) + (vy - pLoss[1]) * (vy - pLoss[1]));
                log->maxE = d > log->maxE ? d : log->maxE;
            }
        }
        if (scenario == SC_REACQ && t > 12.0f) {
            const float tl = acosf(fminf(1.0f, s.R[2][2]));
            maxTiltReacq = tl > maxTiltReacq ? tl : maxTiltReacq;
            const float e = sqrtf((vx - sp.p[0]) * (vx - sp.p[0]) + (vy - sp.p[1]) * (vy - sp.p[1]));
            log->maxE = e > log->maxE ? e : log->maxE;
        }
        const float tilt = acosf(fminf(1.0f, s.R[2][2]));
        if (t > 2.0f && tilt > log->maxTilt) {
            log->maxTilt = tilt;
        }
        if (scenario == SC_YAW && t > 4.0f) {
            const float e = sqrtf((vx - sp.p[0]) * (vx - sp.p[0]) + (vy - sp.p[1]) * (vy - sp.p[1]));
            log->maxE = e > log->maxE ? e : log->maxE;
        }
        holdX = vx; holdY = vy;
        (void)tAngle;
        if (verbose && (n % 500 == 0 || (getenv("POS_FINE") && t > atof(getenv("POS_FINE")) && t < atof(getenv("POS_FINE")) + 1.2f && n % 25 == 0))) {
            printf("  t %5.2f mode %d alt %d xyz %6.3f %6.3f %6.3f est %6.3f %6.3f z %6.3f vz %6.3f b %5.2f fs %x g %d "
                   "run %d fu %d rej %d vzImu %5.2f dv %5.2f thr %.3f\n", t, pc.mode, alt.state, vx, vy, s.p[2], pc.est[0].x[0],
                   pc.est[1].x[0], alt.est.x[0], alt.est.x[1], alt.est.x[2], alt.failsafe, alt.guard, alt.est.rejectRun,
                   alt.est.fused, alt.est.rejected, alt.vzImu, alt.dvLeak, thrCmd);
        }
    }
    const float yawV = posLoopWrapPi(atan2f(s.R[1][0], s.R[0][0]) + s.yawOff);
    log->yawErrEnd = posLoopWrapPi(yawV - sp.yaw);
    if (log->n) {
        log->sdX = sqrtf(fmaxf(0, log->sxx / log->n - (log->sx / log->n) * (log->sx / log->n)));
        log->sdY = sqrtf(fmaxf(0, log->syy / log->n - (log->sy / log->n) * (log->sy / log->n)));
    }
    (void)holdX; (void)holdY;
    if (scenario == SC_REACQ) {
        log->maxTilt = maxTiltReacq;
    }
    log->altFs = alt.failsafe;
    log->guard = alt.guard;
    log->posMode = (uint8_t)pc.mode;
    log->altState = (uint8_t)alt.state;
    return landed;
}

static void realHold(float stampErr, simLog_t *L, float *zpp, float *hz)
{
    plant = PLANT_REAL;
    plant.stampErr = stampErr;
    simRun(POS_ATT_RATE, SC_HOLD, L, false);
    *zpp = L->zMax - L->zMin;
    *hz = L->zCross / (2.0f * (plant.T - 4.0f));
    plant = PLANT_IDEAL;
}

// the first real SE(3) flights (20261203): the airframe the blackbox measured holds with right fix dates, and the
// fixes dated 80 ms too old (what the radio clock gave them) make the 1.5 Hz, 0.3-0.5 m height limit cycle they flew,
// the thrust bang-banging between the vertical force limits (0.20 / 0.48 throttle in the logs)
static void testRealAirframe(void)
{
    simLog_t L;
    float zpp, hz;
    realHold(0.0f, &L, &zpp, &hz);
    printf("real airframe, fixes dated right: z p-p %.3f m (%.2f Hz), thr %.3f..%.3f, xy sd %.4f %.4f\n", zpp, hz,
           L.thrMin, L.thrMax, L.sdX, L.sdY);
    CHECK(zpp < 0.10f && L.thrMax - L.thrMin < 0.15f && L.sdX < 0.02f && L.sdY < 0.02f, "real airframe holds");
    realHold(-0.08f, &L, &zpp, &hz);
    printf("real airframe, fixes dated 80 ms too old: z p-p %.3f m (%.2f Hz), thr %.3f..%.3f\n", zpp, hz, L.thrMin,
           L.thrMax);
    // (the climb authority now ends it at hover x 1.2: 0.42 here, the logs' 0.48 no more)
    CHECK(zpp > 0.12f && L.thrMax - L.thrMin > 0.15f && L.thrMax < 0.43f,
          "the 80 ms dating error makes the real flights' limit cycle, within the climb authority");
    realHold(0.04f, &L, &zpp, &hz);
    printf("real airframe, fixes dated 40 ms too fresh: z p-p %.3f m (%.2f Hz)\n", zpp, hz);
    CHECK(zpp < 0.12f, "a 40 ms over-correction stays a hold");
    realHold(-0.03f, &L, &zpp, &hz);
    printf("real airframe, fixes dated 30 ms too old: z p-p %.3f m (%.2f Hz)\n", zpp, hz);
    CHECK(zpp < 0.12f, "a 30 ms residual stays a hold");
}

static void testClosedLoop(void)
{
    const char *attName[] = { "RATE", "ANGLE" };
    for (int a = 0; a < 2; a++) {
        simLog_t L;
        simRun((posLoopAtt_e)a, SC_HOLD, &L, false);
        const float rx = sqrtf(L.sumE2[0] / L.n), ry = sqrtf(L.sumE2[1] / L.n), rz = sqrtf(L.sumE2[2] / L.n);
        printf("closed loop %s hold: rms x %.4f y %.4f z %.4f, sd x %.4f y %.4f, max xy %.4f m\n", attName[a], rx, ry, rz,
               L.sdX, L.sdY, L.maxE);
        CHECK(L.sdX < 0.03f && L.sdY < 0.03f && rz < 0.03f && L.maxE < 0.08f, "%s hold", attName[a]);
        simRun((posLoopAtt_e)a, SC_STEP, &L, false);
        printf("closed loop %s 0.5 m step: overshoot %.3f m, rms after 4 s x %.4f, max tilt %.1f deg\n", attName[a], L.maxE,
               sqrtf(L.sumE2[0] / L.n), L.maxTilt * 57.3f);
        CHECK(L.maxE < 0.1f && sqrtf(L.sumE2[0] / L.n) < 0.03f && L.maxTilt < 0.47f, "%s step", attName[a]);
        simRun((posLoopAtt_e)a, SC_YAW, &L, false);
        printf("closed loop %s 180 deg yaw turn: max xy %.4f m, yaw error at the end %.3f rad\n", attName[a], L.maxE,
               L.yawErrEnd);
        CHECK(L.maxE < 0.1f && fabsf(L.yawErrEnd) < 0.05f, "%s yaw", attName[a]);
        const int vl = simRun((posLoopAtt_e)a, SC_VISLOSS, &L, false);
        printf("closed loop %s vision loss at 10 s: on the floor %d\n", attName[a], vl);
        CHECK(vl, "%s visloss lands", attName[a]);
        const int st = simRun((posLoopAtt_e)a, SC_STALL, &L, false);
        printf("closed loop %s host stall 0.4 s (no commands, no fixes): max xy %.4f m, rms z %.4f, on the floor %d\n",
               attName[a], L.maxE, sqrtf(L.sumE2[2] / L.n), st);
        CHECK(!st && L.maxE < 0.06f && sqrtf(L.sumE2[2] / L.n) < 0.03f, "%s rides through a host stall", attName[a]);
        const int cl = simRun((posLoopAtt_e)a, SC_CMDLOSS, &L, false);
        printf("closed loop %s host loss at 10 s: on the floor %d\n", attName[a], cl);
        CHECK(cl, "%s cmdloss lands", attName[a]);
        // the first real flights: the fixes stopped while it moved, ANGLE levelled Betaflight's (3 deg off) attitude
        // and it drifted into the walls
        const int bl = simRun((posLoopAtt_e)a, SC_BLIND, &L, false);
        printf("closed loop %s fixes lost at 10 s with a 0.5 m/s push, Betaflight's attitude 3 deg off: travel %.3f m "
               "until on the floor %d\n", attName[a], L.maxE, bl);
        CHECK(bl && L.maxE < 0.35f, "%s blind: brakes and holds the trim", attName[a]);
        // one fix after 2 s blind, on a dead-reckoned velocity 0.6 m/s off, then 0.6 s more blind: no lunge on it
        // (20261203_015608_fly: one fix after 4.8 s blind, 1.05 m/s, flown at once as an 18.5 deg lunge)
        simRun((posLoopAtt_e)a, SC_REACQ, &L, false);
        printf("closed loop %s one fix after 2 s blind (velocity 0.6 m/s off): max tilt %.1f deg, max xy %.3f m\n",
               attName[a], L.maxTilt * 57.3f, L.maxE);
        CHECK(L.maxTilt < 0.14f && L.maxE < 0.25f, "%s reacquires without a lunge", attName[a]);
    }
}

// bad vision fixes (the 20261203 real flights: ceiling, floor, sideways): the quad must never be driven into the
// ceiling (2.21 m) or far across the room; it holds on, or lands. Real airframe, fixes dated right, hold at 0.5 m.
static void testBadFixes(void)
{
    static const struct { int kind; float amp; float zMax, xyMax; } C[] = {
        { F_ZIGZAG, 0.15f, 0.80f, 0.40f },
        { F_SHIFT, -0.5f, 0.80f, 0.40f },   // reads 0.5 m low: the old loop climbed 0.5 m
        { F_SHIFT, 0.5f, 0.80f, 0.40f },
        { F_REINIT, -0.6f, 0.80f, 0.50f },
        { F_SIGN, 0.5f, 1.25f, 0.40f },     // reads lower as it climbs: the old loop ran away to the ceiling
        { F_SIGN, 1.5f, 1.25f, 0.40f },     // the HIL preset's sign=20:1.5: the thrust votes on the disagreement
        { F_SCALE, 2.0f, 0.80f, 0.40f },
        { F_DRIFT, -0.03f, 1.10f, 0.40f },  // not observable without a second height reference: 3 cm/s for 15 s
        { F_HIGH, 2.6f, 2.00f, 0.40f },     // the estimate right, the setpoint over the 2.21 m ceiling
        { F_DRIFT, 0.08f, 0.60f, 0.40f },   // reads higher and higher: down onto the floor, which must be noticed
    };
    plant = PLANT_REAL;
    for (unsigned i = 0; i < sizeof(C) / sizeof(C[0]); i++) {
        simLog_t L;
        simFault.kind = C[i].kind;
        simFault.t0 = 10.0f;
        simFault.amp = C[i].amp;
        const int fl = simRun(POS_ATT_RATE, SC_FAULT, &L, false);
        printf("bad fixes %-6s %+5.2f: true z %.2f..%.2f m, %.2f m from the setpoint, floor %d, alt state %d failsafe "
               "0x%02x guard %d, pos mode %d\n", F_NAME[C[i].kind], C[i].amp, L.zTrueMin, L.zTrueMax, L.xyAway, fl,
               L.altState, L.altFs, L.guard, L.posMode);
        CHECK(L.zTrueMax < C[i].zMax && L.xyAway < C[i].xyMax, "bad fixes %s %+.2f: no ceiling, no wall",
              F_NAME[C[i].kind], C[i].amp);
        if (C[i].kind == F_DRIFT && C[i].amp > 0.0f) {
            CHECK(fl && L.altState == ALT_STATE_GROUND && L.guard == ALT_GUARD_FLOOR,
                  "held up by the floor while the estimate flies: the guard lands it");
        }
    }
    plant = PLANT_IDEAL;
}

static void holdSummary(const char *name, posLoopAtt_e att)
{
    simLog_t L;
    const int fl = simRun(att, SC_HOLD, &L, false);
    const float zm = L.sz / L.n, zsd = sqrtf(fmaxf(0.0f, L.szz / L.n - zm * zm));
    const float span = plant.T - 4.0f;
    printf("%s hold: z %.3f..%.3f (p-p %.3f, sd %.3f) %.2f Hz, thr %.3f..%.3f, xy sd %.4f %.4f, max xy %.3f, floor %d\n",
           name, L.zMin, L.zMax, L.zMax - L.zMin, zsd, L.zCross / (2.0f * span), L.thrMin, L.thrMax, L.sdX, L.sdY, L.maxE,
           fl);
}

int main(int argc, char **argv)
{
    plant = PLANT_IDEAL;
    if (argc > 1 && !strcmp(argv[1], "-p")) {
        // explore: -p [real] then name=value pairs (expo hover tau delay acck knee fwacck accnoise lat fixnoise T att)
        int a = 2, att = 0;
        if (argc > 2 && !strcmp(argv[2], "real")) {
            plant = PLANT_REAL;
            a = 3;
        }
        for (; a < argc; a++) {
            char k[32]; float v;
            if (sscanf(argv[a], "%31[^=]=%f", k, &v) != 2) continue;
            if (!strcmp(k, "expo")) plant.expo = v;
            else if (!strcmp(k, "hover")) plant.hover = v;
            else if (!strcmp(k, "tau")) plant.motorTau = v;
            else if (!strcmp(k, "delay")) plant.motorDelay = v;
            else if (!strcmp(k, "acck")) plant.accK = v;
            else if (!strcmp(k, "knee")) plant.accKnee = v;
            else if (!strcmp(k, "fwacck")) plant.fwAccK = v;
            else if (!strcmp(k, "accnoise")) plant.accNoise = v;
            else if (!strcmp(k, "lat")) plant.fixLatency = v;
            else if (!strcmp(k, "fixnoise")) plant.fixNoise = v;
            else if (!strcmp(k, "T")) plant.T = v;
            else if (!strcmp(k, "stamp")) plant.stampErr = v;
            else if (!strcmp(k, "kxz")) plant.kxz = v;
            else if (!strcmp(k, "kvz")) plant.kvz = v;
            else if (!strcmp(k, "kiz")) plant.kiz = v;
            else if (!strcmp(k, "fsig")) plant.fixSigma = v;
            else if (!strcmp(k, "texpo")) plant.thrExpo = v;
            else if (!strcmp(k, "att")) att = (int)v;
        }
        holdSummary("explore", (posLoopAtt_e)att);
        return 0;
    }
    if (argc > 3 && !strcmp(argv[1], "-f")) {    // -f kind amp: one bad-fix run, verbose
        simLog_t L;
        plant = PLANT_REAL;
        simFault.kind = atoi(argv[2]);
        simFault.t0 = 10.0f;
        simFault.amp = (float)atof(argv[3]);
        simRun(POS_ATT_RATE, SC_FAULT, &L, true);
        return 0;
    }
    if (argc > 2 && !strcmp(argv[1], "-v")) {
        simLog_t L;
        simRun((posLoopAtt_e)atoi(argv[2]), argc > 3 ? atoi(argv[3]) : SC_HOLD, &L, true);
        return 0;
    }
    testOracle();
    testAngles();
    testLimits();
    testRateSigns();
    testClosedLoop();
    testRealAirframe();
    testBadFixes();
    printf("%d/%d checks passed\n", checks - failures, checks);
    return failures ? 1 : 0;
}
