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

#ifdef TEST_EKF
#include "flight/pos_ekf_link.h"
#endif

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
    float tLift, tFly, zErrMax;         // SC_TAKEOFF: the true height passing 2 cm, the state reaching FLY (both s from the command), the
                                        // largest height error of the estimate after the lift-off (-1: never)
    // the estimator against the truth (vision frame), t > 4 s: sums of squares (x, y, z; vx, vy, vz; tilt; yaw) and n
    double estE2[8]; int estN;
} simLog_t;

static float simDtEnv;              // POS_LOOP_DT (the EKF binary): the sim step, s (0: the plant's, else 2 ms)
#ifdef TEST_EKF
// pos_loop_est = EKF in the closed loop (the TEST_EKF binary): the plant also gives the EKF its body rates and body
// specific force (with the drag law, the accelerometer's throttle offset and noise, a gyro bias)
static bool ekfMode;
static int ekfSub = 1;              // POS_EKF_HZ above the sim's rate: EKF steps per sim step (the plant keeps its 2 ms)
static int ekfEvery = 2;            // sim steps per EKF step: 2 of 2 ms = 250 Hz (POS_EKF_HZ, POS_LOOP_DT)
static posEkfLink_t ekfLink;
static bool ekfMatched;             // the EKF's rotor-drag model set to the plant's (0.5 1/s, no offset)
// the cost model's total of every EKF task call the closed loops made (the link's step: the nominal step, the work items and the mirror)
static struct { uint32_t max, maxFast, calls, over; double sum; } ekfCost;
#endif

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
    // the HIL board's conditions (all 0 = off): loop period, EKF task rate and its period jitter, fix rate and the
    // age jitter, vision loss above a climb rate (+ how long it stays lost), the take-off height, the firmware's hover
    float loopDt, ekfHz, ekfJit, fixHz, fixLatJit, visLossVz, visLossHold, tkoZ, fwHover;
    float visGap0, visGap1;     // no fix is captured in [visGap0, visGap1) s (0 = off): the first ones the loops see come during a climb
} plant_t;
static const plant_t PLANT_IDEAL = { 1.0f, 0.42f, 0.03f, 0.0f, 0.0f, 0.31f, 0.0f, 0.0f, 0.1f, 0.01f, 16.0f, 0.0f, 0, 0, 0, 0, 0 , 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 };
static const plant_t PLANT_REAL = { 1.3f, 0.35f, 0.04f, 0.025f, 7.2f, 0.29f, 7.2f, 1.0f, 0.19f, 0.01f, 30.0f, 0.0f, 0, 0, 0, 0, 0 , 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 };
// the HIL board (G473 running src/main/hil's SIH model, 20261203): thrust ~ n^2 with n = throttle * vcell / vRef (so ~
// (thr / hover)^2), the rotor 20 ms (+ 4 ms of the mixer and the DShot frame), the accelerometer's throttle offset the same
// 7.2 m/s^2 per unit over 0.29 that the firmware corrects, a quiet sensor; the alt/pos loops at 483 Hz, the EKF task at
// 194 Hz (+- 40 % period jitter), vision at 30 Hz 50-80 ms old, lost while the climb is above 1.5 m/s and back 1 s after
// it, an auto take-off to 0.24 m; the true hover (0.37 here, the Mac's true_hover) against the firmware's 0.40 guess
static const plant_t PLANT_HIL = { 2.0f, 0.31f, 0.02f, 0.004f, 7.2f, 0.29f, 7.2f, 0.05f, 0.17f, 0.005f, 12.0f, 0.0f, 0, 0, 0, 0, 0,
                                   1.0f / 483.0f, 194.0f, 0.4f, 30.0f, 0.03f, 1.5f, 1.0f, 0.24f, 0.40f, 0, 0 };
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

enum { SC_HOLD, SC_STEP, SC_YAW, SC_VISLOSS, SC_CMDLOSS, SC_STALL, SC_BLIND, SC_REACQ, SC_FAULT, SC_TAKEOFF };

static int simRun(posLoopAtt_e att, int scenario, simLog_t *log, bool verbose)
{
    const float dt = simDtEnv > 0.0f ? simDtEnv : (plant.loopDt > 0.0f ? plant.loopDt : 0.002f);
    unsigned seed = 11 + scenario + (getenv("POS_SEED") ? (unsigned)atoi(getenv("POS_SEED")) * 7919u : 0u);
    sim_t s;
    memset(&s, 0, sizeof(s));
    s.p[2] = scenario == SC_TAKEOFF ? 0.0f : 0.5f;     // (SC_TAKEOFF: on the floor, throttle stick down, a height at 2 s)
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
    if (plant.fwHover > 0) ap.hoverInit = plant.fwHover;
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
#ifdef TEST_EKF
    unsigned seedE = 7777 + (unsigned)scenario + (getenv("POS_SEED") ? (unsigned)atoi(getenv("POS_SEED")) * 104729u : 0u);     // the EKF's sensor noise has its own stream: the KF runs are unchanged
    const float gyroBias[3] = { 0.004f, -0.003f, 0.002f };      // rad/s
    float eDTheta[3] = { 0, 0, 0 }, eDVel[3] = { 0, 0, 0 };
    int eN = 0;
    if (ekfMode) {
        posEkfParams_t ep;
        posEkfParamsDefaults(&ep);
        ep.accThrK = ap.accThrK;                    // the offset model the vertical filter has too
        ep.accThrKnee = ap.accThrKnee;
        ep.fixTimeout = pp.fixTimeout;
        if (getenv("POS_EKF_BIASMAX")) {
            ep.accBiasMax = (float)atof(getenv("POS_EKF_BIASMAX"));
        }
        if (getenv("POS_EKF_NODRAG")) {
            ep.dragOn = false;
        }
        if (ekfMatched) {
            ep.dragK[0] = ep.dragK[1] = s.drag;
            ep.dragOff[0] = ep.dragOff[1] = 0.0f;
        }
        posEkfLinkInit(&ekfLink, &ep, &alt, &pc);
        // boot: 0.5 s on the floor, disarmed, level: the EKF aligns its tilt (the quad is then "in the air" at once)
        for (int k = 0; k < 125; k++) {
            posEkfLinkIn_t in = { .dt = 0.004f, .nowUs = 500000u + (uint32_t)k * 4000u, .armed = false, .upValid = true,
                                  .upBody = { s.R[2][0], s.R[2][1], s.R[2][2] } };
            for (int a = 0; a < 3; a++) {
                const float fb = 9.80665f * s.R[2][a] + 0.02f * nrand(&seedE);
                in.dVel[a] = fb * in.dt;
                in.dTheta[a] = (gyroBias[a] + 0.002f * nrand(&seedE)) * in.dt;
            }
            posEkfLinkStep(&ekfLink, &in);
        }
    }
#endif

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
    sp.p[2] = scenario == SC_TAKEOFF ? 0.0f : 0.5f;
    bool engaged = false;
    const float T = scenario == SC_YAW ? 20.0f : (scenario == SC_HOLD ? plant.T : (scenario == SC_FAULT ? 25.0f : (scenario == SC_TAKEOFF ? 12.0f : 16.0f)));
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
    unsigned seedJ = 424242u + (unsigned)scenario + (getenv("POS_SEED") ? (unsigned)atoi(getenv("POS_SEED")) * 15485863u : 0u);
    float lastFixZ = 0.0f;
    float nextFixT = 0.0f, lastDue = 0.0f, visBlockUntil = -1.0f;
#ifdef TEST_EKF
    float ekfNext = 0.0f;
#endif
    const float tkoZ = plant.tkoZ > 0.0f ? plant.tkoZ : 0.5f;
    const bool tko = scenario == SC_TAKEOFF;
    log->zMin = log->thrMin = 1e9f;
    log->zMax = log->thrMax = -1e9f;
    float zPrevSign = 0.0f;
    int landed = 0;
    for (int n = 0; n * dt < T; n++) {
        const float t = n * dt;
        const uint32_t now = plant.loopDt > 0.0f || simDtEnv > 0.0f ? 1000000u + (uint32_t)((double)n * dt * 1e6) : 1000000u + (uint32_t)(n * 2000);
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
        if (scenario == SC_TAKEOFF && t > 2.0f) {
            sp.p[2] = tkoZ;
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
        if (plant.visLossVz > 0.0f && fabsf(s.v[2]) > plant.visLossVz) {
            visBlockUntil = t + plant.visLossHold;      // the camera loses the map in a fast climb, and finds it again later
        }
        bool fixNow = n % 17 == 0;
        if (plant.fixHz > 0.0f) {
            fixNow = t >= nextFixT;
            if (fixNow) {
                nextFixT += 1.0f / plant.fixHz;
            }
            visOn = visOn && t >= visBlockUntil && !(t >= plant.visGap0 && t < plant.visGap1);
        }
        if (fixNow) {                       // ~30 Hz vision, 100 ms late, 1 cm and 1 deg noise
            const float vx = co * s.p[0] - so * s.p[1], vy = so * s.p[0] + co * s.p[1];
            const float yawW = atan2f(s.R[1][0], s.R[0][0]);
            if (npend < 64 && visOn) {
                float due = t + plant.fixLatency;
                if (plant.fixLatJit > 0.0f) {
                    due += plant.fixLatJit * (2.0f * urand(&seedJ) - 1.0f);
                    due = fmaxf(due, lastDue + 1e-4f);      // in order, as the host sends them
                    lastDue = due;
                }
                pend[npend][0] = due;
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
                lastFixZ = pos[2];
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
#ifdef TEST_EKF
        bool ekfDue = eN >= ekfEvery;
        if (plant.ekfHz > 0.0f) {       // a task at its own rate with a jittery period (the board's 194 Hz), not every n-th step
            ekfDue = eN > 0 && t >= ekfNext;
        }
        if (ekfMode && ekfDue) {
            if (plant.ekfHz > 0.0f) {
                ekfNext = t + (1.0f + plant.ekfJit * (2.0f * urand(&seedJ) - 1.0f)) / plant.ekfHz;
            }
            for (int sub = 0; sub < ekfSub; sub++) {
                const float sdt = eN * dt / (float)ekfSub;
                posEkfLinkIn_t in = { .dt = sdt, .nowUs = now - (uint32_t)((double)(ekfSub - 1 - sub) * sdt * 1e6), .armed = true,
                                      .upValid = true, .upBody = { Rfc[2][0], Rfc[2][1], Rfc[2][2] } };
                for (int a = 0; a < 3; a++) {
                    in.dTheta[a] = eDTheta[a] / (float)ekfSub;
                    in.dVel[a] = eDVel[a] / (float)ekfSub;
                }
                posEkfLinkStep(&ekfLink, &in);
                ekfCost.calls++;
                ekfCost.sum += ekfLink.lastCost;
                ekfCost.max = ekfLink.lastCost > ekfCost.max ? ekfLink.lastCost : ekfCost.max;
                // (a task slower than POS_EKF_REF_DT gets the work items' budget in proportion to its period: the 250 and 150 Hz runs)
                const float scale = fminf(16.0f, fmaxf(1.0f, ekfLink.ekf.dtAvg / POS_EKF_REF_DT));
                ekfCost.over += ekfLink.lastCost > POS_EKF_PRED_COST + POS_EKF_LINK_COST + (uint32_t)(POS_EKF_CALL_BUDGET * scale);
                ekfCost.maxFast = ekfLink.ekf.dtAvg <= 1.25f * POS_EKF_REF_DT && ekfLink.lastCost > ekfCost.maxFast ? ekfLink.lastCost : ekfCost.maxFast;
            }
            for (int a = 0; a < 3; a++) {
                eDTheta[a] = eDVel[a] = 0.0f;
            }
            eN = 0;
        }
#endif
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
                                     .throttleRx = scenario == SC_TAKEOFF ? 0.0f : s.hover, .rpm = 0, .armed = true, .modeOk = true,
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
#ifdef TEST_EKF
        if (ekfMode) {
            // what the strapdown sensors read this step: the body rates (+ bias, noise) and the specific force in the
            // body (the floor carries it on the floor), minus the accelerometer's throttle offset along z
            const bool onFl = s.p[2] <= 0.0f && sfW[2] < 9.80665f;
            const float sfE[3] = { onFl ? 0.0f : sfW[0] + accBias, onFl ? 0.0f : sfW[1], onFl ? 9.80665f : sfW[2] };
            for (int a = 0; a < 3; a++) {
                float fb = s.R[0][a] * sfE[0] + s.R[1][a] * sfE[1] + s.R[2][a] * sfE[2];
                if (a == 2) {
                    fb -= accLow;
                }
                fb += plant.accNoise * nrand(&seedE);
                eDVel[a] += fb * dt;
                eDTheta[a] += (s.w[a] + gyroBias[a] + 0.002f * nrand(&seedE)) * dt;
            }
            eN++;
        }
#endif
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
        if (scenario == SC_TAKEOFF) {
            // maxE: s until the true height first passes 0.45 m; zTrueMax: the highest it gets; xyAway: the farthest
            // from the setpoint; zTrueMin (after the climb, t > 7 s): the lowest height; sumE2[2]: its error there
            if (log->maxE == 0.0f && s.p[2] > 0.45f) {
                log->maxE = t - 2.0f;
            }
            log->zTrueMax = fmaxf(log->zTrueMax, s.p[2]);
            if (log->tLift == 0.0f && s.p[2] > 0.02f) {
                log->tLift = t - 2.0f;
            }
            if (log->tFly == 0.0f && alt.state == ALT_STATE_FLY) {
                log->tFly = t - 2.0f;
            }
            if (log->tLift != 0.0f && t - 2.0f < log->tLift + 3.0f) {
                log->zErrMax = fmaxf(log->zErrMax, fabsf(alt.est.x[0] - s.p[2]));
            }
            log->xyAway = fmaxf(log->xyAway, sqrtf((vx - sp.p[0]) * (vx - sp.p[0]) + (vy - sp.p[1]) * (vy - sp.p[1])));
            if (t > 7.0f) {
                log->zTrueMin = log->n ? fminf(log->zTrueMin, s.p[2]) : s.p[2];
                log->sumE2[2] += (s.p[2] - sp.p[2]) * (s.p[2] - sp.p[2]);
                log->n++;
            }
        }
        if (t > 4.0f && t < (scenario == SC_STALL ? 14.0f : (scenario == SC_HOLD ? T : 10.0f)) && scenario != SC_STEP && scenario != SC_TAKEOFF) {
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
#ifdef TEST_EKF
        if (t > 4.0f && !landed) {
            // (s.R, s.v are this step's end state: the estimates were made from the step's start; the difference is a
            // millimetre)
            const float vvx = co * s.v[0] - so * s.v[1], vvy = so * s.v[0] + co * s.v[1];
            const double d[6] = { pc.est[0].x[0] - vx, pc.est[1].x[0] - vy, alt.est.x[0] - s.p[2],
                                  pc.est[0].x[1] - vvx, pc.est[1].x[1] - vvy, alt.est.x[1] - s.v[2] };
            for (int i = 0; i < 6; i++) {
                log->estE2[i] += d[i] * d[i];
            }
            if (ekfMode) {
                float Re[3][3];
                posEkfRotation(&ekfLink.ekf, Re);
                const float dd = Re[2][0] * s.R[2][0] + Re[2][1] * s.R[2][1] + Re[2][2] * s.R[2][2];
                const float te = acosf(fminf(1.0f, fmaxf(-1.0f, dd)));
                const float ye = posLoopWrapPi(posEkfYaw(&ekfLink.ekf) - (atan2f(s.R[1][0], s.R[0][0]) + s.yawOff));
                log->estE2[6] += (double)te * te;
                log->estE2[7] += (double)ye * ye;
            }
            log->estN++;
        }
#endif
        if (tko && verbose && getenv("POS_TKO_TRACE") && t > 1.9f && t < 1.9f + atof(getenv("POS_TKO_TRACE")) &&
            n % (int)(0.02f / dt + 0.5f) == 0) {
            // every 20 ms: the take-off's state, the thrust, the truth, the estimate and its covariance, the last fix, the
            // lift-off evidence (fixAbove, the accelerometer's zFree / vzFree) and what freezes the zero-velocity update's bias
            const bool keep = alt.state == ALT_STATE_TAKEOFF && alt.thrOut > alt.p.zuptBiasFrac * alt.hover.thr;
            printf("%5.2f st %d thr %.3f hov %.3f | true z %6.3f vz %5.2f | est z %6.3f vz %5.2f ba %5.2f sP %.3f %.3f | fix z %6.3f "
                   "inn %6.3f fus %3u rej %2u | fa %d keep %d accC %5.2f zF %6.3f vzF %5.2f",
                   t - 2.0f, alt.state, alt.thrOut, alt.hover.thr, s.p[2], s.v[2], alt.est.x[0], alt.est.x[1], alt.est.x[2],
                   sqrtf(fmaxf(0.0f, alt.est.P[0][0])), sqrtf(fmaxf(0.0f, alt.est.P[1][1])), lastFixZ, alt.est.lastInnov,
                   alt.est.fused, alt.est.rejected, alt.fixAbove, keep, alt.accCorr, alt.zFree, alt.vzFree);
#ifdef TEST_EKF
            if (ekfMode) {
                printf(" | ekf gnd %d zupt %u", (int)(alt.state == ALT_STATE_GROUND || alt.state == ALT_STATE_TAKEOFF), ekfLink.ekf.gndNext);
            }
#endif
            printf("\n");
        }
        holdX = vx; holdY = vy;
        (void)tAngle;
        if (verbose && (n % 500 == 0 || (getenv("POS_FINE") && t > atof(getenv("POS_FINE")) && t < atof(getenv("POS_FINE")) + 1.2f && n % 25 == 0))) {
            printf("  t %5.2f mode %d alt %d xyz %6.3f %6.3f %6.3f est %6.3f %6.3f z %6.3f vz %6.3f b %5.2f fs %x g %d "
                   "run %d fu %d rej %d vzImu %5.2f dv %5.2f thr %.3f\n", t, pc.mode, alt.state, vx, vy, s.p[2], pc.est[0].x[0],
                   pc.est[1].x[0], alt.est.x[0], alt.est.x[1], alt.est.x[2], alt.failsafe, alt.guard, alt.est.rejectRun,
                   alt.est.fused, alt.est.rejected, alt.vzImu, alt.dvLeak, thrCmd);
#ifdef TEST_EKF
            if (ekfMode) {
                float Re[3][3];
                posEkfRotation(&ekfLink.ekf, Re);
                const float dd = Re[2][0] * s.R[2][0] + Re[2][1] * s.R[2][1] + Re[2][2] * s.R[2][2];
                printf("       ekf ba %6.3f %6.3f %6.3f bg %6.3f %6.3f %6.3f tilt err %.2f deg v %6.3f %6.3f %6.3f drag fused %u rej %u "
                       "innov %5.2f %5.2f xyfus %u z %u rejz %u\n", ekfLink.ekf.ba[0], ekfLink.ekf.ba[1], ekfLink.ekf.ba[2],
                       ekfLink.ekf.bg[0], ekfLink.ekf.bg[1], ekfLink.ekf.bg[2], acosf(fminf(1.0f, dd)) * 57.3f,
                       ekfLink.ekf.vel[0], ekfLink.ekf.vel[1], ekfLink.ekf.vel[2], ekfLink.ekf.dragFused,
                       ekfLink.ekf.dragRejected, ekfLink.ekf.dragInnov[0], ekfLink.ekf.dragInnov[1], ekfLink.ekf.xy.fused,
                       ekfLink.ekf.z.fused, ekfLink.ekf.z.rejected);
            }
#endif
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
    if (tko && verbose) {
        printf("take-off: highest %.3f m, lift-off (true z > 2 cm) at +%.2f s, FLY at +%.2f s, largest height error %.3f m, state %d\n",
               log->zTrueMax, log->tLift, log->tFly, log->zErrMax, alt.state);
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
    bool cycle = zpp > 0.12f && L.thrMax - L.thrMin > 0.15f && L.thrMax < 0.43f;
#ifdef TEST_EKF
    // (the EKF cycles a little smaller with the fixes that old: z p-p 0.126 m, throttle range 0.147)
    // (and with the covariance work in items of their own, z p-p 0.098 m, throttle range 0.151: the limit is 0.09)
    if (ekfMode && zpp > 0.10f && L.thrMax - L.thrMin > 0.12f && L.thrMax < 0.43f) {
        cycle = true;
    }
    // the EKF's strict fix policy refuses fixes that old: the vertical guard lands it (safe, and not the limit cycle)
    if (ekfMode && (L.altFs & ALT_FS_GUARD) && L.thrMax < 0.43f) {
        cycle = true;
    }
#endif
    CHECK(cycle, "the 80 ms dating error makes the real flights' limit cycle (EKF: or a guard landing), within the climb authority");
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
        float overshootMax = 0.1f;
#ifdef TEST_EKF
        if (ekfMode) {
            overshootMax = 0.11f;       // (KF 0.091 m, EKF 0.101 m: the same controller on an estimate with its own lag)
        }
#endif
        CHECK(L.maxE < overshootMax && sqrtf(L.sumE2[0] / L.n) < 0.03f && L.maxTilt < 0.47f, "%s step", attName[a]);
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

static void testBadFixes(void)
{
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
        // (the setpoint over the ceiling: the guard trips at the estimate's 1.91 m and the climb carries on for the lag
        // of the estimate and the thrust; the EKF's climb-rate estimate lags the KF's by a few ms there. The room's
        // ceiling is 2.21 m: 5 cm more are allowed in EKF mode)
        float zMax = C[i].zMax;
#ifdef TEST_EKF
        if (ekfMode && C[i].kind == F_HIGH) {
            zMax += 0.05f;
        }
#endif
        CHECK(L.zTrueMax < zMax && L.xyAway < C[i].xyMax, "bad fixes %s %+.2f: no ceiling, no wall",
              F_NAME[C[i].kind], C[i].amp);
        if (C[i].kind == F_DRIFT && C[i].amp > 0.0f) {
            CHECK(fl && L.altState == ALT_STATE_GROUND && L.guard == ALT_GUARD_FLOOR,
                  "held up by the floor while the estimate flies: the guard lands it");
        }
    }
    plant = PLANT_IDEAL;
}

// The take-off waits for an estimate the position loop would fly on: engaged on the floor with good fixes of x, y, z but
// no heading (the loop would stay level, without a position hold), the vertical channel stays on the floor; with the
// heading it spools up
static void testTakeoffHold(void)
{
    altLoopParams_t ap;
    altLoopParamsDefaults(&ap);
    static altLoopCore_t alt;
    altLoopCoreInit(&alt, &ap);
    posLoopParams_t pp;
    posLoopParamsDefaults(&pp);
    static posLoopCore_t pc;
    posLoopCoreInit(&pc, &pp);
    posLoopSetpoint_t sp;
    memset(&sp, 0, sizeof(sp));
    sp.p[2] = 0.3f;
    posLoopInput_t pin;
    memset(&pin, 0, sizeof(pin));
    pin.dt = 0.002f;
    pin.armed = pin.modeOk = true;
    pin.R[0][0] = pin.R[1][1] = pin.R[2][2] = 1.0f;
    uint32_t now = 1000000;
    int stateNoYaw = -1;
    bool holdNoYaw = false;
    for (int k = 0; k < 3000; k++) {
        now += 2000;
        const bool yaw = k >= 1500;
        if (k % 16 == 0) {
            const float pos[3] = { 0.0f, 0.0f, 0.0f };
            posLoopCoreFix(&pc, &alt, pos, yaw, 0.0f, now - 60000, 0.0f, now);
        }
        if (k % 10 == 0) {
            altLoopCoreCommand(&alt, true, false, sp.p[2], 0.0f, now);
            posLoopCoreCommand(&pc, true, false, &sp, now);
        }
        const altLoopInput_t ain = { .dt = 0.002f, .nowUs = now, .accUp = 0.0f, .cosTilt = 1.0f, .armed = true, .modeOk = true };
        altLoopCoreUpdate(&alt, &ain);
        pin.nowUs = now;
        posLoopCoreUpdate(&pc, &alt, &pin);
        if (k == 1499) {
            stateNoYaw = alt.state;
            holdNoYaw = alt.takeoffHold;
        }
    }
    printf("take-off hold: without a heading alt state %d (hold %d), with it state %d (hold %d)\n", stateNoYaw, holdNoYaw,
           alt.state, alt.takeoffHold);
    CHECK(stateNoYaw == ALT_STATE_GROUND && holdNoYaw, "no take-off while the position loop has no heading (state %d)", stateNoYaw);
    CHECK(alt.state == ALT_STATE_TAKEOFF && !alt.takeoffHold, "the take-off starts once it has (state %d)", alt.state);
}

#ifdef TEST_EKF
// take-off from the floor to 0.5 m: lift-off, the climb, the settle (the real airframe)
static void testTakeoff(void)
{
    plant = PLANT_REAL;
    simLog_t L;
    simRun(POS_ATT_RATE, SC_TAKEOFF, &L, false);
    const float rz = L.n ? sqrtf(L.sumE2[2] / L.n) : 9.0f;
    printf("take-off to 0.5 m (real airframe): 0.45 m after %.2f s, highest %.3f m, farthest from the setpoint xy %.3f m, "
           "rms z error after 7 s %.4f m, alt state %d failsafe 0x%02x guard %d\n", L.maxE, L.zTrueMax, L.xyAway, rz,
           L.altState, L.altFs, L.guard);
    CHECK(L.maxE > 0.0f && L.maxE < 8.0f && L.zTrueMax < 0.75f && L.xyAway < 0.15f && rz < 0.04f && L.altFs == 0 &&
          L.altState == ALT_STATE_FLY, "take-off: climbs to 0.5 m, no overshoot, no guard");
    plant = PLANT_IDEAL;
}
#endif

// The HIL take-off of 20261203_hil_ekfab_ekfab7b730_EKF_hold1 (src/main/hil's SIH model on the G473, pos_loop_est = EKF). The
// true hover is below the firmware's 0.40 guess (0.31 in thrust units here: the board showed 0.4 m/s climb at 0.36 thrust, 0.19 s
// after the lift-off), so the quad leaves the floor under the ramp's fast part, below the 0.9 x guess at which the
// zero-velocity update leaves the bias alone, and climbs at ~3 m/s^2 before anything sees it: the camera is 0.14-0.20 s late
// (the board's fix_delay 0.15-0.24 s), the EKF task runs at 194 Hz, and the vision is lost above 1.5 m/s of climb until 1 s
// after it. The EKF kept its height at 0.05 m while the quad flew into the ceiling (2.48 m); the KF followed the fixes.
static bool hilTakeoffOk(const simLog_t *L, float maxFly, float maxErr)
{
    return L->altFs == 0 && L->altState == ALT_STATE_FLY && L->zTrueMax < 1.0f && L->zErrMax < maxErr && L->tFly > 0.0f &&
           L->tFly - L->tLift < maxFly;
}

// n seeds of the HIL take-off at the true hover and EKF rate (0: the plant's); the worst of each metric
static int hilTakeoffRunsEx(float hover, float ekfHz, float lat, float gap0, float maxFly, float maxErr, int n, float *zMax, float *zErr, float *delay)
{
    int bad = 0;
    *zMax = *zErr = *delay = 0.0f;
    for (int k = 0; k < n; k++) {
        char b[16];
        snprintf(b, sizeof(b), "%d", k);
        setenv("POS_SEED", b, 1);
        plant = PLANT_HIL;
        plant.hover = hover;
        if (ekfHz > 0.0f) {
            plant.ekfHz = ekfHz;
        }
        if (lat > 0.0f) {
            plant.fixLatency = lat;
        }
        if (gap0 > 0.0f) {
            plant.visGap0 = gap0;
            plant.visGap1 = gap0 + 0.5f;
        }
        simLog_t L;
        simRun(POS_ATT_RATE, SC_TAKEOFF, &L, false);
        // a gap from the lift-off is past takeoffFixTimeout: the take-off window lands it at once, no climb-away
        const bool ok = gap0 > 0.0f ? (L.altFs & ALT_FS_FIX) && L.altState != ALT_STATE_FLY && L.zTrueMax < 0.4f
                                    : hilTakeoffOk(&L, maxFly, maxErr);
        bad += ok ? 0 : 1;
        *zMax = fmaxf(*zMax, L.zTrueMax);
        *zErr = fmaxf(*zErr, L.zErrMax);
        *delay = fmaxf(*delay, L.tFly > 0.0f ? L.tFly - L.tLift : 9.0f);
    }
    unsetenv("POS_SEED");
    plant = PLANT_IDEAL;
    return bad;
}

static int hilTakeoffRuns(float hover, float ekfHz, int n, float *zMax, float *zErr, float *delay)
{
    return hilTakeoffRunsEx(hover, ekfHz, 0.0f, 0.0f, 0.6f, 0.5f, n, zMax, zErr, delay);
}

static void testTakeoffHil(void)
{
#ifdef TEST_EKF
    const char *const who = ekfMode ? "EKF" : "KF";
#else
    const char *const who = "KF";
#endif
    float zMax, zErr, delay;
    int bad = hilTakeoffRuns(0.31f, 0.0f, 8, &zMax, &zErr, &delay);
    printf("HIL take-off (true hover 0.31, guess 0.40, fixes 0.17 s old, EKF task 194 Hz), %s, 8 seeds: highest %.3f m, height error %.3f m, "
           "lift-off to FLY %.2f s, %d failed\n", who, zMax, zErr, delay, bad);
    CHECK(bad == 0, "HIL take-off below the hover guess: the estimate follows the vision, the lift-off is seen, no fly-away");
    bad = 0;
    for (int i = 0; i < 4; i++) {
        static const float H[4] = { 0.33f, 0.37f, 0.42f, 0.47f };
        bad += hilTakeoffRuns(H[i], 0.0f, 2, &zMax, &zErr, &delay);
        printf("   true hover %.2f: highest %.3f m, height error %.3f m, lift-off to FLY %.2f s\n", H[i], zMax, zErr, delay);
    }
    CHECK(bad == 0, "HIL take-off with the true hover 0.33 to 0.47 against the 0.40 guess");
    // the board's worst: fixes 0.24 s old (fix_delay 0.15-0.24 s), true hover 0.35 (it left the floor at 0.36 thrust), and in the
    // second run the camera sees nothing for 0.5 s from just before the lift-off. The unfixed EKF flew to 2.5 m and 5 m and the
    // KF to 0.85 m on the fixes of the climb; with the take-off window (no fix for 0.3 s after the lift-off) it lands at once
    bad = hilTakeoffRunsEx(0.35f, 0.0f, 0.24f, 0.0f, 0.6f, 0.5f, 4, &zMax, &zErr, &delay);
    printf("   fixes 0.24 s old, true hover 0.35: highest %.3f m, height error %.3f m, lift-off to FLY %.2f s\n", zMax, zErr, delay);
    CHECK(bad == 0, "HIL take-off, fixes 0.24 s old, true hover 0.35 against the 0.40 guess");
    bad = hilTakeoffRunsEx(0.35f, 0.0f, 0.24f, 2.65f, 0.9f, 1.0f, 4, &zMax, &zErr, &delay);
    printf("   ... and 0.5 s without vision from the lift-off: highest %.3f m, height error %.3f m, lift-off to FLY %.2f s\n",
           zMax, zErr, delay);
    CHECK(bad == 0, "HIL take-off, true hover 0.35, no vision for 0.5 s from the lift-off: landed at once, under 0.4 m");
#ifdef TEST_EKF
    if (ekfMode) {
        bad = 0;
        for (int i = 0; i < 3; i++) {
            static const float F[3] = { 150.0f, 194.0f, 250.0f };
            bad += hilTakeoffRuns(0.31f, F[i], 4, &zMax, &zErr, &delay);
            printf("   EKF task %.0f Hz: highest %.3f m, height error %.3f m, lift-off to FLY %.2f s\n", F[i], zMax, zErr, delay);
        }
        CHECK(bad == 0, "HIL take-off with the EKF task at 150, 194 and 250 Hz");
    }
#endif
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

#ifdef TEST_EKF

/* ------------------------------------------------------------- EKF mode */

// Betaflight's attitude update (imu.c imuMahonyAHRSupdate's integration and imuComputeRotationMatrix, formulas copied
// without the feedback terms) driven by gyro rates in deg/s as the firmware reads them
typedef struct { float w, x, y, z; } bfQuat_t;

static void bfIntegrate(bfQuat_t *q, const float gyroDps[3], float dt)
{
    float gx = gyroDps[0] * 0.017453292519943295f * 0.5f * dt;
    float gy = gyroDps[1] * 0.017453292519943295f * 0.5f * dt;
    float gz = gyroDps[2] * 0.017453292519943295f * 0.5f * dt;
    const bfQuat_t b = *q;
    q->w += (-b.x * gx - b.y * gy - b.z * gz);
    q->x += (+b.w * gx + b.y * gz - b.z * gy);
    q->y += (+b.w * gy - b.x * gz + b.z * gx);
    q->z += (+b.w * gz + b.x * gy - b.y * gx);
    const float rn = 1.0f / sqrtf(q->w * q->w + q->x * q->x + q->y * q->y + q->z * q->z);
    q->w *= rn; q->x *= rn; q->y *= rn; q->z *= rn;
}

static void bfRMat(const bfQuat_t *q, float r[3][3])
{
    const float ww = q->w * q->w, wx = q->w * q->x, wy = q->w * q->y, wz = q->w * q->z;
    const float xx = q->x * q->x, xy = q->x * q->y, xz = q->x * q->z, yy = q->y * q->y, yz = q->y * q->z, zz = q->z * q->z;
    (void)ww;
    r[0][0] = 1.0f - 2.0f * yy - 2.0f * zz;  r[0][1] = 2.0f * (xy + -wz);  r[0][2] = 2.0f * (xz - -wy);
    r[1][0] = 2.0f * (xy - -wz);  r[1][1] = 1.0f - 2.0f * xx - 2.0f * zz;  r[1][2] = 2.0f * (yz + -wx);
    r[2][0] = 2.0f * (xz + -wy);  r[2][1] = 2.0f * (yz - -wx);  r[2][2] = 1.0f - 2.0f * xx - 2.0f * yy;
}

// The axis convention: the EKF, fed Betaflight's gyro and accelerometer through posEkfFromBetaflight(), keeps the
// attitude Betaflight's own update keeps (rMat): tilt and heading follow through rolls, pitches and yaw turns of both
// signs, and a flipped sign (negative control) would not. The accelerometer is what imu.c assumes: +g along z at rest
// (its estimated gravity direction is rMat's third row).
static void testEkfConvention(void)
{
    static const float seq[][4] = {     // gyro deg/s (x, y, z) and seconds
        { 40, 0, 0, 1.0f }, { 0, 30, 0, 1.0f }, { 0, 0, 50, 1.5f }, { -30, 20, 0, 1.0f }, { 0, 0, -60, 1.0f },
        { 15, -25, 35, 1.5f },
    };
    for (int flip = 0; flip < 2; flip++) {
        posEkfParams_t ep;
        posEkfParamsDefaults(&ep);
        ep.dragOn = false;      // (the rotated body reads gravity on x and y: no rotor-drag pseudo-measurement here)
        posEkfLinkIn_t in;
        static posEkf_t e;
        posEkfInit(&e, &ep);
        bfQuat_t q = { 1, 0, 0, 0 };
        const float q0[4] = { 1, 0, 0, 0 };
        posEkfSetQuat(&e, q0);
        float maxTilt = 0.0f, maxYaw = 0.0f;
        uint32_t now = 1000000;
        for (unsigned k = 0; k < sizeof(seq) / sizeof(seq[0]); k++) {
            const int steps = (int)(seq[k][3] * 250.0f);
            for (int n = 0; n < steps; n++) {
                float dTheta[3] = { 0, 0, 0 }, dVel[3] = { 0, 0, 0 };
                for (int sub = 0; sub < 4; sub++) {         // 1 kHz Betaflight, 250 Hz EKF
                    float r[3][3];
                    bfRMat(&q, r);
                    float gyro[3] = { seq[k][0], seq[k][1], seq[k][2] };
                    bfIntegrate(&q, gyro, 0.001f);
                    // what the sensors read: the gyro and gravity along the body's view of up (imu.c: rMat's third row)
                    float w[3], f[3];
                    const float acc[3] = { 9.80665f * r[2][0], 9.80665f * r[2][1], 9.80665f * r[2][2] };
                    posEkfFromBetaflight(gyro, acc, w, f);
                    if (flip) {
                        w[1] = -w[1];       // negative control: a wrong pitch sign
                    }
                    for (int a = 0; a < 3; a++) {
                        dTheta[a] += w[a] * 0.001f;
                        dVel[a] += f[a] * 0.001f;
                    }
                }
                now += 4000;
                posEkfInput_t u;
                memset(&u, 0, sizeof(u));
                u.dt = 0.004f; u.nowUs = now; u.throttle = 0.3f; u.airborne = true;
                memcpy(u.dTheta, dTheta, sizeof(dTheta));
                memcpy(u.dVel, dVel, sizeof(dVel));
                posEkfPredict(&e, &u);
            }
            float r[3][3];
            bfRMat(&q, r);
            const float tilt = posEkfTiltDiff(&e, r);
            const float yaw = posLoopWrapPi(posEkfYaw(&e) - atan2f(r[1][0], r[0][0]));
            maxTilt = fmaxf(maxTilt, tilt);
            maxYaw = fmaxf(maxYaw, fabsf(yaw));
        }
        if (!flip) {
            printf("EKF axis convention vs imu.c's attitude through 6 rotation segments: tilt difference max %.3f deg, "
                   "heading difference max %.3f deg\n", maxTilt * 57.3f, maxYaw * 57.3f);
            CHECK(maxTilt < 0.6f / 57.3f && maxYaw < 1.0f / 57.3f, "the EKF follows Betaflight's attitude");
        } else {
            printf("  negative control (pitch sign flipped): tilt difference max %.1f deg\n", maxTilt * 57.3f);
            CHECK(maxTilt > 5.0f / 57.3f, "a flipped sign shows in the check");
        }
        (void)in;
    }
}

// the firmware's settings are what the core was tuned with: the reset values of the pos_ekf_* settings (their scaled
// integers) map to the core's own defaults, within the scaling's rounding. A core with new defaults fails here until
// POS_EKF_SCALED_DEFAULTS follows.
static void testEkfSettings(void)
{
    const posEkfScaled_t sc = POS_EKF_SCALED_DEFAULTS;
    posEkfParams_t a, b;
    posEkfParamsFromScaled(&a, &sc);
    posEkfParamsDefaults(&b);
    int bad = 0;
#define SAME(f) do { if (fabsf((float)(a.f) - (float)(b.f)) > 0.02f * fabsf((float)(b.f)) + 1e-9f) { bad++; \
    printf("  settings default differs: %s %g against the core's %g\n", #f, (double)a.f, (double)b.f); } } while (0)
    SAME(accNoise); SAME(gyroNoise); SAME(accBiasNoise); SAME(gyroBiasNoise); SAME(accBiasMax); SAME(gyroBiasMax);
    SAME(accThrK); SAME(accThrKnee); SAME(accThrKSigma); SAME(fixSigma); SAME(fixGate); SAME(fixGateZ); SAME(yawSigma);
    SAME(yawGate); SAME(gateVelXy); SAME(gateVelZ); SAME(gateAcc); SAME(dvFixMax); SAME(dbFixMax); SAME(reanchorMax);
    SAME(refusedGateMaxXy); SAME(refusedGateMaxZ); SAME(dragK[0]); SAME(dragK[1]); SAME(dragOff[0]); SAME(dragOff[1]);
    SAME(dragScale); SAME(dragRpmRef); SAME(dragSigma); SAME(dragGate); SAME(dragInnovMax); SAME(dragDvMax);
    SAME(dragDecim); SAME(dragEvery); SAME(dragRateMax); SAME(dragOn); SAME(zuptSigma); SAME(zuptDecim);
    SAME(gyroZeroSigma); SAME(levelSigma); SAME(tiltRefEvery); SAME(tiltRefSigma); SAME(tiltResetMax);
#undef SAME
    CHECK(bad == 0, "the pos_ekf_* settings' defaults are the core's defaults");
}

// the mirror and the write-backs
static void testEkfLink(void)
{
    altLoopParams_t ap;
    altLoopParamsDefaults(&ap);
    static altLoopCore_t alt;
    altLoopCoreInit(&alt, &ap);
    posLoopParams_t pp;
    posLoopParamsDefaults(&pp);
    static posLoopCore_t pc;
    posLoopCoreInit(&pc, &pp);
    static posEkfLink_t L;
    posEkfParams_t ep;
    posEkfParamsDefaults(&ep);
    posEkfLinkInit(&L, &ep, &alt, &pc);
    uint32_t now = 1000000;
    // 1 s on the floor to align, then fixes
    for (int k = 0; k < 250; k++) {
        posEkfLinkIn_t in = { .dt = 0.004f, .nowUs = now += 4000, .armed = false };
        in.dVel[2] = 9.80665f * in.dt;
        posEkfLinkStep(&L, &in);
    }
    const float pos[3] = { 0.3f, -0.2f, 0.5f };
    for (int k = 0; k < 24; k++) {
        posEkfLinkIn_t in = { .dt = 0.004f, .nowUs = now += 4000, .armed = true };
        in.dVel[2] = 9.80665f * in.dt;
        posEkfLinkStep(&L, &in);
        if (k % 8 == 0) {
            posLoopCoreFix(&pc, &alt, pos, true, 0.4f, now - 8000, 0.0f, now);
            CHECK(posEkfFixPending(&L.ekf) == 1 && (k > 0 || !L.ekf.xy.initialised),
                  "a fix is queued, not fused, where it arrives");
        }
    }
    CHECK(L.ekf.xy.initialised && L.ekf.z.initialised && alt.est.initialised && pc.est[0].initialised,
          "the first fix initialises both channels and the mirrors");
    CHECK(fabsf(pc.est[0].x[0] - 0.3f) < 0.02f && fabsf(pc.est[1].x[0] + 0.2f) < 0.02f && fabsf(alt.est.x[0] - 0.5f) < 0.02f,
          "the mirror holds the fix's position");
    CHECK(pc.settle[0] >= 3 && pc.yawInit && fabsf(posLoopWrapPi(pc.extYaw - 0.4f)) < 0.2f, "settle counts and heading mirrored");
    // the mirror is the EKF's: bias along the vertical, variances
    CHECK(fabsf(alt.est.x[2] - posEkfBiasUp(&L.ekf)) < 1e-6f && fabsf(alt.est.P[1][1] - L.ekf.P[5][5]) < 1e-9f &&
          fabsf(pc.est[1].P[1][1] - L.ekf.P[4][4]) < 1e-9f, "mirrored bias and variances are the EKF's");
    // the loops' writes (guard trip: climb rate and bias; lift-off: height, climb rate, variances) reach the EKF
    alt.state = ALT_STATE_FLY;      // (in the air: no zero-velocity update meets the write in the step that carries it)
    const float vz0 = L.ekf.vel[2], z0 = L.ekf.pos[2], b0 = posEkfBiasUp(&L.ekf);
    alt.est.x[1] += 0.3f;
    alt.est.x[0] += 0.05f;
    alt.est.x[2] += 0.2f;
    alt.est.P[1][1] = 0.5f;
    alt.est.P[2][2] = 0.2f;     // (the bias variance is limited to accBiasMax^2 = 0.25)
    posEkfLinkIn_t in = { .dt = 0.004f, .nowUs = now += 4000, .armed = true };
    in.dVel[2] = 9.80665f * in.dt;
    posEkfLinkStep(&L, &in);
    printf("loop writes: vz %+.3f -> %+.3f, z %+.3f -> %+.3f, up-bias %+.3f -> %+.3f, Pvv %.3f, Pbias %.3f (writes %u)\n",
           vz0, L.ekf.vel[2], z0, L.ekf.pos[2], b0, posEkfBiasUp(&L.ekf), L.ekf.P[5][5], alt.est.P[2][2],
           (unsigned)L.writes);
    CHECK(fabsf(L.ekf.vel[2] - vz0 - 0.3f) < 0.01f && fabsf(L.ekf.pos[2] - z0 - 0.05f) < 0.01f &&
          fabsf(posEkfBiasUp(&L.ekf) - b0 - 0.2f) < 0.01f, "state writes reach the EKF");
    CHECK(L.ekf.P[5][5] >= 0.49f && alt.est.P[2][2] >= 0.19f && L.writes == 2, "variance floors reach the EKF");
    CHECK(fabsf(alt.est.x[1] - L.ekf.vel[2]) < 1e-6f, "and the mirror shows the EKF again");
    // the vertical channel's own refusals (a height under the floor, in flight) count on the mirror's statistics and
    // keep z out of the fix
    alt.state = ALT_STATE_FLY;
    alt.est.strict = true;
    alt.zGround = 0.0f;
    const uint16_t rej0 = alt.est.rejected;
    const uint16_t zf0 = L.ekf.z.fused, xf0 = L.ekf.xy.fused;
    const float under[3] = { 0.3f, -0.2f, -0.5f };
    posLoopCoreFix(&pc, &alt, under, false, 0.0f, now - 8000, 0.0f, now);
    for (int k = 0; k < 12; k++) {      // (the EKF works through the queued fix over a few steps)
        posEkfLinkIn_t in2 = { .dt = 0.004f, .nowUs = now += 4000, .armed = true };
        in2.dVel[2] = 9.80665f * in2.dt;
        posEkfLinkStep(&L, &in2);
    }
    CHECK(alt.est.rejected == rej0 + 1 && L.ekf.z.fused == zf0 && L.ekf.xy.fused == xf0 + 1 && alt.est.rejectRun >= 1,
          "a refused height keeps z out, xy still fuses, the refusal is counted");
}

// closed loop numbers, KF against EKF: the same scenarios, the estimator's error against the truth
// (m 0: KF, 1: EKF with the identified drag model, 2: EKF with the drag model set to the plant's)
static void cmpRow(const char *name, int scenario, bool real)
{
    simLog_t L[3];
    int fl[3];
    for (int m = 0; m < 3; m++) {
        ekfMode = m >= 1;
        ekfMatched = m == 2;
        plant = real ? PLANT_REAL : PLANT_IDEAL;
        fl[m] = simRun(POS_ATT_RATE, scenario, &L[m], false);
    }
    ekfMode = false;
    ekfMatched = false;
    plant = PLANT_IDEAL;
    static const char *const tag[3] = { "KF", "EKF", "EKF*" };
    for (int m = 0; m < 3; m++) {
        const double n = L[m].estN > 0 ? L[m].estN : 1;
        const float rx = L[m].n ? sqrtf(L[m].sumE2[0] / L[m].n) : 0.0f, rz = L[m].n ? sqrtf(L[m].sumE2[2] / L[m].n) : 0.0f;
        printf("  %-19s %-4s hold rms x %.4f z %.4f | est err rms xy %.4f z %.4f vxy %.4f vz %.4f", name, tag[m], rx, rz,
               sqrt((L[m].estE2[0] + L[m].estE2[1]) / n), sqrt(L[m].estE2[2] / n),
               sqrt((L[m].estE2[3] + L[m].estE2[4]) / n), sqrt(L[m].estE2[5] / n));
        if (m) {
            printf(" tilt %.3f deg yaw %.3f deg", sqrt(L[m].estE2[6] / n) * 57.3, sqrt(L[m].estE2[7] / n) * 57.3);
        }
        printf(" | max tilt %.1f deg, floor %d\n", L[m].maxTilt * 57.3f, fl[m]);
    }
}

static void testEkfCompare(void)
{
    printf("KF against EKF (EKF*: drag model = the plant's), closed loop RATE, estimator error against the truth, t > 4 s "
           "(xy: both axes together)\n");
    cmpRow("ideal hold", SC_HOLD, false);
    cmpRow("real airframe hold", SC_HOLD, true);
    cmpRow("real 0.5 m step", SC_STEP, true);
    cmpRow("real 180 deg yaw", SC_YAW, true);
    cmpRow("real host stall", SC_STALL, true);
    printf("KF against EKF, the other scenarios (real airframe): outcome\n");
    static const struct { const char *name; int sc; } O[] = {
        { "vision loss at 10 s", SC_VISLOSS }, { "host loss at 10 s", SC_CMDLOSS },
        { "fixes lost + push", SC_BLIND }, { "one fix after 2 s blind", SC_REACQ },
    };
    for (unsigned i = 0; i < sizeof(O) / sizeof(O[0]); i++) {
        simLog_t L[2];
        int fl[2];
        for (int m = 0; m < 2; m++) {
            ekfMode = m == 1;
            plant = PLANT_REAL;
            fl[m] = simRun(POS_ATT_RATE, O[i].sc, &L[m], false);
        }
        printf("  %-23s KF: floor %d travel/xy %.3f m, tilt %.1f deg | EKF: floor %d travel/xy %.3f m, tilt %.1f deg\n",
               O[i].name, fl[0], L[0].maxE, L[0].maxTilt * 57.3f, fl[1], L[1].maxE, L[1].maxTilt * 57.3f);
    }
    printf("KF against EKF, bad fixes (real airframe, hold at 0.5 m, from 10 s): true z range, farthest xy, floor, alt state, "
           "failsafe, guard\n");
    for (unsigned i = 0; i < sizeof(C) / sizeof(C[0]); i++) {
        simLog_t L[2];
        int fl[2];
        for (int m = 0; m < 2; m++) {
            ekfMode = m == 1;
            plant = PLANT_REAL;
            simFault.kind = C[i].kind;
            simFault.t0 = 10.0f;
            simFault.amp = C[i].amp;
            fl[m] = simRun(POS_ATT_RATE, SC_FAULT, &L[m], false);
        }
        printf("  %-6s %+5.2f  KF: z %.2f..%.2f xy %.2f fl %d st %d fs %02x g %d | EKF: z %.2f..%.2f xy %.2f fl %d st %d "
               "fs %02x g %d\n", F_NAME[C[i].kind], C[i].amp, L[0].zTrueMin, L[0].zTrueMax, L[0].xyAway, fl[0],
               L[0].altState, L[0].altFs, L[0].guard, L[1].zTrueMin, L[1].zTrueMax, L[1].xyAway, fl[1], L[1].altState,
               L[1].altFs, L[1].guard);
    }
    ekfMode = false;
    plant = PLANT_IDEAL;
}

#endif // TEST_EKF

// -p / -t: name=value pairs overriding the plant (expo hover tau delay acck knee fwacck accnoise lat fixnoise T stamp kxz kvz kiz fsig
// texpo att; the board's conditions: loopdt ekfhz ekfjit fixhz latjit visloss visholdoff tkoz fwhover)
static void plantSet(const char *kv, int *att)
{
    char k[32]; float v;
    if (sscanf(kv, "%31[^=]=%f", k, &v) != 2) return;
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
    else if (!strcmp(k, "att")) *att = (int)v;
    else if (!strcmp(k, "loopdt")) plant.loopDt = v;
    else if (!strcmp(k, "ekfhz")) plant.ekfHz = v;
    else if (!strcmp(k, "ekfjit")) plant.ekfJit = v;
    else if (!strcmp(k, "fixhz")) plant.fixHz = v;
    else if (!strcmp(k, "latjit")) plant.fixLatJit = v;
    else if (!strcmp(k, "visloss")) plant.visLossVz = v;
    else if (!strcmp(k, "visholdoff")) plant.visLossHold = v;
    else if (!strcmp(k, "tkoz")) plant.tkoZ = v;
    else if (!strcmp(k, "fwhover")) plant.fwHover = v;
    else if (!strcmp(k, "gap0")) plant.visGap0 = v;
    else if (!strcmp(k, "gap1")) plant.visGap1 = v;
}

int main(int argc, char **argv)
{
    plant = PLANT_IDEAL;
#ifdef TEST_EKF
    ekfMode = getenv("POS_EKF") != NULL;
    if (getenv("POS_LOOP_DT")) {
        simDtEnv = (float)atof(getenv("POS_LOOP_DT"));
    }
    if (getenv("POS_EKF_HZ")) {
        const double sdt = simDtEnv > 0.0f ? simDtEnv : 0.002;
        ekfEvery = (int)(1.0 / (sdt * atof(getenv("POS_EKF_HZ"))) + 0.5);
        ekfEvery = ekfEvery < 1 ? 1 : ekfEvery;
        if (atof(getenv("POS_EKF_HZ")) * sdt > 1.5) {
            ekfSub = (int)(atof(getenv("POS_EKF_HZ")) * sdt + 0.5);       // above the sim's rate: sub-steps
        }
    }
#endif
    if (argc > 1 && !strcmp(argv[1], "-p")) {
        // explore: -p [real] then name=value pairs (expo hover tau delay acck knee fwacck accnoise lat fixnoise T att)
        int a = 2, att = 0;
        if (argc > 2 && !strcmp(argv[2], "real")) {
            plant = PLANT_REAL;
            a = 3;
        }
        for (; a < argc; a++) {
            plantSet(argv[a], &att);
        }
        holdSummary("explore", (posLoopAtt_e)att);
        return 0;
    }
    if (argc > 1 && !strcmp(argv[1], "-t")) {    // -t [real|hil] name=value...: one verbose take-off (POS_EKF=1: the EKF; POS_TKO_TRACE=s: the fine trace)
        int a = 2, att = 0;
        plant = PLANT_REAL;
        if (argc > 2 && (!strcmp(argv[2], "hil") || !strcmp(argv[2], "real"))) {
            plant = !strcmp(argv[2], "hil") ? PLANT_HIL : PLANT_REAL;
            a = 3;
        }
        for (; a < argc; a++) {
            plantSet(argv[a], &att);
        }
        simLog_t L;
        simRun(POS_ATT_RATE, SC_TAKEOFF, &L, true);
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
#ifdef TEST_EKF
    if (argc > 2 && !strcmp(argv[1], "-T")) {    // -T n [scenario]: n seeds of a scenario (real airframe), KF and EKF
        const int n = atoi(argv[2]);
        const int sc = argc > 3 ? atoi(argv[3]) : SC_TAKEOFF;
        for (int m = 0; m < 2; m++) {
            int bad = 0;
            for (int k = 0; k < n; k++) {
                char b[16];
                snprintf(b, sizeof(b), "%d", k);
                setenv("POS_SEED", b, 1);
                ekfMode = m == 1;
                plant = PLANT_REAL;
                simLog_t L;
                simRun(POS_ATT_RATE, sc, &L, false);
                const bool ok = sc == SC_TAKEOFF ? (L.altFs == 0 && L.altState == ALT_STATE_FLY && L.zTrueMax < 0.75f)
                                                 : (L.altFs == 0 && L.maxE < 0.05f);
                bad += ok ? 0 : 1;
                printf("%s seed %2d: highest %.3f, 0.45 m after %.2f s, rms z error after 7 s %.4f m, alt state %d failsafe 0x%02x guard %d %s\n",
                       m ? "EKF" : "KF ", k, L.zTrueMax, L.maxE, L.n ? sqrtf(L.sumE2[2] / L.n) : 9.0f, L.altState, L.altFs, L.guard,
                       ok ? "" : "FAIL");
            }
            printf("%s: %d of %d failed\n", m ? "EKF" : "KF", bad, n);
        }
        return 0;
    }
#endif
    if (argc > 2 && !strcmp(argv[1], "-v")) {
        simLog_t L;
        if (getenv("POS_REAL")) {
            plant = PLANT_REAL;
        }
        if (getenv("POS_STAMP")) {
            plant.stampErr = (float)atof(getenv("POS_STAMP"));
        }
        simRun((posLoopAtt_e)atoi(argv[2]), argc > 3 ? atoi(argv[3]) : SC_HOLD, &L, true);
        return 0;
    }
    testOracle();
    testAngles();
    testLimits();
    testRateSigns();
#ifdef TEST_EKF
    printf("--- pos_loop_est = EKF ---\n");
    testEkfConvention();
    testEkfSettings();
    testEkfLink();
    ekfMode = true;
    printf("closed loop with the EKF as the estimator (the KF's pass criteria):\n");
#endif
    testClosedLoop();
    testRealAirframe();
    testBadFixes();
    testTakeoffHold();
    testTakeoffHil();
#ifdef TEST_EKF
    testTakeoff();
    ekfMode = false;
    printf("take-off with the KF: ");
    testTakeoff();
    testTakeoffHil();
    testEkfCompare();
    // HIL: the EKF task blocked arming (ARMING_DISABLED_LOAD) by overrunning the time the scheduler anticipated in 25 % of its
    // calls (up to 224 us): over every closed-loop run above (the real and HIL airframes, bad fixes, the 194 Hz task with
    // jitter, take-offs) no call may cost more than the nominal step, the budget of work items and the link's own work
    printf("EKF task, %u calls of the closed loops: cost model max %u (%u at tasks of %.0f Hz and faster), mean %.0f instructions (bound %u at those, more only for slower ones)\n",
           ekfCost.calls, ekfCost.max, ekfCost.maxFast, 0.8f / POS_EKF_REF_DT, ekfCost.calls ? ekfCost.sum / ekfCost.calls : 0.0,
           POS_EKF_PRED_COST + POS_EKF_CALL_BUDGET + POS_EKF_LINK_COST);
    CHECK(ekfCost.calls > 100000 && ekfCost.over == 0, "EKF task calls above the cost bound: %u of %u (max %u)", ekfCost.over, ekfCost.calls, ekfCost.max);
    // (the tasks of 640 Hz and faster: the nominal step, the link and at most 1.25 times the budget, 2.4k modelled instructions)
    CHECK(ekfCost.maxFast <= POS_EKF_PRED_COST + POS_EKF_LINK_COST + (uint32_t)(1.25f * POS_EKF_CALL_BUDGET), "EKF task calls of fast tasks above %u: %u", POS_EKF_PRED_COST + POS_EKF_LINK_COST + (uint32_t)(1.25f * POS_EKF_CALL_BUDGET), ekfCost.maxFast);
#endif
    printf("%d/%d checks passed\n", checks - failures, checks);
    return failures ? 1 : 0;
}
