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
} simLog_t;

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

enum { SC_HOLD, SC_STEP, SC_YAW, SC_VISLOSS, SC_CMDLOSS, SC_STALL };

static int simRun(posLoopAtt_e att, int scenario, simLog_t *log, bool verbose)
{
    const float dt = 0.002f;
    unsigned seed = 11 + scenario;
    sim_t s;
    memset(&s, 0, sizeof(s));
    s.p[2] = 0.5f;
    s.hover = 0.42f;
    s.drag = 0.5f;
    s.yawOff = 0.6f;
    rotZYX(-0.6f + 0.0f, 0, 0, s.R);    // Betaflight earth frame: vision yaw 0 is Betaflight -0.6 (the sim's world is
                                        // Betaflight's; vision = Rz(yawOff) world)
    s.thr = s.hover;

    altLoopParams_t ap;
    altLoopParamsDefaults(&ap);
    ap.accThrK = 0.0f;
    static altLoopCore_t alt;
    altLoopCoreInit(&alt, &ap);
    posLoopParams_t pp;
    posLoopParamsDefaults(&pp);
    pp.att = att;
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
    const float T = scenario == SC_YAW ? 20.0f : 16.0f;
    int landed = 0;
    for (int n = 0; n * dt < T; n++) {
        const float t = n * dt;
        const uint32_t now = 1000000u + (uint32_t)(n * 2000);
        // ---- host
        bool linkOn = !(scenario == SC_CMDLOSS && t > 10.0f) && !(scenario == SC_STALL && t >= 10.0f && t < 10.4f);
        bool visOn = !(scenario == SC_VISLOSS && t > 10.0f) && linkOn;
        if (t > 0.5f) {
            engaged = true;
        }
        if (scenario == SC_STEP && t > 6.0f) {
            sp.p[0] = 0.5f;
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
                pend[npend][0] = t + 0.1f;
                pend[npend][1] = vx + 0.01f * nrand(&seed);
                pend[npend][2] = vy + 0.01f * nrand(&seed);
                pend[npend][3] = s.p[2] + 0.01f * nrand(&seed);
                pend[npend][4] = posLoopWrapPi(yawW + s.yawOff + 0.017f * nrand(&seed));
                pendCap[npend] = now;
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
        const float sfMag = 9.80665f * s.thr / s.hover;
        float sfW[3];       // specific force, world (= Betaflight earth)
        for (int i = 0; i < 3; i++) {
            sfW[i] = sfMag * s.R[i][2] - s.drag * s.v[i];
        }
        posLoopInput_t pin = { .dt = dt, .nowUs = now, .accE = { sfW[0], sfW[1] }, .stick = 0.0f, .armed = true,
                               .modeOk = true };
        memcpy(pin.R, s.R, sizeof(s.R));
        posLoopCoreUpdate(&pc, &alt, &pin);
        const altLoopInput_t ain = { .dt = dt, .nowUs = now, .accUp = sfW[2] - 9.80665f, .cosTilt = s.R[2][2],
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
            const float roll = atan2f(s.R[2][1], s.R[2][2]), pitch = 1.5707963f - acosf(-s.R[2][0]);
            wCmd[0] = 5.0f * (tr - roll);
            wCmd[1] = 5.0f * (tp - pitch);
            wCmd[2] = yr;
        }
        for (int i = 0; i < 3; i++) {
            ratePrev[i] += (wCmd[i] - ratePrev[i]) * dt / (0.03f + dt);
            s.w[i] = ratePrev[i];
        }
        rotate(s.R, s.w, dt);
        s.thr += (thrCmd - s.thr) * dt / (0.03f + dt);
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
        if (t > 4.0f && t < (scenario == SC_STALL ? 14.0f : 10.0f) && scenario != SC_STEP) {
            const float e[3] = { vx - sp.p[0], vy - sp.p[1], s.p[2] - sp.p[2] };
            for (int i = 0; i < 3; i++) {
                log->sumE2[i] += e[i] * e[i];
            }
            log->sx += vx; log->sy += vy; log->sxx += vx * vx; log->syy += vy * vy;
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
        if (verbose && (n % 500 == 0 || (getenv("POS_FINE") && t > 9.9f && t < 11.0f && n % 25 == 0))) {
            printf("  t %5.1f mode %d alt %d xyz %6.3f %6.3f %6.3f est %6.3f %6.3f yaw %6.2f off %5.2f thr %.3f\n", t,
                   pc.mode, alt.state, vx, vy, s.p[2], pc.est[0].x[0], pc.est[1].x[0], pc.yaw, pc.yawOffset, thrCmd);
        }
    }
    const float yawV = posLoopWrapPi(atan2f(s.R[1][0], s.R[0][0]) + s.yawOff);
    log->yawErrEnd = posLoopWrapPi(yawV - sp.yaw);
    if (log->n) {
        log->sdX = sqrtf(fmaxf(0, log->sxx / log->n - (log->sx / log->n) * (log->sx / log->n)));
        log->sdY = sqrtf(fmaxf(0, log->syy / log->n - (log->sy / log->n) * (log->sy / log->n)));
    }
    (void)holdX; (void)holdY;
    return landed;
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
    }
}

int main(int argc, char **argv)
{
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
    printf("%d/%d checks passed\n", checks - failures, checks);
    return failures ? 1 : 0;
}
