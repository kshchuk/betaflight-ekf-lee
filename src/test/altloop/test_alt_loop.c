/*
 * Host tests of the on-board vertical channel (src/main/flight/alt_loop_core.c): make -C src/test/altloop
 *
 * Unit checks of the estimator's delayed fusion and the hover thrust filter, then closed-loop runs against a 1-D
 * whoop: thrust ~ (motor output)^2, 20 ms motor lag, a floor, an accelerometer that reads low by 7.2 m/s^2 per unit
 * throttle above 0.31 plus vibration noise, vision fixes 60-120 ms late and a 25-60 ms host link that batches two
 * fixes per 50 ms frame (as pclink does).
 */

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "flight/alt_loop_core.h"

static int failures, checks;

#define CHECK(cond, ...) do { checks++; if (!(cond)) { failures++; printf("FAIL %s:%d: ", __FILE__, __LINE__); \
    printf(__VA_ARGS__); printf("\n"); } else if (verbose) { printf("ok   "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static bool verbose;
static uint64_t rng = 88172645463325252ull;

static double urand(void)
{
    rng ^= rng << 13;
    rng ^= rng >> 7;
    rng ^= rng << 17;
    return (double)(rng >> 11) * (1.0 / 9007199254740992.0);
}

static float grand(void)
{
    const double u1 = urand() + 1e-12, u2 = urand();
    return (float)(sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2));
}

/* ------------------------------------------------------------ unit checks */

static void testDelayedFix(void)
{
    altLoopParams_t p;
    altLoopParamsDefaults(&p);
    p.accThrK = 0.0f;
    altLoopCore_t c;
    altLoopCoreInit(&c, &p);
    // climb at a steady 0.5 m/s from 1 m with a perfect accelerometer; the filter starts at z = 0, vz = 0
    const float dt = 0.002f;
    uint32_t t = 1000000;
    float zTrue = 1.0f;
    for (int i = 0; i < 100; i++) {
        t += 2000;
        zTrue += 0.5f * dt;
        altLoopEstPredict(&c.est, &p, 0.0f, 0.0f, dt, t);
    }
    // a fix 150 ms old, of the true height then
    const uint32_t cap = t - 150000;
    const float zCap = zTrue - 0.5f * 0.150f;
    CHECK(altLoopCoreFix(&c, zCap, cap, 0.01f, t), "first fix taken");
    // first fix resets the height at the capture time and carries it forward (vz still unknown: 0)
    CHECK(fabsf(c.est.x[0] - zCap) < 1e-4f, "first fix resets height at capture time (%.4f vs %.4f)", c.est.x[0], zCap);
    // feed late fixes for 2 s: the present height and climb rate converge
    for (int i = 0; i < 1000; i++) {
        t += 2000;
        zTrue += 0.5f * dt;
        altLoopEstPredict(&c.est, &p, 0.0f, 0.0f, dt, t);
        if (i % 15 == 0) {
            altLoopCoreFix(&c, zTrue - 0.5f * 0.150f, t - 150000, 0.01f, t);
        }
    }
    CHECK(fabsf(c.est.x[0] - zTrue) < 0.01f, "present height from 150 ms old fixes: err %.4f m", c.est.x[0] - zTrue);
    CHECK(fabsf(c.est.x[1] - 0.5f) < 0.03f, "climb rate from late fixes: %.3f m/s", c.est.x[1]);
    CHECK(altLoopCoreFix(&c, 0.0f, t - 700000, 0.01f, t) == false, "fix older than the history rejected");
}

static void testBias(void)
{
    altLoopParams_t p;
    altLoopParamsDefaults(&p);
    altLoopCore_t c;
    altLoopCoreInit(&c, &p);
    // hovering still at 0.5 m, throttle 0.40, accelerometer reads 7.2 * 0.09 low plus a 0.3 m/s^2 offset
    uint32_t t = 1000000;
    double sz = 0, svz = 0;
    for (int i = 0; i < 5000; i++) {
        t += 2000;
        const float meas = -7.2f * (0.40f - 0.31f) + 0.3f + 0.5f * grand();
        altLoopEstPredict(&c.est, &p, meas, 0.40f, 0.002f, t);
        if (i % 15 == 0) {
            altLoopCoreFix(&c, 0.5f + 0.01f * grand(), t - 100000, 0.0f, t);
        }
        if (i >= 4500) {
            sz += c.est.x[0] / 500.0;
            svz += c.est.x[1] / 500.0;
        }
    }
    if (verbose) {
        printf("bias test: z %.4f vz %.4f b %.4f P %.2e %.2e %.2e\n", c.est.x[0], c.est.x[1], c.est.x[2], c.est.P[0][0],
               c.est.P[1][1], c.est.P[2][2]);
    }
    CHECK(fabsf(c.est.x[2] - 0.3f) < 0.05f, "accelerometer bias learnt: %.3f (0.3)", c.est.x[2]);
    CHECK(fabs(sz - 0.5) < 0.01 && fabs(svz) < 0.03, "still at 0.5 m (last 1 s mean): z %.3f vz %.3f", sz, svz);
}

static void testHover(void)
{
    altLoopParams_t p;
    altLoopParamsDefaults(&p);
    p.thrExpo = 2.0f;
    altLoopHover_t h = { .thr = 0.30f, .var = 0.01f, .accVar = 5.0f };
    // true hover 0.42: at thrust T the acceleration is g((T/0.42)^2 - 1)
    for (int i = 0; i < 1500; i++) {
        const float T = 0.42f + 0.03f * sinf(i * 0.05f);
        const float a = 9.80665f * (powf(T / 0.42f, 2.0f) - 1.0f) + 0.8f * grand();
        altLoopHoverFuse(&h, &p, a, T, 0.02f);
    }
    CHECK(fabsf(h.thr - 0.42f) < 0.01f, "hover thrust learnt from a 0.30 guess: %.3f (0.42)", h.thr);
}

/* -------------------------------------------------------- closed loop sim */

typedef struct {
    float hoverTrue;        // motor output that hovers
    float accK, accKnee;    // accelerometer offset
    float accNoise;         // m/s^2 per 1 kHz sample
    float accBias;
    float accVib;           // m/s^2: motor vibration amplitude (470 Hz)
    float visLatMin, visLatMax;     // s
    float linkMin, linkMax;         // s
    float visSigma;
    float visRate;          // Hz
    float visLossAt;        // s: vision stops (0 = never)
    float visLossZ, visLossZFor;    // m: vision stops when the craft first gets this high (0 = never), for s (0 = for good)
    float visGapFrom, visGapTo; // s: vision pauses (0 = never)
    float cmdLossAt;        // s: host stops (0 = never)
    float cmdGapFrom, cmdGapTo; // s: the host stalls, no frames (0 = never)
    float landAt;           // s: host commands landing (0 = never)
    float zRef;
    float duration;
    float holdFrom, holdTo; // statistics window
    float thrExpo;          // controller's model
    float skidRise;         // m: on the floor near lifting thrust the camera sees it this much higher (light on its skids)
    float hoverStart;       // the hover estimate left by an earlier attempt (0 = the boot's)
    float estBadFrom, estBadTo, estBadZ, estBadVz;  // s: the estimate is held at this height and climb rate (0 = never)
    float visStuckFor;      // s from the true lift-off: the camera still shows the floor (the VO lags the climb)
    int visRefuse;          // fixes the Mac's gate refuses after that
    float visLossAfter;     // s from the true lift-off: vision stops for good (0 = never)
} simCfg_t;

typedef struct {
    float zMean, zSd, zMax;
    float estErrSd;
    float hover;
    int liftoffs, touchdowns;
    float liftoffT, touchdownT, trueLiftT;
    float zPeakTakeoff, vzPeakTakeoff;
    float hoverLift;        // the hover thrust estimate just after the lift-off
    bool disarmed;
    float disarmT;
    float zAtEnd;
    uint8_t stateEnd;
    bool falseTouchdown;
    float zCut;             // m: the highest true height at which the motors were stopped (0: never in the air)
    float thrPeak;          // the highest throttle commanded
    float thrTakeoff0;      // the throttle the first take-off ramp started at
    float takeoffT;         // s: when it started
    float zAtLiftoff;       // m: the true height when the lift-off was called
    float thrAtLiftoff;
    uint8_t fsSeen;         // failsafe causes seen
    int falseLiftoffs;      // lift-offs of the accelerometer's that the camera did not confirm
} simResult_t;

#define MAXQ 64
typedef struct { float t; float z; uint32_t capUs; } fix_t;

static simResult_t runSim(const simCfg_t *s)
{
    altLoopParams_t p;
    altLoopParamsDefaults(&p);
    p.thrExpo = s->thrExpo;
    altLoopCore_t c;
    altLoopCoreInit(&c, &p);
    if (s->hoverStart > 0.0f) {
        c.hover.thr = s->hoverStart;
    }

    simResult_t r;
    memset(&r, 0, sizeof(r));
    const double dtSim = 0.001;
    float z = 0.0f, vz = 0.0f, motor = 0.0f, thrCmd = 0.0f;
    bool armed = true;
    fix_t visQ[MAXQ];          // fixes the Mac has (captured, waiting for the vision latency)
    int visN = 0;
    // host frames in flight: fixes + setpoint, delivered after the link delay
    typedef struct { float tDeliver; int nFix; fix_t fix[2]; bool engage, land; float zRef; } frame_t;
    frame_t link[MAXQ];
    int linkN = 0;
    fix_t ready[2];
    int readyN = 0;
    double nextVis = 0.5, nextFrame = 0.5;
    float lossZT = 0.0f;
    int refused = 0;
    float accSum = 0;
    int accN = 0;
    double sumZ = 0, sumZ2 = 0, sumE2 = 0;
    int nStat = 0;
    const uint32_t t0Us = 5000000;

    for (long k = 0; k * dtSim < s->duration; k++) {
        const float t = (float)(k * dtSim);
        const uint32_t nowUs = t0Us + (uint32_t)(k * 1000);
        // plant
        motor += (thrCmd - motor) * (float)(dtSim / (0.02 + dtSim));
        const float a = 9.80665f * (powf(motor / s->hoverTrue, 2.0f) - 1.0f);
        float sf;
        if (z <= 0.0f && a <= 0.0f) {
            sf = 9.80665f;
            if (vz < 0.0f) {
                sf += -vz / (float)dtSim * 0.2f;       // a soft impact: spread over ~5 samples
            }
            vz = vz < 0.0f ? vz * 0.8f : 0.0f;
            if (fabsf(vz) < 0.01f) {
                vz = 0.0f;
            }
            z = 0.0f;
        } else {
            vz += a * (float)dtSim;
            z += vz * (float)dtSim;
            sf = a + 9.80665f;
            if (z < 0.0f) {
                z = 0.0f;
            }
        }
        if (!armed) {
            if (thrCmd > 0.0f && z > r.zCut) {
                r.zCut = z;
            }
            thrCmd = 0.0f;
        }
        if (t < s->holdFrom && z > r.zPeakTakeoff) {
            r.zPeakTakeoff = z;
        }
        if (t < s->holdFrom && vz > r.vzPeakTakeoff) {
            r.vzPeakTakeoff = vz;
        }
        if (r.trueLiftT == 0.0f && z > 0.003f) {
            r.trueLiftT = t;
        }
        const float meas = sf - s->accK * fmaxf(0.0f, motor - s->accKnee) + s->accBias + s->accNoise * grand()
                           + s->accVib * sinf((float)(2.0 * M_PI * 470.0 * k * dtSim));
        accSum += meas - 9.80665f;
        accN++;

        // vision capture
        const bool gap = s->visGapTo > 0 && t >= s->visGapFrom && t < s->visGapTo;
        if (gap && t >= nextVis) {
            nextVis += 1.0 / s->visRate;
        }
        if (s->visLossZ > 0.0f && lossZT == 0.0f && z >= s->visLossZ) {
            lossZT = t;
        }
        const bool lossZ = lossZT > 0.0f && (s->visLossZFor <= 0.0f || t < lossZT + s->visLossZFor);
        if (lossZ && t >= nextVis) {
            nextVis += 1.0 / s->visRate;
        }
        const float zSkid = z <= 0.0f && motor > 0.7f * s->hoverTrue ? s->skidRise : 0.0f;
        const float sinceLift = r.trueLiftT > 0.0f ? t - r.trueLiftT : -1.0f;
        const bool stuck = s->visStuckFor > 0.0f && sinceLift >= 0.0f && sinceLift < s->visStuckFor;
        if (s->visStuckFor > 0.0f && sinceLift >= s->visStuckFor && refused < s->visRefuse && t >= nextVis) {
            refused++;
            nextVis += 1.0 / s->visRate;
        }
        if (s->visLossAfter > 0.0f && sinceLift >= s->visLossAfter && t >= nextVis) {
            nextVis += 1.0 / s->visRate;
        }
        if (!gap && !lossZ && t >= nextVis && (s->visLossAt <= 0 || t < s->visLossAt) && visN < MAXQ) {
            const float lat = s->visLatMin + (float)urand() * (s->visLatMax - s->visLatMin);
            visQ[visN++] = (fix_t){ t + lat, (stuck ? 0.0f : z) + zSkid + s->visSigma * grand(),
                                    nowUs + (uint32_t)(2000 * grand()) };
            nextVis += 1.0 / s->visRate;
        }
        // fixes become available to the Mac
        for (int i = 0; i < visN;) {
            if (visQ[i].t <= t) {
                if (readyN == 2) {
                    ready[0] = ready[1];
                    readyN = 1;
                }
                ready[readyN++] = visQ[i];
                visQ[i] = visQ[--visN];
            } else {
                i++;
            }
        }
        // the Mac sends a frame every 50 ms
        const bool stalled = s->cmdGapTo > 0 && t >= s->cmdGapFrom && t < s->cmdGapTo;
        if (t >= nextFrame && !stalled && (s->cmdLossAt <= 0 || t < s->cmdLossAt) && linkN < MAXQ) {
            frame_t f = { 0 };
            f.tDeliver = t + s->linkMin + (float)urand() * (s->linkMax - s->linkMin);
            f.nFix = readyN;
            memcpy(f.fix, ready, sizeof(ready));
            readyN = 0;
            f.engage = true;
            f.land = s->landAt > 0 && t >= s->landAt;
            f.zRef = s->zRef;
            link[linkN++] = f;
            nextFrame += 0.05;
        }
        for (int i = 0; i < linkN;) {
            if (link[i].tDeliver <= t) {
                altLoopCoreCommand(&c, link[i].engage, link[i].land, link[i].zRef, 0.0f, nowUs);
                for (int j = 0; j < link[i].nFix; j++) {
                    altLoopCoreFix(&c, link[i].fix[j].z, link[i].fix[j].capUs, 0.0f, nowUs);
                }
                link[i] = link[--linkN];
            } else {
                i++;
            }
        }
        // controller at 500 Hz
        if (k % 2 == 1) {
            const altLoopInput_t in = {
                .dt = 0.002f, .nowUs = nowUs, .accUp = accSum / accN, .cosTilt = 1.0f,
                .throttleRx = 0.0f, .rpm = 0.0f, .armed = armed, .modeOk = true, .rxFailsafe = false,
            };
            accSum = 0;
            accN = 0;
            const uint16_t lo = c.liftoffs, td = c.touchdowns;
            const altLoopState_e st0 = c.state;
            if (s->estBadTo > 0.0f && t >= s->estBadFrom && t < s->estBadTo) {
                c.est.x[0] = s->estBadZ;
                c.est.x[1] = s->estBadVz;
            }
            const float out = altLoopCoreUpdate(&c, &in);
            r.fsSeen |= c.failsafe;
            if (c.state == ALT_STATE_TAKEOFF && st0 != ALT_STATE_TAKEOFF && r.takeoffT == 0.0f) {
                r.thrTakeoff0 = out;
                r.takeoffT = t;
            }
            const float thrPrev = thrCmd;
            thrCmd = altLoopCoreActive(&c) ? out : 0.0f;
            r.thrPeak = fmaxf(r.thrPeak, thrCmd);
            if (thrPrev > 0.0f && thrCmd <= 0.0f && z > r.zCut) {
                r.zCut = z;
            }
            if (c.state == ALT_STATE_TAKEOFF && st0 == ALT_STATE_FLY) {
                r.falseLiftoffs++;
            }
            if (c.liftoffs > lo) {
                r.hoverLift = c.hover.thr;
                r.liftoffT = t;
                r.zAtLiftoff = z;
                r.thrAtLiftoff = out;
            }
            if (c.touchdowns != td) {
                r.touchdownT = t;
                if (z > 0.02f) {
                    r.falseTouchdown = true;
                }
            }
            if (getenv("ALT_TRACE") && k % 100 == 1 && t > atof(getenv("ALT_TRACE")) && t < atof(getenv("ALT_TRACE")) + 4.5f) {
                printf("t %.2f z %.3f vz %.3f | est z %.3f vz %.3f b %.2f | st %d fl 0x%02x fs %d g %d dv %.2f vi %.2f thr %.3f hov %.3f integ %.2f ct %.2f | zF %.3f vzF %.2f lift %.3f u %d fa %d\n",
                       t, z, vz, c.est.x[0], c.est.x[1], c.est.x[2], c.state, c.flags, c.failsafe, c.guard, c.dvLeak, c.vzImu, c.thrOut,
                       c.hover.thr, c.integ, c.contactTime, c.zFree, c.vzFree, c.thrLiftoff, c.takeoffUnsure, c.fixAbove);
            }
            if (c.disarmRequest && armed) {
                armed = false;
                r.disarmed = true;
                r.disarmT = t;
            }
            if (t >= s->holdFrom && t < s->holdTo) {
                sumZ += z;
                sumZ2 += (double)z * z;
                sumE2 += (double)(c.est.x[0] - z) * (c.est.x[0] - z);
                nStat++;
                if (fabsf(z - s->zRef) > r.zMax) {
                    r.zMax = fabsf(z - s->zRef);
                }
            }
        }
    }
    if (nStat) {
        r.zMean = (float)(sumZ / nStat);
        r.zSd = (float)sqrt(fmax(0.0, sumZ2 / nStat - (sumZ / nStat) * (sumZ / nStat)));
        r.estErrSd = (float)sqrt(sumE2 / nStat);
    }
    r.hover = c.hover.thr;
    r.liftoffs = c.liftoffs;
    r.touchdowns = c.touchdowns;
    r.zAtEnd = z;
    r.stateEnd = c.state;
    return r;
}

static simCfg_t baseCfg(void)
{
    return (simCfg_t){
        .hoverTrue = 0.42f, .accK = 9.0f, .accKnee = 0.29f, .accNoise = 1.5f, .accBias = 0.2f, .accVib = 5.0f,
        .visLatMin = 0.06f, .visLatMax = 0.12f, .linkMin = 0.025f, .linkMax = 0.06f, .visSigma = 0.01f,
        .visRate = 30.0f, .zRef = 0.33f, .duration = 40.0f, .holdFrom = 8.0f, .holdTo = 38.0f, .thrExpo = 1.0f,
    };
}

static void testHold(float thrExpo)
{
    simCfg_t s = baseCfg();
    s.thrExpo = thrExpo;
    const simResult_t r = runSim(&s);
    printf("hold (expo %.1f): z %.4f sd %.4f max|err| %.4f est err rms %.4f hover %.3f liftoff %.2f s, %d liftoffs, %d touchdowns\n",
           thrExpo, r.zMean, r.zSd, r.zMax, r.estErrSd, r.hover, r.liftoffT, r.liftoffs, r.touchdowns);
    CHECK(r.liftoffs == 1, "one lift-off (%d)", r.liftoffs);
    // the camera confirms the lift-off: its 85-180 ms delay plus two fixes 2 cm up
    CHECK(r.liftoffT >= r.trueLiftT && r.liftoffT < r.trueLiftT + 0.6f, "lift-off detected %.0f ms after the real one",
          1000.0f * (r.liftoffT - r.trueLiftT));
    CHECK(r.zPeakTakeoff < 0.33f + 0.08f, "take-off overshoot: peak %.3f m", r.zPeakTakeoff);
    CHECK(r.hoverLift == 0.40f, "a hover guess under the true hover is left alone at the lift-off (%.3f)", r.hoverLift);
    CHECK(r.touchdowns == 0, "no touchdown in the hold (%d)", r.touchdowns);
    CHECK(fabsf(r.zMean - 0.33f) < 0.01f, "hold 0.33 m: mean %.4f", r.zMean);
    CHECK(r.zSd <= 0.02f, "z sd %.4f <= 0.02", r.zSd);
    CHECK(fabsf(r.hover - 0.42f) < 0.03f, "hover thrust %.3f (0.42)", r.hover);
}

static void testLand(void)
{
    simCfg_t s = baseCfg();
    s.duration = 20.0f;
    s.landAt = 12.0f;
    s.holdFrom = 8.0f;
    s.holdTo = 12.0f;
    const simResult_t r = runSim(&s);
    printf("land: touchdown at %.2f s (land from 12.0), state %d, z %.3f, false %d\n", r.touchdownT, r.stateEnd,
           r.zAtEnd, r.falseTouchdown);
    CHECK(r.touchdowns == 1 && !r.falseTouchdown, "one real touchdown (%d)", r.touchdowns);
    CHECK(r.touchdownT > 12.5f && r.touchdownT < 15.0f, "touchdown %.2f s after the land command", r.touchdownT - 12.0f);
    CHECK(r.stateEnd == ALT_STATE_GROUND && r.zAtEnd < 1e-3f, "on the ground, GROUND");
}

// a vision gap in the air longer than the fix timeout: the failsafe landing starts, then flies on when the fixes return
static void testVisionGapAir(void)
{
    simCfg_t s = baseCfg();
    s.duration = 25.0f;
    s.visGapFrom = 12.0f;
    s.visGapTo = 14.0f;         // 2 s: past the 1.5 s fix timeout
    s.holdFrom = 18.0f;
    s.holdTo = 25.0f;
    const simResult_t r = runSim(&s);
    printf("vision gap 2 s in the air: touchdowns %d, disarmed %d, hold z %.3f sd %.4f\n", r.touchdowns, r.disarmed,
           r.zMean, r.zSd);
    CHECK(r.touchdowns == 0 && !r.disarmed && fabsf(r.zMean - 0.33f) < 0.01f,
          "a 2 s vision gap in the air: the landing stops when the fixes return, back to 0.33 m");
}

static void testVisionLoss(void)
{
    simCfg_t s = baseCfg();
    s.duration = 20.0f;
    s.visLossAt = 12.0f;
    s.holdFrom = 8.0f;
    s.holdTo = 12.0f;
    const simResult_t r = runSim(&s);
    printf("vision loss at 12 s: touchdown %.2f s, disarmed %d at %.2f s, z %.3f\n", r.touchdownT, r.disarmed,
           r.disarmT, r.zAtEnd);
    CHECK(r.touchdowns == 1 && !r.falseTouchdown, "failsafe landing touched down once");
    CHECK(r.disarmed && r.disarmT < 16.0f, "disarmed after the failsafe landing (%.2f s)", r.disarmT);
}

// a blind landing must come down whatever the bias error (the dead-reckoned climb rate drifts with it)
static void testBlindBias(void)
{
    const float biases[] = { -0.6f, -0.3f, 0.5f, 0.8f };
    for (unsigned i = 0; i < sizeof(biases) / sizeof(biases[0]); i++) {
        simCfg_t s = baseCfg();
        s.duration = 22.0f;
        s.visLossAt = 12.0f;
        s.accBias = biases[i];
        s.holdFrom = 8.0f;
        s.holdTo = 12.0f;
        const simResult_t r = runSim(&s);
        printf("vision loss, accelerometer bias %+.1f: touchdown %.2f s (%d, false %d), disarmed %d at %.2f\n", biases[i], r.touchdownT, r.touchdowns, r.falseTouchdown, r.disarmed, r.disarmT);
        CHECK(r.touchdowns == 1 && !r.falseTouchdown && r.disarmed && r.disarmT < 18.0f,
              "blind landing with bias %+.1f m/s^2 touches down and disarms", biases[i]);
    }
}

static void testLinkLoss(void)
{
    simCfg_t s = baseCfg();
    s.duration = 20.0f;
    s.cmdLossAt = 12.0f;
    s.holdFrom = 8.0f;
    s.holdTo = 12.0f;
    const simResult_t r = runSim(&s);
    printf("host link loss at 12 s: touchdown %.2f s, disarmed %d at %.2f s\n", r.touchdownT, r.disarmed, r.disarmT);
    CHECK(r.touchdowns == 1 && r.disarmed && r.disarmT < 16.0f, "link loss lands and disarms");
}

// the Mac's controller can stall 0.2-0.4 s under load: no frames, neither commands nor fixes
static void testHostStall(void)
{
    const float gaps[] = { 0.2f, 0.4f };
    for (unsigned i = 0; i < 2; i++) {
        simCfg_t s = baseCfg();
        s.duration = 20.0f;
        s.cmdGapFrom = 12.0f;
        s.cmdGapTo = 12.0f + gaps[i];
        s.holdFrom = 10.0f;
        s.holdTo = 20.0f;
        const simResult_t r = runSim(&s);
        printf("host stall %.1f s in the air: touchdowns %d, disarmed %d, state %d, hold z %.3f sd %.4f max %.3f\n",
               gaps[i], r.touchdowns, r.disarmed, r.stateEnd, r.zMean, r.zSd, r.zMax);
        // (0.04: in flight one fix moves the bias by at most dbFixMax, so it settles a little slower after the stall)
        CHECK(r.touchdowns == 0 && !r.disarmed && r.stateEnd == ALT_STATE_FLY && r.zMax < 0.04f,
              "a %.1f s host stall rides through", gaps[i]);
    }
}

// commands back within cmdRecover of a failsafe landing: it flies on (as after a vision gap)
static void testHostGapRecover(void)
{
    simCfg_t s = baseCfg();
    s.duration = 25.0f;
    s.cmdGapFrom = 12.0f;
    s.cmdGapTo = 13.4f;         // 1.4 s: the 0.8 s timeout starts a landing, the host is back 0.6 s into it
    s.holdFrom = 18.0f;
    s.holdTo = 25.0f;
    const simResult_t r = runSim(&s);
    printf("host gap 1.4 s in the air: touchdowns %d, disarmed %d, state %d, hold z %.3f\n", r.touchdowns, r.disarmed,
           r.stateEnd, r.zMean);
    CHECK(r.touchdowns == 0 && !r.disarmed && r.stateEnd == ALT_STATE_FLY && fabsf(r.zMean - 0.33f) < 0.01f,
          "a host back within cmd_recover: the landing stops, back to 0.33 m");
}

static void testTakeoffVisionGap(void)
{
    simCfg_t s = baseCfg();
    s.duration = 20.0f;
    s.visGapFrom = 0.9f;        // the take-off ramp starts ~0.6 s in (first fixes and commands at 0.5 s)
    s.visGapTo = 2.0f;
    s.holdFrom = 10.0f;
    s.holdTo = 20.0f;
    const simResult_t r = runSim(&s);
    printf("vision gap in the take-off: lift-off %.2f s, disarmed %d, hold z %.3f\n", r.liftoffT, r.disarmed, r.zMean);
    CHECK(!r.disarmed && r.liftoffs == 1 && r.liftoffT > 2.0f, "a vision gap while spooling up restarts the take-off");
    CHECK(fabsf(r.zMean - 0.33f) < 0.01f, "then holds 0.33 m (%.3f)", r.zMean);
}

// the hover thrust guess of a fresh boot (alt_loop_hover) well above what the craft needs, with the fixes as late as
// in the HIL runs (170-340 ms): it leaves the floor while the ramp is still below the guess. The accelerometer has to
// call the lift-off there too, or the ramp runs on until two late fixes show it and the craft shoots up at over 1 m/s,
// too fast for the camera (HIL 20261210 ff2..drop1r: VO lost at every take-off, one hit the ceiling)
static void testTakeoffHoverGuessHigh(void)
{
    const float hoverTrue[] = { 0.32f, 0.36f };
    for (unsigned i = 0; i < sizeof(hoverTrue) / sizeof(hoverTrue[0]); i++) {
        simCfg_t s = baseCfg();
        s.hoverTrue = hoverTrue[i];
        s.zRef = 0.24f;
        s.visLatMin = 0.10f;
        s.visLatMax = 0.20f;
        s.linkMin = 0.07f;
        s.linkMax = 0.14f;
        s.duration = 20.0f;
        s.holdFrom = 10.0f;
        s.holdTo = 20.0f;
        const simResult_t r = runSim(&s);
        printf("hover guess 0.40 for a true %.2f: lift-off seen %.0f ms late, take-off peak vz %.2f m/s, peak z %.3f, "
               "hold z %.3f, hover %.3f at the lift-off, %.3f\n", hoverTrue[i], 1000.0f * (r.liftoffT - r.trueLiftT),
               r.vzPeakTakeoff, r.zPeakTakeoff, r.zMean, r.hoverLift, r.hover);
        CHECK(fabsf(r.hoverLift / hoverTrue[i] - 1.0f) < 0.08f, "hover %.2f: the guess is cut to the thrust that lifted it (%.3f)",
              hoverTrue[i], r.hoverLift);
        CHECK(r.liftoffs == 1 && !r.disarmed, "hover %.2f: one lift-off (%d)", hoverTrue[i], r.liftoffs);
        // (0.5 and 0.34 m/s with the take-off 0.1 s earlier, before it waited for three fixes on the floor: the phase
        // of the fixes against the lift-off moves it by 0.1 m/s)
        CHECK(r.vzPeakTakeoff < 0.7f, "hover %.2f: the take-off stays slow enough for the camera (peak %.2f m/s)",
              hoverTrue[i], r.vzPeakTakeoff);
        CHECK(r.zPeakTakeoff < 0.24f + 0.12f, "hover %.2f: take-off overshoot: peak %.3f m", hoverTrue[i], r.zPeakTakeoff);
        CHECK(fabsf(r.zMean - 0.24f) < 0.015f, "hover %.2f: then holds 0.24 m (%.3f)", hoverTrue[i], r.zMean);
    }
}

// the fixes gone in the climb of the take-off (at 0.15 m, for good or for 1 s): the hover thrust and the climb rate are
// not settled, a hold on the estimate alone climbs away. Down at once under hover thrust, also when the fixes return
static void testTakeoffFixLoss(void)
{
    const struct { float hoverTrue, lossFor; } v[] = { { 0.42f, 0.0f }, { 0.32f, 0.0f }, { 0.36f, 0.0f }, { 0.42f, 1.0f },
                                                       { 0.32f, 1.0f } };
    for (unsigned i = 0; i < sizeof(v) / sizeof(v[0]); i++) {
        simCfg_t s = baseCfg();
        s.hoverTrue = v[i].hoverTrue;
        s.visLossZ = 0.15f;
        s.visLossZFor = v[i].lossFor;
        s.duration = 14.0f;
        s.holdFrom = 13.0f;
        s.holdTo = 14.0f;
        const simResult_t r = runSim(&s);
        printf("fixes gone at 0.15 m in the take-off (hover %.2f, %s): peak z %.3f, touchdown %.2f s, lift-offs %d, "
               "disarmed %d at %.2f, z at the end %.3f\n", v[i].hoverTrue, v[i].lossFor > 0.0f ? "back after 1 s" : "for good",
               r.zPeakTakeoff, r.touchdownT, r.liftoffs, r.disarmed, r.disarmT, r.zAtEnd);
        CHECK(r.zPeakTakeoff < 0.4f, "take-off fix loss, hover %.2f: no climb-away (peak %.3f m)", v[i].hoverTrue,
              r.zPeakTakeoff);
        CHECK(r.liftoffs == 1 && r.disarmed && r.zAtEnd < 0.01f && r.zCut < 0.02f,
              "take-off fix loss, hover %.2f: landed and disarmed, motors stopped at z %.3f", v[i].hoverTrue, r.zCut);
    }
}

// the host gone (no commands, no fixes) during the take-off, before or just after the true lift-off that the loop
// has not seen yet: the motors never stop in the air; it comes down blind, then the touchdown stops and disarms it
static void testTakeoffHostLoss(void)
{
    const float lossAt[] = { 0.9f, 1.2f, 1.5f, 1.8f, 1.9f, 2.0f };
    for (unsigned i = 0; i < sizeof(lossAt) / sizeof(lossAt[0]); i++) {
        simCfg_t s = baseCfg();
        s.duration = 12.0f;
        s.cmdLossAt = lossAt[i];
        s.holdFrom = 11.0f;
        s.holdTo = 12.0f;
        const simResult_t r = runSim(&s);
        printf("host loss at %.1f s in the take-off: true lift %.2f, peak z %.3f, lift-offs %d, touchdowns %d, "
               "disarmed %d at %.2f, motors stopped at z %.3f\n", lossAt[i], r.trueLiftT, r.zPeakTakeoff, r.liftoffs,
               r.touchdowns, r.disarmed, r.disarmT, r.zCut);
        CHECK(r.zCut < 0.01f, "host loss at %.1f s: the motors stop on the floor (z %.3f)", lossAt[i], r.zCut);
        CHECK(r.disarmed && r.zAtEnd < 0.01f, "host loss at %.1f s: down and disarmed", lossAt[i]);
        CHECK(r.zPeakTakeoff < 0.3f, "host loss at %.1f s: no climb-away (peak %.3f m)", lossAt[i], r.zPeakTakeoff);
    }
}

// the estimator in flight (strict, the 20261203 real flights): a step the vision makes is refused for good unless small
// and consistent; the gate does not open while it refuses; on the ground a run of refused fixes still resets; a throttle
// swing does not make the bias free
static int strictRun(altLoopEst_t *e, const altLoopParams_t *p, uint32_t *t, float z, float secs, float thr)
{
    int fused = 0;
    for (int n = 0; n < (int)(secs / 0.002f); n++) {
        altLoopEstPredict(e, p, 0.0f, thr, 0.002f, *t);
        *t += 2000;
        if (n % 17 == 0) {
            fused += altLoopEstFuse(e, p, z, *t - 100000, 0.0f, *t);
        }
    }
    return fused;
}

static void testStrictGate(void)
{
    altLoopParams_t p;
    altLoopParamsDefaults(&p);
    altLoopEst_t e;
    for (int strict = 0; strict < 2; strict++) {
        altLoopEstInit(&e, &p, 0.3f);
        uint32_t t = 1000000;
        strictRun(&e, &p, &t, 0.3f, 3.0f, 0.36f);
        e.strict = strict;
        const int big = strictRun(&e, &p, &t, 0.8f, 3.0f, 0.36f);
        printf("estimator %s: a 0.5 m step for 3 s: fused %d, estimate %.3f\n", strict ? "in flight" : "on the ground",
               big, e.x[0]);
        if (strict) {
            CHECK(big == 0 && fabsf(e.x[0] - 0.3f) < 0.15f, "in flight a 0.5 m vision step is never taken (dead reckoning)");
            const int back = strictRun(&e, &p, &t, 0.3f, 0.5f, 0.36f);
            CHECK(back > 10 && fabsf(e.x[0] - 0.3f) < 0.02f, "the vision back where it was is fused again");
            const int small = strictRun(&e, &p, &t, 0.43f, 1.0f, 0.36f);
            printf("estimator in flight: a consistent 0.13 m step: fused %d, estimate %.3f\n", small, e.x[0]);
            CHECK(small > 10 && fabsf(e.x[0] - 0.43f) < 0.02f, "a small consistent step is a new height");
            // throttle swings 0.2 <-> 0.5 every 0.1 s for 2 s: the offset model's variance must not free the bias
            for (int k = 0; k < 20; k++) {
                strictRun(&e, &p, &t, 0.43f, 0.1f, k & 1 ? 0.5f : 0.2f);
            }
            printf("estimator in flight: bias sigma after throttle swings %.3f m/s^2\n", sqrtf(e.P[2][2]));
            CHECK(sqrtf(e.P[2][2]) <= p.biasSigmaMax + 1e-4f, "throttle swings do not free the bias");
        } else {
            CHECK(big > 10 && fabsf(e.x[0] - 0.8f) < 0.02f, "on the ground a run of refused fixes still resets");
        }
    }
}


/* ------------------------------------------------- real flights (fixtures)
 *
 * Windows of the 20261203 real flights (the CSV files in src/test/altloop/real; one record per line: I the flown
 * estimate at the window start, T a tick, F a vision fix, C a host command) replayed open loop: the throttle and the state follow the log, the estimator and the guards run on the logged accelerometer
 * and vision fixes. What the guards must never do on a good hold, and must do in the bad event.
 */

#ifndef REAL_DIR
#define REAL_DIR "real"
#endif

typedef struct realRec_s {
    char kind;
    double t, a, b, c, d, e;    // T: t accUp thr cosTilt state hover; F: arrive z capture sigma; C: at engage land zRef vzFf
} realRec_t;

typedef struct realRun_s {
    double tGuard;              // first guard trip (FC s), -1 none
    int guard;
    double tTouch;              // first touchdown, -1 none
    double dvPeak;              // peak |dvLeak| in the air
    double tDvPeak;
    int ticks;
} realRun_t;

static bool loadReal(const char *name, realRec_t **rec, int *n, double init[7])
{
    char path[256];
    snprintf(path, sizeof(path), "%s/%s.csv", REAL_DIR, name);
    FILE *f = fopen(path, "r");
    if (!f) {
        snprintf(path, sizeof(path), "src/test/altloop/%s/%s.csv", REAL_DIR, name);
        f = fopen(path, "r");
    }
    if (!f) {
        return false;
    }
    int cap = 4096;
    realRec_t *r = malloc(cap * sizeof(*r));
    int k = 0;
    char line[256];
    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '#') {
            continue;
        }
        if (line[0] == 'I') {
            sscanf(line, "I,%lf,%lf,%lf,%lf,%lf,%lf,%lf", &init[0], &init[1], &init[2], &init[3], &init[4], &init[5], &init[6]);
            continue;
        }
        if (k == cap) {
            cap *= 2;
            r = realloc(r, cap * sizeof(*r));
        }
        realRec_t *q = &r[k];
        memset(q, 0, sizeof(*q));
        q->kind = line[0];
        if (sscanf(line + 2, "%lf,%lf,%lf,%lf,%lf,%lf", &q->t, &q->a, &q->b, &q->c, &q->d, &q->e) >= 4) {
            k++;
        }
    }
    fclose(f);
    *rec = r;
    *n = k;
    return true;
}

// init: t, z, vz, bias, hover, thr, zGround (the flown estimate at the window start)
static bool replayReal(const char *name, const altLoopParams_t *pp, realRun_t *out)
{
    realRec_t *rec;
    int n;
    double init[7] = { 0 };
    if (!loadReal(name, &rec, &n, init)) {
        return false;
    }
    static altLoopCore_t c;
    altLoopCoreInit(&c, pp);
    c.hover.thr = (float)init[4];
    altLoopEstInit(&c.est, &c.p, (float)init[1]);
    c.est.x[1] = (float)init[2];
    c.est.x[2] = (float)init[3];
    c.est.P[0][0] = 0.02f * 0.02f;
    c.est.P[1][1] = 0.05f * 0.05f;
    c.est.P[2][2] = 0.1f * 0.1f;
    c.est.initialised = true;
    c.biasSlow = (float)init[3];
    c.thrLag = c.thrOut = (float)init[5];
    c.zGround = c.zFloorFix = (float)init[6];
    memset(out, 0, sizeof(*out));
    out->tGuard = out->tTouch = -1.0;
    bool first = true;
    uint32_t lastUs = 0;
    uint16_t td = 0;
    for (int i = 0; i < n; i++) {
        const realRec_t *q = &rec[i];
        const uint32_t us = (uint32_t)llround(q->t * 1e6);
        if (q->kind == 'F') {
            altLoopCoreFix(&c, (float)q->a, (uint32_t)llround(q->b * 1e6), (float)q->c, us);
        } else if (q->kind == 'C') {
            altLoopCoreCommand(&c, q->a > 0.5, q->b > 0.5, (float)q->c, (float)q->d, us);
        } else if (q->kind == 'T') {
            if (first) {
                c.est.lastFixUs = c.est.lastFixCapUs = (uint32_t)llround(init[0] * 1e6);
                c.state = (altLoopState_e)(int)q->d;
            }
            const float dt = first ? 0.01f : fminf(fmaxf((float)(us - lastUs) * 1e-6f, 0.0005f), 0.02f);
            first = false;
            lastUs = us;
            const altLoopInput_t in = { .dt = dt, .nowUs = us, .accUp = (float)q->a, .cosTilt = (float)q->c,
                                        .throttleRx = (float)q->b, .rpm = 0, .armed = true, .modeOk = true, .rxFailsafe = false };
            altLoopCoreUpdate(&c, &in);
            out->ticks++;
            if (out->tTouch < 0.0 && c.touchdowns != td) {
                out->tTouch = q->t;
            }
            td = c.touchdowns;
            if (out->tGuard < 0.0 && c.guard != ALT_GUARD_NONE) {
                out->tGuard = q->t;
                out->guard = c.guard;
            }
            if ((c.state == ALT_STATE_FLY || c.state == ALT_STATE_LAND) && fabs(c.dvLeak) > out->dvPeak) {
                out->dvPeak = fabs(c.dvLeak);
                out->tDvPeak = q->t;
            }
            // open loop: the state, the throttle and the hover thrust it had learnt are the log's
            if ((int)c.state != (int)q->d) {
                c.state = (altLoopState_e)(int)q->d;
                c.stateTime = c.contactTime = c.impactTime = c.blindTime = 0.0f;
            }
            c.thrOut = (float)q->b;
            c.hover.thr = (float)q->e;
        }
    }
    free(rec);
    return true;
}

// the shipped defaults on the airframe's accelerometer model, in the 2.21 m room; guardDvAcc >= 0 overrides the vote
static altLoopParams_t realParams(float guardDvAcc)
{
    altLoopParams_t p;
    altLoopParamsDefaults(&p);
    p.accThrK = 7.2f;
    p.ceiling = 2.21f;
    if (guardDvAcc >= 0.0f) {
        p.guardDvAcc = guardDvAcc;
    }
    return p;
}

// good holds: the accelerometer of this airframe disagrees with good vision by up to 0.92 m/s of dvLeak while the
// thrust sits at hover. The thrust's vote keeps the guard quiet; without it (guardDvAcc 0, the old rule) the same data
// trips DISAGREE, so the fixture does show the false trip
static void testRealHold(const char *name, const char *what)
{
    realRun_t r, o;
    const altLoopParams_t p = realParams(-1.0f);
    const altLoopParams_t p0 = realParams(0.0f);
    if (!replayReal(name, &p, &r) || !replayReal(name, &p0, &o)) {
        CHECK(false, "real fixture %s found", name);
        return;
    }
    printf("real %s: %d ticks, peak |dvLeak| %.2f m/s at %.2f s; guard trip %s (old rule: %s)\n", what, r.ticks, r.dvPeak,
           r.tDvPeak, r.tGuard < 0.0 ? "none" : "YES", o.tGuard < 0.0 ? "none" : "DISAGREE");
    CHECK(r.tGuard < 0.0, "real %s: no guard trips on a good hold (guard %d at %.2f s)", what, r.guard, r.tGuard);
    CHECK(o.tGuard > 0.0 && o.guard == ALT_GUARD_DISAGREE,
          "real %s: without the thrust's vote the same data trips DISAGREE (the fixture reproduces the false trip)", what);
    CHECK(r.dvPeak > 0.40f, "real %s: the accelerometer disagrees with the fixes by %.2f m/s", what, r.dvPeak);
}

// the 030646 bad event: the vision zigzags, the quad climbs into the ceiling (contact at 243.84 s). A guard must have
// caught it before (the replay's CLIMB trips 0.8 s ahead)
static void testRealBadEvent(void)
{
    realRun_t r;
    const altLoopParams_t p = realParams(-1.0f);
    if (!replayReal("bad", &p, &r)) {
        CHECK(false, "real fixture bad found");
        return;
    }
    printf("real bad event (030646): first guard %d at %.2f s (ceiling contact 243.84 s)\n", r.guard, r.tGuard);
    CHECK(r.tGuard > 0.0 && r.tGuard < 243.84 - 0.3, "real bad event: a guard trips %.2f s before the ceiling contact",
          243.84 - r.tGuard);
}

// 201850 engagement 3: vision lost, blind landing. The quad hit the floor at 161.66 s (the impact spike); the
// estimate was still at about -1 m/s, the flown firmware never called it down and the motors ran at 92 % of hover on
// the floor until the host let go 2.6 s later
static void testRealBlindLanding(void)
{
    realRun_t r;
    const altLoopParams_t p = realParams(-1.0f);
    if (!replayReal("eng3", &p, &r)) {
        CHECK(false, "real fixture eng3 found");
        return;
    }
    printf("real blind landing (201850 eng 3): touchdown at %.3f s (floor impact 161.66 s)\n", r.tTouch);
    CHECK(r.tTouch >= 161.66 && r.tTouch < 161.66 + 0.3, "real blind landing: touchdown %.3f s after the impact",
          r.tTouch - 161.66);
}

static void testRealFlights(void)
{
    testRealHold("g2", "030646 hold 2 (dvLeak peak)");
    testRealHold("g3", "030646 hold 3 (old trips)");
    testRealHold("eng1", "201850 engagement 1 (false landing)");
    testRealBadEvent();
    testRealBlindLanding();
}

// 20261211_083544, battery A (weak): the ramp reached 0.31-0.38 with the skids 14 mm up in the camera, the accelerometer
// (reading a climb on the floor with the motors on) and the thrust called the lift-off, the hover guess was cut to 0.30
// and then learnt down to 0.23-0.27 on the floor, and the next attempt started from that. Here the craft needs 0.50
// against the 0.40 guess and the accelerometer has half the offset the model takes out (a fake climb of ~0.5 m/s^2)
static void testTakeoffWeakBattery(void)
{
    simCfg_t s = baseCfg();
    s.hoverTrue = 0.50f;
    s.accK = 4.0f;
    s.skidRise = 0.014f;
    s.zRef = 0.24f;
    s.duration = 20.0f;
    s.holdFrom = 12.0f;
    s.holdTo = 20.0f;
    s.hoverStart = 0.27f;       // what the failed attempt before left
    const simResult_t r = runSim(&s);
    printf("weak battery (true hover 0.50, fake accelerometer climb, skids 14 mm up): ramp from %.3f, %d lift-off(s) taken "
           "back, called at %.2f s (true %.2f s) at z %.3f m and thrust %.3f, hover %.3f there, %.3f at the end, hold z %.3f, "
           "peak %.3f\n", r.thrTakeoff0, r.falseLiftoffs, r.liftoffT, r.trueLiftT, r.zAtLiftoff, r.thrAtLiftoff, r.hoverLift,
           r.hover, r.zMean, r.zPeakTakeoff);
    CHECK(fabsf(r.thrTakeoff0 - 0.6f * 0.40f) < 0.01f, "a new attempt starts from the configured guess, not the last one's (%.3f)",
          r.thrTakeoff0);
    CHECK(r.liftoffs == 1 && r.liftoffT > r.trueLiftT && r.zAtLiftoff > 0.02f && r.falseLiftoffs <= 1,
          "no lift-off on the floor that stays: called at z %.3f m, %.2f s after the true one, %d taken back", r.zAtLiftoff,
          r.liftoffT - r.trueLiftT, r.falseLiftoffs);
    CHECK(r.thrAtLiftoff > 0.47f, "the ramp went on to the thrust that lifts it (%.3f)", r.thrAtLiftoff);
    CHECK(r.hoverLift >= 0.40f - 1e-6f, "the hover guess is not cut under what lifted it (%.3f)", r.hoverLift);
    CHECK(!r.disarmed && r.fsSeen == 0 && fabsf(r.zMean - 0.24f) < 0.02f && r.zPeakTakeoff < 0.24f + 0.15f,
          "then holds 0.24 m (%.3f, peak %.3f, failsafe 0x%02x)", r.zMean, r.zPeakTakeoff, r.fsSeen);

    // a guess far too high is cut at the lift-off, but never under 0.75 of the configured one
    s = baseCfg();
    s.hoverTrue = 0.29f;
    s.zRef = 0.24f;
    s.duration = 6.0f;
    s.holdFrom = 5.0f;
    s.holdTo = 6.0f;
    const simResult_t q = runSim(&s);
    printf("true hover 0.29 against the 0.40 guess: hover %.3f at the lift-off, peak %.3f m\n", q.hoverLift, q.zPeakTakeoff);
    CHECK(q.liftoffs == 1 && q.hoverLift >= 0.30f - 1e-6f && q.hoverLift < 0.40f, "the cut stops at 0.75 of the guess (%.3f)",
          q.hoverLift);

    // it cannot lift at all (needs 0.75: over the ramp's ceiling of 1.5 x the guess): the motors stop, latched
    s = baseCfg();
    s.hoverTrue = 0.75f;
    s.accK = 0.0f;
    s.skidRise = 0.014f;
    s.duration = 24.0f;
    s.holdFrom = 23.0f;
    s.holdTo = 24.0f;
    const simResult_t n = runSim(&s);
    printf("cannot lift (needs 0.75): peak thrust %.3f, lift-offs %d, disarmed %d at %.2f s (take-off from %.2f s), failsafe 0x%02x\n",
           n.thrPeak, n.liftoffs, n.disarmed, n.disarmT, n.takeoffT, n.fsSeen);
    CHECK(n.liftoffs == 0 && n.thrPeak >= 0.55f && n.thrPeak <= 0.60f + 1e-4f, "no lift-off, the ramp held its ceiling (%.3f)",
          n.thrPeak);
    CHECK(n.disarmed && (n.fsSeen & ALT_FS_GUARD) && n.disarmT - n.takeoffT < 20.0f && n.zAtEnd == 0.0f,
          "the take-off gives up: motors stopped and disarmed %.1f s into it", n.disarmT - n.takeoffT);
}

// 20261211_083544 after the battery swap: the take-off was accepted on an estimate at -32 m sinking at 28 m/s, every fix
// refused. No take-off unless the estimate is at rest on the floor the fixes show
// The camera late at the take-off (HIL 20261211 fix2a turn1: the VO showed the floor for 0.5 s into the climb, the Mac's
// gate then refused four fixes, and the fixes stopped): the lift-off was taken back at 0.5 m, the ramp and a hover guess
// learnt in the climb took it to the ceiling. A lift-off the camera has not confirmed, taken back or not, must not climb
// away: under 0.4 m with the camera 0.5 s late, bounded with it 1 s late. (A camera that shows the floor for longer than
// that in a climb is a weak battery's picture, where the ramp has to go on: the accelerometer alone slows that, no more)
static void testTakeoffCameraLate(void)
{
    const struct { float hoverTrue, stuck, lossAfter; int refuse; float peakMax; } v[] = {
        { 0.333f, 0.5f, 0.0f, 4, 0.4f }, { 0.333f, 0.5f, 0.9f, 4, 0.4f }, { 0.42f, 0.5f, 0.9f, 4, 0.4f },
        { 0.30f, 0.5f, 0.9f, 4, 0.4f }, { 0.333f, 1.0f, 0.0f, 4, 0.6f }, { 0.333f, 1.0f, 1.4f, 4, 0.6f },
        { 0.42f, 1.0f, 1.4f, 4, 0.6f }, { 0.30f, 1.0f, 1.4f, 4, 0.6f },
    };
    for (unsigned n = 0; n < 6 * sizeof(v) / sizeof(v[0]); n++) {       // (each six times: the noise decides a lot here)
        const unsigned i = n % (sizeof(v) / sizeof(v[0]));
        simCfg_t s = baseCfg();
        s.hoverTrue = v[i].hoverTrue;
        s.zRef = 0.20f;
        s.visStuckFor = v[i].stuck;
        s.visRefuse = v[i].refuse;
        s.visLossAfter = v[i].lossAfter;
        s.duration = 16.0f;
        s.holdFrom = 10.0f;
        s.holdTo = 16.0f;
        const simResult_t r = runSim(&s);
        printf("camera late (hover %.3f, on the floor for %.1f s of the climb, %d fixes refused, %s): peak z %.3f at up to "
               "%.2f m/s, %d taken back, lift-offs %d, hover %.3f, failsafe 0x%02x, disarmed %d, z at the end %.3f\n",
               v[i].hoverTrue, v[i].stuck, v[i].refuse, v[i].lossAfter > 0.0f ? "then no fixes" : "then good fixes",
               r.zPeakTakeoff, r.vzPeakTakeoff, r.falseLiftoffs, r.liftoffs, r.hover, r.fsSeen, r.disarmed, r.zAtEnd);
        CHECK(r.zPeakTakeoff < v[i].peakMax, "camera late %u: no climb-away (peak %.3f m)", i, r.zPeakTakeoff);
        const bool down = r.disarmed && r.zAtEnd < 0.01f && r.zCut < 0.05f;
        if (v[i].lossAfter > 0.0f) {
            CHECK(down, "camera late %u: down, motors stopped at z %.3f", i, r.zCut);
        } else {
            // (fixes that jump from the floor to 0.3 m may be refused: then it lands)
            CHECK(down || (!r.disarmed && fabsf(r.zMean - 0.20f) < 0.03f), "camera late %u: holds 0.20 m (%.3f) or lands", i,
                  r.zMean);
        }
    }
}

static void testTakeoffNeedsEstimate(void)
{
    struct { float z, vz; const char *what; } v[] = {
        { -3.0f, 0.0f, "3 m under the fixes" }, { 0.0f, -2.0f, "sinking at 2 m/s" }, { 0.0f, 0.0f, "not a number" },
    };
    const uint32_t nanBits = 0x7fc00000u;       // (not the NAN macro: the fast-math build refuses it)
    memcpy(&v[2].z, &nanBits, sizeof(nanBits));
    for (unsigned i = 0; i < sizeof(v) / sizeof(v[0]); i++) {
        simCfg_t s = baseCfg();
        s.duration = 4.0f;
        s.holdFrom = 3.9f;
        s.holdTo = 4.0f;
        s.estBadFrom = 0.3f;        // from before the engage (the first frames at 0.5 s) on
        s.estBadTo = 9.0f;
        s.estBadZ = v[i].z;
        s.estBadVz = v[i].vz;
        const simResult_t r = runSim(&s);
        printf("estimate %s on the floor: state %d, peak thrust %.3f\n", v[i].what, r.stateEnd, r.thrPeak);
        CHECK(r.stateEnd == ALT_STATE_GROUND && r.thrPeak == 0.0f && r.liftoffs == 0, "no take-off on an estimate %s",
              v[i].what);
    }
    // (the filter of these tests takes the height back from the fixes and its climb rate from the floor: then it goes)
    // (its bias is off by then too: the accelerometer calls a lift-off on the floor, which is taken back after 2 s)
    simCfg_t s = baseCfg();
    s.duration = 18.0f;
    s.holdFrom = 13.0f;
    s.holdTo = 18.0f;
    s.estBadFrom = 0.3f;
    s.estBadTo = 2.0f;
    s.estBadZ = -3.0f;
    s.estBadVz = -2.0f;
    const simResult_t r = runSim(&s);
    printf("estimate 3 m under the fixes and sinking at 2 m/s until 2 s: take-off at %.2f s, hold z %.3f\n", r.takeoffT, r.zMean);
    CHECK(r.takeoffT > 2.0f && r.takeoffT < 4.0f && r.liftoffs == 1 && fabsf(r.zMean - 0.33f) < 0.01f && !r.disarmed,
          "the take-off waits for the estimate, then flies (%.2f s, z %.3f)", r.takeoffT, r.zMean);
}

int main(int argc, char **argv)
{
    verbose = argc > 1 && !strcmp(argv[1], "-v");
    testDelayedFix();
    testBias();
    testHover();
    testHold(1.0f);
    testHold(2.0f);
    testLand();
    testTakeoffVisionGap();
    testStrictGate();
    testVisionGapAir();
    testVisionLoss();
    testLinkLoss();
    testHostStall();
    testHostGapRecover();
    testTakeoffHostLoss();
    testTakeoffHoverGuessHigh();
    testTakeoffFixLoss();
    testTakeoffWeakBattery();
    testTakeoffCameraLate();
    testTakeoffNeedsEstimate();
    testBlindBias();
    testRealFlights();
    printf("%d/%d checks passed\n", checks - failures, checks);
    return failures ? 1 : 0;
}
