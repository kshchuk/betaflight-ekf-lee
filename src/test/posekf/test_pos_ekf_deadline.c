/*
 * Host test of the EKF task's deadline gate (pos_ekf_core.c, POS_EKF_CYCLES): the cycle counter is a fake, and the deadline is such
 * that the cheap items (the covariance slices) always fit and the big ones (the fix stages, the covariance update) never do. Before
 * the gate counted per item, the cheap items that ran in every call reset the "held back" count of the big one, so a fix stage
 * starved for good (HIL 2026-12-10: `fused` froze at 51 after the first fixes, then the FIX failsafe). Run as: make -C src/test/posekf
 */
#define main posEkfSuiteMain
#include "test_pos_ekf.c"
#undef main

static uint32_t fakeCycles;
uint32_t posEkfTestCycles(void) { return fakeCycles; }

typedef struct {
    int queued, fused, fusedFirst30, fusedLast30, cuts, dropped, rejected, posMm;
    double maxDelay;            // the largest delay of a fused fix (capture to fusion) from 2 s on
} dlOut_t;

// 60 s hover at dt = 1.25 ms (the firmware's task period) with vision fixes, 80 ms old when they arrive: every `period` s, and when
// `burst` is set every 8th one is held back and delivered with the two after it (three fixes in one call)
static void deadlineRun(uint32_t deadlineCycles, double period, bool burst, dlOut_t *o)
{
    const double dt = 0.00125;
    posEkfParams_t prm;
    posEkfParamsDefaults(&prm);
    hov_t h;
    hovInit(&h, &prm);
    h.in.dt = (float)dt;
    h.in.dVel[2] = (float)(G0 * dt);
    h.in.airborne = true;
    h.in.strict = h.in.strictZ = true;
    h.in.upValid = true;
    h.in.upBody[2] = 1.0f;
    h.in.t0Cycles = 0;
    h.in.deadlineCycles = deadlineCycles;
    rng_t rg = rngSeed(77);
    memset(o, 0, sizeof(*o));
    double t = 0, nextFix = 0.1;
    int k = 0, held = 0, fusedAt30 = -1;
    uint32_t us = 0, capHeld[3];
    uint16_t seq = 0;
    while (t < 60.0) {
        t += dt;
        us += (uint32_t)lround(dt * 1e6);
        h.in.nowUs = us;
        posEkfPredict(&h.e, &h.in);
        if (t >= 30.0 && fusedAt30 < 0) {
            fusedAt30 = h.e.xy.fused;
        }
        if (h.e.fixSeq != seq) {
            seq = h.e.fixSeq;
            if (t > 2.0) {
                o->maxDelay = fmax(o->maxDelay, h.e.xy.lastFixDelay);
            }
        }
        if (t >= nextFix) {
            nextFix += period;
            const uint32_t cap = us - 80000;
            const bool hold = burst && (k % 8 == 0 || (held > 0 && held < 3));
            if (hold) {
                capHeld[held++] = cap;
            }
            if (!hold || held == 3) {
                const int n = hold ? 3 : 1;
                for (int i = 0; i < n; i++) {
                    const float p[3] = { (float)(0.01 * nrand(&rg)), (float)(0.01 * nrand(&rg)), (float)(1.0 + 0.01 * nrand(&rg)) };
                    o->queued += posEkfFix(&h.e, p, false, 0.0f, hold ? capHeld[i] : cap, 0.0f, us);
                }
                held = 0;
            }
            k++;
        }
    }
    o->fused = h.e.xy.fused;
    o->fusedFirst30 = fusedAt30;
    o->fusedLast30 = h.e.xy.fused - fusedAt30;
    o->cuts = h.e.deadlineCuts;
    o->dropped = h.e.fixDropped;
    o->rejected = h.e.xy.rejected + h.e.z.rejected;
    o->posMm = (int)lround(1000.0 * hypot(h.e.pos[0], h.e.pos[1]));
}

static void testDeadlineGate(void)
{
    // mode 0: no deadline (the reference); 1: 1000 cycles = items of up to 500 instructions fit, none of the fix stages
    static const struct { double period; bool burst; const char *name; } cases[2] = {
        { 0.3, false, "3.3 Hz" }, { 1.0 / 30.0, true, "30 Hz bursts" } };
    for (int v = 0; v < 2; v++) {
        dlOut_t ref, o;
        deadlineRun(0u, cases[v].period, cases[v].burst, &ref);
        deadlineRun(1000u, cases[v].period, cases[v].burst, &o);
        printf("   deadline gate, fixes %s: no deadline: %d queued, %d fused, %d dropped, %d rejected, delay max %.3f s, position %d mm\n"
               "      deadline 1000 cycles: %d queued, %d fused (%d in the last 30 s), %d cuts, %d dropped, %d rejected, delay max %.3f s, position %d mm\n",
               cases[v].name, ref.queued, ref.fused, ref.dropped, ref.rejected, ref.maxDelay, ref.posMm,
               o.queued, o.fused, o.fusedLast30, o.cuts, o.dropped, o.rejected, o.maxDelay, o.posMm);
        CHECK(o.cuts > 0, "%s: the deadline never held an item back, the test does not exercise the gate", cases[v].name);
        // fused grows steadily: as much in the last 30 s as in the first, and most of what it does without the deadline (a fix the
        // queue replaced by a newer one is dropped, the deadline slows the covariance step the fixes follow)
        CHECK(o.fusedLast30 >= 0.8 * o.fusedFirst30 && o.fusedLast30 >= 0.6 * ref.fusedLast30 && o.fusedLast30 >= 90,
              "%s: the fixes starve: %d fused in the first 30 s, %d in the last (%d without the deadline)", cases[v].name,
              o.fusedFirst30, o.fusedLast30, ref.fusedLast30);
        CHECK(o.maxDelay < 0.25 && o.rejected <= 2 && o.posMm < 30, "%s: fix delay %.3f s, %d rejected, position %d mm", cases[v].name, o.maxDelay, o.rejected, o.posMm);
        CHECK(v == 1 || o.dropped == 0, "%s: %d dropped", cases[v].name, o.dropped);
    }
}

int main(void)
{
    testDeadlineGate();
    printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
