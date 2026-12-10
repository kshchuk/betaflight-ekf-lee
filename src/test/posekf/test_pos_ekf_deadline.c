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

// 60 s hover at dt, fixes at 3.3 Hz: how many were queued, how many the filter fused (xy) after the first 5 s, and in the last 30 s
static void deadlineRun(double dt, uint32_t deadlineCycles, int out[6])
{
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
    double t = 0, nextFix = 0.1;
    int queued = 0, fused30 = 0, fusedAt30 = 0;
    uint32_t us = 0;
    memset(out, 0, 6 * sizeof(int));
    while (t < 60.0) {
        t += dt;
        us += (uint32_t)lround(dt * 1e6);
        h.in.nowUs = us;
        posEkfPredict(&h.e, &h.in);
        if (t >= 30.0 && !fusedAt30) {
            fusedAt30 = 1;
            fused30 = h.e.xy.fused;
        }
        if (t >= nextFix) {
            nextFix += 0.3;
            const float p[3] = { (float)(0.01 * nrand(&rg)), (float)(0.01 * nrand(&rg)), (float)(1.0 + 0.01 * nrand(&rg)) };
            queued += posEkfFix(&h.e, p, false, 0.0f, us - 80000, 0.0f, us);
        }
    }
    out[0] = queued;
    out[1] = h.e.xy.fused;
    out[2] = h.e.xy.fused - fused30;            // in the last 30 s
    out[3] = h.e.deadlineCuts;
    out[4] = h.e.fixDropped;
    out[5] = (int)lround(1000.0 * hypot(h.e.pos[0], h.e.pos[1]));
}

static void testDeadlineGate(void)
{
    static const double dts[1] = { 0.00125 };       // the firmware's task period
    for (int v = 0; v < 1; v++) {
        for (int mode = 0; mode < 2; mode++) {
            int o[6];
            // mode 0: no deadline (the reference); mode 1: 1000 cycles = items of up to 500 instructions fit, none of the fix stages
            deadlineRun(dts[v], mode ? 1000u : 0u, o);
            printf("   deadline gate dt %.2f ms, %s: %d fixes queued, %d fused (xy), %d of them in the last 30 s, %d cuts, %d dropped, "
                   "position %d mm\n", dts[v] * 1000, mode ? "deadline 1000 cycles" : "no deadline", o[0], o[1], o[2], o[3], o[4], o[5]);
            if (mode) {
                int ref[6];
                deadlineRun(dts[v], 0u, ref);
                CHECK(o[3] > 0, "dt %g: the deadline never held an item back, the test does not exercise the gate", dts[v]);
                CHECK(o[2] >= 0.9 * ref[2] && o[2] >= 90, "dt %g: the fixes starve: %d fused in the last 30 s (%d without the deadline)", dts[v], o[2], ref[2]);
                CHECK(o[4] == 0 && o[5] < 30, "dt %g: %d fixes dropped, position %d mm", dts[v], o[4], o[5]);
            }
        }
    }
}

int main(void)
{
    testDeadlineGate();
    printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
