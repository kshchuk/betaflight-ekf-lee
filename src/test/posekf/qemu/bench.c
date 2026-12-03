// Instruction counts of the position EKF core on a Cortex-M4F (QEMU, see run_bench.sh); the core is included to reach its statics.
#include <math.h>
#include <stdint.h>
#include <string.h>

#include "flight/pos_ekf_core.c"   // statics reachable for the micro-benchmarks

extern uint32_t _sidata, _sdata, _edata, _sbss, _ebss, _estack;
void Reset_Handler(void);
int main(void);

__attribute__((section(".isr_vector"), used)) const uint32_t vectors[] = { (uint32_t)&_estack, (uint32_t)Reset_Handler };

#define SYST_CSR (*(volatile uint32_t *)0xE000E010)
#define SYST_RVR (*(volatile uint32_t *)0xE000E014)
#define SYST_CVR (*(volatile uint32_t *)0xE000E018)

static void semi(uint32_t op, const void *arg)
{
    register uint32_t r0 __asm__("r0") = op;
    register const void *r1 __asm__("r1") = arg;
    __asm__ volatile("bkpt 0xAB" : "+r"(r0) : "r"(r1) : "memory");
}

static void puts_(const char *s) { semi(4, s); }

static void putu(uint32_t v)
{
    char b[12];
    int i = 11;
    b[i] = 0;
    do { b[--i] = (char)('0' + v % 10); v /= 10; } while (v);
    puts_(&b[i]);
}

static inline uint32_t now(void) { return SYST_CVR; }
static inline uint32_t dticks(uint32_t a, uint32_t b) { return (a - b) & 0xFFFFFF; }   // down counter

static uint32_t ticksPerInstr100;   // x100

static void report(const char *name, uint32_t sum, uint32_t max, uint32_t n)
{
    puts_(name);
    puts_(": avg ");
    putu((uint32_t)((uint64_t)sum * 1000 / n / ticksPerInstr100));
    puts_(" instr, max ");
    putu((uint32_t)((uint64_t)max * 1000 / ticksPerInstr100));
    puts_(" instr (n ");
    putu(n);
    puts_(")\n");
}

static posEkf_t E;

static uint32_t tagSum[16], tagMax[16], tagN[16];
static int tagOf(void)
{
    if (E.blkCount + 1 >= POS_EKF_COV_DECIM) return 0;                       // cov block
    if (E.histNew >= POS_EKF_HIST_FLUSH && (!E.fqCount || E.histNew >= POS_EKF_HIST_FLUSH + 8)) return 1;   // flush
    if (E.fqCount) return 2 + E.fq[E.fqHead].stage;                               // 2 yaw, 3 xy gate, 4 xy fuse, 5 z
    if (E.histNew >= POS_EKF_HIST_FLUSH) return 1;
    if (E.dragPend) return 6;
    if (E.gndPend) return 7;
    return 8;                                                                  // nominal only
}
static void tagReport(void)
{
    static const char *nm[9] = { "cov block", "hist flush", "fix yaw", "fix xy gate", "fix xy 2x2", "fix z", "drag", "ground", "nominal only" };
    for (int i = 0; i < 9; i++) if (tagN[i]) { puts_("   "); puts_(nm[i]); puts_(": avg "); putu(tagSum[i] * 1000 / tagN[i] / ticksPerInstr100); puts_(" max "); putu(tagMax[i] * 1000 / ticksPerInstr100); puts_(" n "); putu(tagN[i]); puts_("\n"); }
    for (int i = 0; i < 16; i++) tagSum[i] = tagMax[i] = tagN[i] = 0;
}
static void bench(const char *name, const posEkfInput_t *base, int n, int warm, int fixEvery, bool withYaw)
{
    posEkfInput_t in = *base;
    uint32_t us = E.lastUs;
    uint32_t sum = 0, mx = 0, cnt = 0, fsum = 0, fmx = 0, fcnt = 0;
    float ph = 0.0f;
    for (int k = 0; k < n; k++) {
        ph += 0.05f;
        in.dTheta[0] = 0.02f * sinf(ph) * 0.004f;
        in.dTheta[1] = 0.02f * cosf(ph) * 0.004f;
        in.dTheta[2] = 0.3f * 0.004f;
        in.dVel[0] = 0.3f * sinf(ph) * 0.004f;
        in.dVel[1] = 0.2f * cosf(ph) * 0.004f;
        in.dVel[2] = (9.80665f + 0.3f * sinf(0.7f * ph)) * 0.004f;
        in.nowUs = us += 4000;
        const int tg = tagOf();
        const uint32_t a = now();
        posEkfPredict(&E, &in);
        const uint32_t d = dticks(a, now());
        if (k >= warm) { sum += d; cnt++; if (d > mx) mx = d; tagSum[tg] += d; tagN[tg]++; if (d > tagMax[tg]) tagMax[tg] = d; }
        if (fixEvery && k % fixEvery == 4 && k >= warm) {
            const float pos[3] = { 0.01f * sinf(ph), 0.01f * cosf(ph), 0.5f };
            const uint32_t b = now();
            posEkfFix(&E, pos, withYaw, 0.3f + 0.01f * sinf(ph), us - 150000, 0.0f, us);
            const uint32_t d2 = dticks(b, now());
            fsum += d2; fcnt++; if (d2 > fmx) fmx = d2;
        }
    }
    report(name, sum, mx, cnt);
    tagReport();
    if (fcnt) {
        puts_("   fix call");
        report(withYaw ? " (3D + yaw)" : " (3D)", fsum, fmx, fcnt);
    }
}

int main(void)
{
    SYST_RVR = 0xFFFFFF;
    SYST_CVR = 0;
    SYST_CSR = 5;
    uint32_t cal0 = now();
    __asm__ volatile("mov r2, #1000\n1: nop\n nop\n nop\n nop\n nop\n nop\n nop\n nop\n subs r2, r2, #1\n bne 1b\n" ::: "r2", "cc");
    uint32_t cal1 = now();
    ticksPerInstr100 = dticks(cal0, cal1) * 1000 / 10000;
    puts_("ticks per instruction x1000: ");
    putu(ticksPerInstr100);
    puts_("\n");

    posEkfParams_t ep;
    posEkfParamsDefaults(&ep);
    posEkfInit(&E, &ep);
    posEkfInput_t in;
    memset(&in, 0, sizeof(in));
    in.dt = 0.004f;
    // ground alignment
    in.onGround = true;
    in.dVel[2] = 9.80665f * 0.004f;
    for (int k = 0; k < 250; k++) { in.nowUs += 4000; posEkfPredict(&E, &in); }
    in.onGround = false;
    bench("predict, no decimated updates", &in, 1500, 100, 0, false);
    in.airborne = true;
    in.strict = true; in.strictZ = true;
    bench("predict, airborne (drag every 5)", &in, 1500, 100, 0, false);
    bench("predict, airborne + fixes every 8 steps", &in, 1500, 100, 8, false);
    bench("predict, airborne + fixes with yaw every 8 steps", &in, 1500, 100, 8, true);
    in.airborne = false; in.onGround = true;
    bench("predict, on the ground, armed idle", &in, 1000, 100, 0, false);
    in.throttle = 0.0f;
    // micro: pieces
    {
        float h[15]; hRow_t H; H.n = 0; hAdd(&H, 3, 1.0f); hAdd(&H, 6, 0.3f); hAdd(&H, 7, -0.2f); hAdd(&H, 8, 0.1f); hAdd(&H, 9, 1.0f); hAdd(&H, 11, 0.4f); hAdd(&H, 0, 1.0f);
        float dx[15] = {0};
        uint32_t a = now();
        for (int i = 0; i < 20; i++) scalarFuse(&E, &H, 0.001f, 0.16f, 0.0f, 0, dx, 0);
        puts_("scalarFuse nnz 7: "); putu((uint32_t)((uint64_t)dticks(a, now()) * 1000 / 20 / ticksPerInstr100)); puts_(" instr\n");
        ekfStep_t s; memset(&s, 0, sizeof(s)); s.hdt = 0.002f; s.rf[2] = 0.04f; s.Rdt[0][0] = s.Rdt[1][1] = s.Rdt[2][2] = 0.004f;
        a = now();
        for (int i = 0; i < 20; i++) covPredict(E.P, &s);
        puts_("covPredict: "); putu((uint32_t)((uint64_t)dticks(a, now()) * 1000 / 20 / ticksPerInstr100)); puts_(" instr\n");
        a = now();
        for (int i = 0; i < 20; i++) covClamp(&E);
        puts_("covClamp: "); putu((uint32_t)((uint64_t)dticks(a, now()) * 1000 / 20 / ticksPerInstr100)); puts_(" instr\n");
        (void)h;
    }

    {
#define MEAS(name, stmt, reps) do { uint32_t a_ = now(); for (int i_ = 0; i_ < (reps); i_++) { stmt; } \
        puts_(name ": "); putu((uint32_t)((uint64_t)dticks(a_, now()) * 1000 / (reps) / ticksPerInstr100)); puts_(" instr\n"); } while (0)
        float h[15]; hRow_t H; H.n = 0; hAdd(&H, 3, 1.0f); hAdd(&H, 6, 0.3f); hAdd(&H, 7, -0.2f); hAdd(&H, 8, 0.1f); hAdd(&H, 9, 1.0f); hAdd(&H, 11, 0.4f); hAdd(&H, 0, 1.0f);
        float dx[15] = {0};
        E.xy.initialised = true; E.z.initialised = true;
        MEAS("pHt nnz7", pHt(&E.P[0][0], &H, h), 20);
        float dxr[15] = {0}; dxr[6] = 0.001f; dxr[3] = 0.001f; dxr[9]=0.001f;
        MEAS("applyCorrection (rot)", applyCorrection(&E, dxr), 20);
        MEAS("histCorrect", { float z3[3] = {0}; histCorrect(&E, z3, z3, z3, 0.0f); }, 20);
        cap_t c;
        MEAS("capLocate", capLocate(&E, E.lastUs - 150000, E.lastUs, &c), 20);
        float pc[3];
        MEAS("capPos", capPos(&E, &c, pc), 20);
        MEAS("buildHpos", buildHpos(&E, 0, 0.15f, &H), 20);
        static const int axXY[2] = { 0, 1 }; hRow_t Hh[2]; float hh[2][15];
        float posf[3] = { 0.001f, 0.001f, 0.5f };
        MEAS("chanDecide xy (gate)", chanDecide(&E, &E.xy, axXY, 2, true, 0.08f, posf, pc, 0.15f, 2.25e-4f, 2.25e-4f, E.lastUs, E.lastUs, Hh, hh), 10);
        { hRow_t Ha, Hb; Ha.n = 0; Hb.n = 0; hAdd(&Ha, 0, 1.0f); hAdd(&Ha, 3, -0.1f); hAdd(&Ha, 6, 0.01f); hAdd(&Ha, 9, 0.001f); hAdd(&Hb, 1, 1.0f); hAdd(&Hb, 4, -0.1f); hAdd(&Hb, 7, 0.01f); hAdd(&Hb, 10, 0.001f);
          float ha[15], hb[15], dxx[15] = {0}, yy[2] = {0.001f, 0.002f}; pHt(&E.P[0][0], &Ha, ha); pHt(&E.P[0][0], &Hb, hb);
          MEAS("fuse2", fuse2(&E, &Ha, ha, &Hb, hb, yy, 2.25e-4f, dxx), 10); }
        { static const int axZ[1] = { 2 }; hRow_t Hz[2]; float hz[2][15]; float pcz[3] = {0,0,0.5f};
          E.strictZ = true;
          MEAS("chanDecide z", chanDecide(&E, &E.z, axZ, 1, true, 0.05f, posf, pcz, 0.15f, 2.25e-4f, 2.25e-4f, E.lastUs, E.lastUs, Hz, hz), 10);
          posEkfFixSlot_t sl; memset(&sl, 0, sizeof(sl));
          float dxc[15] = {0}; dxc[3] = 0.001f; dxc[0] = 0.001f;
          MEAS("clampFix", clampFix(&E.p, &sl, dxc), 10);
          MEAS("fixPosScalar z", fixPosScalar(&E, &sl, 2, pcz, &Hz[0], hz[0], 2.25e-4f, true), 10);
          MEAS("fixFinish", { E.fqCount = true; fixFinish(&E); }, 10); }
        { posEkfFixSlot_t *sl = &E.fq[0]; E.fqHead = 0; E.strict = true;
          MEAS("fixStage XYF", { memset(sl, 0, sizeof(*sl)); sl->used = true; sl->chanMask = 3; sl->stage = FS_XYF; sl->decXY = CH_FUSE; sl->captureUs = E.lastUs - 100000; sl->arrivalUs = E.lastUs; sl->pos[2] = 0.5f; E.fqCount = 1; fixStage(&E); }, 10);
          MEAS("fixStage XYG", { memset(sl, 0, sizeof(*sl)); sl->used = true; sl->chanMask = 3; sl->stage = FS_XYG; sl->captureUs = E.lastUs - 100000; sl->arrivalUs = E.lastUs; sl->pos[2] = 0.5f; E.fqCount = 1; fixStage(&E); }, 10);
          MEAS("fixStage Z", { memset(sl, 0, sizeof(*sl)); sl->used = true; sl->chanMask = 3; sl->stage = FS_Z; sl->captureUs = E.lastUs - 100000; sl->arrivalUs = E.lastUs; sl->pos[2] = 0.5f; E.fqCount = 1; fixStage(&E); }, 10);
          MEAS("memset slot", memset(sl, 0, sizeof(*sl)), 10);
          E.fqCount = 0; }
        MEAS("histFlush (dirty)", { E.histDirty = true; histFlush(&E); }, 10);
        MEAS("histPush", histPush(&E), 20);
        MEAS("covBlock total", { E.blkDt = 0.016f; covBlock(&E); }, 10);
        (void)dx;
    }
    puts_("done\n");
    for (;;) {}
}

void Reset_Handler(void)
{
    *(volatile uint32_t *)0xE000ED88 |= (0xFu << 20);     // FPU on
    __asm__ volatile("dsb\n isb");
    for (uint32_t *s = &_sidata, *d = &_sdata; d < &_edata;) { *d++ = *s++; }
    for (uint32_t *d = &_sbss; d < &_ebss;) { *d++ = 0; }
    main();
}
