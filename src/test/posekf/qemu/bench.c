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
    if (E.tiltPend || E.dragPend) return 6;
    if (E.gndPend) return 7;
    return 8;                                                                  // nominal only
}
static void tagReport(void)
{
    static const char *nm[9] = { "cov block", "hist flush", "fix yaw", "fix xy gate", "fix xy 2x2", "fix z", "tilt/drag/ground", "ground", "nominal only" };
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
        in.upValid = true;
        for (int i = 0; i < 3; i++) in.upBody[i] = E.R[2][i] + (i == 0 ? 0.01f : 0.0f);      // Betaflight's attitude, 0.6 deg off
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
