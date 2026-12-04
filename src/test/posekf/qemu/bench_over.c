// The fixed per-call overhead of the EKF task on a Cortex-M4F (QEMU, see run_bench.sh): the link's parts, the nominal step and
// the item scheduling, with the work items switched off (build it with -DPOS_EKF_CALL_RATE=0 -DPOS_EKF_CALL_BANK=0).
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>

#include "flight/alt_loop_core.h"
#include "flight/pos_loop_core.h"
#include "flight/pos_ekf_core.c"        // the statics are reachable
#define maxf linkMaxf                // (both files define a static maxf)
#include "flight/pos_ekf_link.c"
#undef maxf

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


static uint32_t rs = 12345;
static float urand(void) { rs = rs * 1664525u + 1013904223u; return (float)(rs >> 8) * (1.0f / 16777216.0f); }

static altLoopCore_t alt;
static posLoopCore_t pc;
static posEkfLink_t L;

typedef struct { uint32_t sum, max, n; } acc_t;
static void add(acc_t *a, uint32_t d) { a->sum += d; if (d > a->max) a->max = d; a->n++; }
static void rep(const char *name, const acc_t *a)
{
    puts_("   "); puts_(name); puts_(": avg "); putu((uint32_t)((uint64_t)a->sum * 1000 / a->n / ticksPerInstr100));
    puts_(" max "); putu((uint32_t)((uint64_t)a->max * 1000 / ticksPerInstr100)); puts_(" instr\n");
}

int main(void)
{
    SYST_RVR = 0xFFFFFF; SYST_CVR = 0; SYST_CSR = 5;
    uint32_t cal0 = now();
    __asm__ volatile("mov r2, #1000\n1: nop\n nop\n nop\n nop\n nop\n nop\n nop\n nop\n subs r2, r2, #1\n bne 1b\n" ::: "r2", "cc");
    uint32_t cal1 = now();
    ticksPerInstr100 = dticks(cal0, cal1) * 1000 / 10000;
    altLoopParams_t ap;
    altLoopParamsDefaults(&ap);
    altLoopCoreInit(&alt, &ap);
    posLoopParams_t pp;
    posLoopParamsDefaults(&pp);
    posLoopCoreInit(&pc, &pp);
    posEkfParams_t ep;
    posEkfParamsDefaults(&ep);
    ep.fixTimeout = pp.fixTimeout;
    posEkfLinkInit(&L, &ep, &alt, &pc);
    for (int mode = 0; mode < 2; mode++) {
        // mode 0: airborne (FLY, strict), mode 1: armed on the ground
        alt.state = mode == 0 ? ALT_STATE_FLY : ALT_STATE_GROUND;
        alt.est.strict = mode == 0;
        acc_t aNo = { 0, 0, 0 }, aNoPred = { 0, 0, 0 }, aYaw = { 0, 0, 0 }, aSync = { 0, 0, 0 }, aIn = { 0, 0, 0 }, aPred = { 0, 0, 0 }, aMir = { 0, 0, 0 }, aPost = { 0, 0, 0 }, aAll = { 0, 0, 0 };
        uint32_t us = 500000 + mode * 100000000u;
        float ph = 0;
        for (int k = 0; k < 3000; k++) {
            const float dt = 0.001f * (1.0f + 0.3f * (2.0f * urand() - 1.0f));
            us += (uint32_t)(dt * 1e6f);
            ph += 0.05f;
            posEkfLinkIn_t in = { .dt = dt, .nowUs = us, .armed = true, .upValid = true, .upBody = { 0.01f, 0, 1 }, .rpm = 0 };
            in.dTheta[0] = 0.02f * sinf(ph) * dt; in.dTheta[1] = 0.02f * cosf(ph) * dt; in.dTheta[2] = 0.3f * dt;
            in.dVel[0] = 0.3f * sinf(ph) * dt; in.dVel[1] = 0.2f * cosf(ph) * dt; in.dVel[2] = (9.80665f + 0.3f * sinf(0.7f * ph)) * dt;
            posEkfInput_t u;
            uint32_t a = now();
            syncWrites(&L);
            const uint32_t b = now();
            posEkfLinkInput(&L, &in, &u);
            const uint32_t c = now();
            posEkfPredict(&L.ekf, &u);
            const uint32_t d = now();
            mirror(&L);
            const uint32_t e = now();
            const uint32_t y0 = now();
            (void)mirrorYaw(&L);
            const uint32_t y1 = now();
            if (k >= 200) add(&aYaw, dticks(y0, y1));
            if (k >= 200) {
                add(&aSync, dticks(a, b)); add(&aIn, dticks(b, c)); add(&aPred, dticks(c, d)); add(&aMir, dticks(d, e));
                add(&aAll, dticks(a, e));
                if (L.ekf.lastItems == 0) { add(&aNo, dticks(a, e)); add(&aNoPred, dticks(c, d)); }
            }
        }
        (void)aPost;
        puts_(mode == 0 ? "airborne, 1 kHz, no work items\n" : "armed on the ground, 1 kHz, no work items\n");
        rep("syncWrites", &aSync); rep("posEkfLinkInput", &aIn); rep("posEkfPredict (nominal + windows + scheduling)", &aPred);
        rep("mirror", &aMir); rep("  of it mirrorYaw (measured again, alone)", &aYaw); rep("sum of the four", &aAll); rep("sum of the four, calls that ran no item", &aNo); rep("  predict alone, same calls", &aNoPred);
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
