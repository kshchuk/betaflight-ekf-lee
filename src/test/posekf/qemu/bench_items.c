// Instruction counts of every work item (slice) of the position EKF on a Cortex-M4F (QEMU, see run_bench.sh BENCH=bench_items),
// in the call mixes of bench_link: the core and the link are included to time the items through the hooks of the item loop.
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>

#include "flight/alt_loop_core.h"
#include "flight/pos_loop_core.h"
#define POS_EKF_ITEM_BEGIN(item)    itemT0 = SYST_CVR_NOW()
#define POS_EKF_ITEM_END(item)      itemEnd(item, itemT0)
#define SYST_CVR_NOW()              (*(volatile uint32_t *)0xE000E018)
static uint32_t itemT0;
static void itemEnd(int item, uint32_t t0);
#include "flight/pos_ekf_core.c"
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
static struct { uint32_t n, sum, max; } itemSt[POS_EKF_ITEM_N];
static void itemEnd(int item, uint32_t t0)
{
    const uint32_t d = (t0 - SYST_CVR) & 0xFFFFFF;
    itemSt[item].n++; itemSt[item].sum += d; if (d > itemSt[item].max) itemSt[item].max = d;
}
static const char *const itemName[POS_EKF_ITEM_N] = { "COV1A", "COV1B", "COV1C", "COV2A", "COV2B", "PU1", "PU2", "PU3", "CORR", "IMPACT", "FLUSH", "YAW1", "YAW2", "YAW3", "XYG1", "XYG2", "XYG3", "XYF1", "XYF2", "XYF3", "XYF4", "Z1", "Z2", "Z3", "TILT1", "TILT2", "TILT3", "DRAG1", "DRAG2", "DRAG3", "GROUND" };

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
static float nrand(void) { float s = 0; for (int i = 0; i < 6; i++) s += urand(); return (s - 3.0f) * 1.41f; }

static altLoopCore_t alt;
static posLoopCore_t pc;
static posEkfLink_t L;
static uint32_t hist[40];          // histogram of per-call instr in 1k bins
// per set of items run in a call (a bit of lastItems each): calls, instructions; a small hash table
#define MSLOTS 1024
static struct { uint32_t key; bool used; uint32_t n, sum, max; } mTab[MSLOTS];
static void mAdd(uint32_t key, uint32_t ins)
{
    unsigned i = (key * 2654435761u) >> 22;
    while (mTab[i].used && mTab[i].key != key) i = (i + 1) % MSLOTS;
    mTab[i].used = true; mTab[i].key = key; mTab[i].n++; mTab[i].sum += ins; if (ins > mTab[i].max) mTab[i].max = ins;
}

static void scenario(const char *name, float dtMean, float dtJit, float fixHz, float fixDelay, float fixDelayJit, int mode, int nSteps)
{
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
    uint32_t us = 500000;
    for (int k = 0; k < 125; k++) {
        posEkfLinkIn_t in = { .dt = 0.004f, .nowUs = us += 4000, .armed = false, .upValid = true, .upBody = { 0, 0, 1 } };
        in.dVel[2] = 9.80665f * in.dt;
        posEkfLinkStep(&L, &in);
    }
    for (int i = 0; i < 40; i++) hist[i] = 0;
    uint32_t sum = 0, mx = 0, n = 0, over60 = 0, mdl = 0;
    float t = 0, nextFix = 0.2f;
    float pendT[8], pendP[8][3], pendY[8]; uint32_t pendC[8]; int np = 0;
    float ph = 0;
    for (int k = 0; k < nSteps; k++) {
        float dt = dtMean * (1.0f + dtJit * (2.0f * urand() - 1.0f));
        t += dt; us += (uint32_t)(dt * 1e6f);
        ph += 0.05f;
        // mode 0: hover armed (FLY), 1: take-off sequence, 2: ground armed
        if (mode == 1) {
            if (t < 1.0f) alt.state = ALT_STATE_GROUND; else if (t < 2.0f) alt.state = ALT_STATE_TAKEOFF; else alt.state = ALT_STATE_FLY;
        } else if (mode == 0 || mode == 3) alt.state = ALT_STATE_FLY; else alt.state = ALT_STATE_GROUND;
        alt.est.strict = mode == 0 || mode == 3;
        posEkfLinkIn_t in = { .dt = dt, .nowUs = us, .armed = true, .upValid = true, .upBody = { 0.01f, 0, 1 }, .rpm = 0 };
        in.dTheta[0] = 0.02f * sinf(ph) * dt; in.dTheta[1] = 0.02f * cosf(ph) * dt; in.dTheta[2] = 0.3f * dt;
        in.dVel[0] = (0.3f * sinf(ph) + 0.2f * nrand()) * dt; in.dVel[1] = 0.2f * cosf(ph) * dt;
        in.dVel[2] = (9.80665f + 0.3f * sinf(0.7f * ph) + 0.2f * nrand()) * dt;
        if (mode == 3 && (k % 1500) < 3) in.dVel[2] += 40.0f * dt;     // an impact every 1.5 s
        // queue fixes
        if (t >= nextFix) {
            nextFix += 1.0f / fixHz;
            if (np < 8) {
                pendT[np] = t + fixDelay + fixDelayJit * (2.0f * urand() - 1.0f);   // arrival after the pipeline's delay
                pendP[np][0] = 0.01f * nrand(); pendP[np][1] = 0.01f * nrand(); pendP[np][2] = 0.5f + 0.01f * nrand();
                pendY[np] = 0.3f + 0.01f * nrand();
                pendC[np] = us;
                np++;
            }
        }
        for (int i = 0; i < np; i++) {
            if (pendT[i] <= t) {
                posLoopCoreFix(&pc, &alt, pendP[i], true, pendY[i], pendC[i], 0.0f, us);
                for (int j = i; j < np - 1; j++) { pendT[j] = pendT[j + 1]; for (int c = 0; c < 3; c++) pendP[j][c] = pendP[j + 1][c]; pendY[j] = pendY[j + 1]; pendC[j] = pendC[j + 1]; }
                np--; i--;
            }
        }
        const uint32_t a = now();
        posEkfLinkStep(&L, &in);
        const uint32_t d = dticks(a, now());
        if (k >= 200) {
            const uint32_t ins = (uint32_t)((uint64_t)d * 1000 / ticksPerInstr100);
            sum += ins; n++; if (ins > mx) mx = ins; if (ins > 60000) over60++;
            hist[ins / 1000 < 39 ? ins / 1000 : 39]++;
            mAdd(L.ekf.lastItems, ins);
            if (L.ekf.lastCost > mdl) mdl = L.ekf.lastCost;
        }
    }
    puts_(name); puts_(": avg "); putu(sum / n); puts_(" max "); putu(mx); puts_(" instr, n "); putu(n);
    puts_(", fixSeq "); putu(L.ekf.fixSeq); puts_(" dropped "); putu(L.ekf.fixDropped); puts_("\n   hist(k instr:count):");
    for (int i = 0; i < 40; i++) if (hist[i]) { puts_(" "); putu(i); puts_(":"); putu(hist[i]); }
    puts_("\n   model max "); putu(mdl); puts_("\n");
#ifdef MASKS
    for (int i = 0; i < MSLOTS; i++) if (mTab[i].used && mTab[i].n >= 3) { puts_("   M "); putu(mTab[i].key); puts_(" "); putu(mTab[i].n); puts_(" "); putu(mTab[i].sum / mTab[i].n); puts_(" "); putu(mTab[i].max); puts_("\n"); }
#endif
    puts_("   items (instr: avg/max, n):");
    for (int i = 0; i < POS_EKF_ITEM_N; i++) if (itemSt[i].n) { puts_(" "); puts_(itemName[i]); puts_(" "); putu((uint32_t)((uint64_t)itemSt[i].sum * 1000 / itemSt[i].n / ticksPerInstr100)); puts_("/"); putu((uint32_t)((uint64_t)itemSt[i].max * 1000 / ticksPerInstr100)); puts_(" "); putu(itemSt[i].n); puts_(";"); }
    puts_("\n");
    for (int i = 0; i < POS_EKF_ITEM_N; i++) itemSt[i].n = itemSt[i].sum = itemSt[i].max = 0;
    for (int i = 0; i < MSLOTS; i++) mTab[i].used = false, mTab[i].n = mTab[i].sum = mTab[i].max = 0;
}

int main(void)
{
    SYST_RVR = 0xFFFFFF; SYST_CVR = 0; SYST_CSR = 5;
    uint32_t cal0 = now();
    __asm__ volatile("mov r2, #1000\n1: nop\n nop\n nop\n nop\n nop\n nop\n nop\n nop\n subs r2, r2, #1\n bne 1b\n" ::: "r2", "cc");
    uint32_t cal1 = now();
    ticksPerInstr100 = dticks(cal0, cal1) * 1000 / 10000;
    scenario("hover, 1000 Hz task (jitter 30%), VO 30 Hz + yaw, fixes 0.03 s old", 0.001f, 0.3f, 30, 0.03f, 0.004f, 0, 16000);
    scenario("hover, 1000 Hz (jitter 30%), VO 30 Hz + yaw, fixes 0.24 s old", 0.001f, 0.3f, 30, 0.24f, 0.004f, 0, 16000);
    scenario("take-off sequence, 1000 Hz (jitter 30%), VO 30 Hz, 0.17 s old", 0.001f, 0.3f, 30, 0.17f, 0.004f, 1, 16000);
    scenario("armed on the ground, 1000 Hz (jitter 30%), VO 30 Hz", 0.001f, 0.3f, 30, 0.17f, 0.004f, 2, 12000);
    scenario("hover with impacts, 1000 Hz (jitter 30%), VO 30 Hz + yaw, fixes 0.12 s old", 0.001f, 0.3f, 30, 0.12f, 0.004f, 3, 12000);
    scenario("hover, 500 Hz (jitter 10%), VO 30 Hz + yaw, fixes 0.12 s old", 0.002f, 0.1f, 30, 0.12f, 0.004f, 0, 8000);
    scenario("hover, 250 Hz (jitter 10%), VO 30 Hz + yaw, fixes 0.08 s old", 0.004f, 0.1f, 30, 0.08f, 0.004f, 0, 4000);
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
