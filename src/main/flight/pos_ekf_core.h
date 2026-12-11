/*
 * This file is part of Betaflight.
 *
 * Betaflight is free software. You can redistribute this software
 * and/or modify this software under the terms of the GNU General
 * Public License as published by the Free Software Foundation,
 * either version 3 of the License, or (at your option) any later
 * version.
 *
 * Betaflight is distributed in the hope that they will be
 * useful, but WITHOUT ANY WARRANTY; without even the implied
 * warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 * See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public
 * License along with this software.
 *
 * If not, see <http://www.gnu.org/licenses/>.
 */

/*
 * On-board error-state EKF for the position loop (USE_POS_LOOP): one 15-state filter in place of the per-axis
 * [p, v, bias] Kalman filters of alt_loop_core.c. Pure C, float only, no Betaflight includes, no allocation.
 *
 * Frames: W is the host's vision frame (z up, metres, gravity [0, 0, -9.80665]); body B is FLU (x forward, y left,
 * z up), the glue converts Betaflight's sensor axes. q is the unit quaternion body -> W (Hamilton, w first),
 * R = R(q). The heading is psi = atan2(R[1][0], R[0][0]), the body x axis seen from above (as pos_loop_core's yaw).
 * The accelerometer reads the specific force f = R^T (a - g_W): a level hover reads [0, 0, +9.8].
 *
 * Nominal state: p[3], v[3], q[4], ba[3] (accelerometer bias, body, m/s^2), bg[3] (gyro bias, body, rad/s).
 * Error state dx (15) = [dp, dv, dth, dba, dbg], truth = estimate "plus" error: R_true = Exp(dth) R_hat (dth is a
 * WORLD-frame rotation, so dth_z is the heading error, dth_x/dth_y the tilt errors), b_true = b_hat + db.
 *
 * Model per step (dTheta, dVel are the gyro and accelerometer integrals over dt, body frame):
 *   w dt = dTheta - bg dt;  f = dVel / dt - ba + accThrK max(0, u - knee) e3;  q1 = q (x) Exp(w dt);
 *   a = Ravg f + g_W with Ravg = (R(q) + R(q1)) / 2 (second-order in the rotation);
 *   p += v dt + a dt^2 / 2;  v += a dt.
 *   dv'  = dv - dt [Ravg f]x dth - dt Ravg dba
 *   dth' = dth - dt Ravg dbg
 *   dp'  = dp + dt (dv + dv') / 2          (consistent with the a dt^2 / 2 term of the nominal step; the spec's
 *                                           dp' = dp + dt dv drops dt^2 [Rf]x/2 terms, a 0.2 % effect at 4 ms)
 *   dba' = dba, dbg' = dbg
 * Vision fixes are fused at their capture time through the delayed-state Jacobian
 *   dp(tc) = dp - D dv - D^2/2 c,  c = [Rf]x dth + R dba,  dth(tc) = dth + D R dbg   (D = delay)
 * (the sign of the dbg term is + : the spec's "-D R_row_z" for the yaw row has the wrong sign, see the tests), and
 * the stored past is corrected with the same map afterwards.
 *
 * Differences from the written spec, each covered by a test in src/test/posekf/test_pos_ekf.c:
 *   - yaw measurement row: dpsi = dth_z - b_z (b_x dth_x + b_y dth_y) / (b_x^2 + b_y^2), b = R e1 (exact first
 *     order for a tilted body; the spec's e_dth_z holds for a level one); the dbg part is + D times that row of R.
 *   - the delay adds the process noise of the delay window to the position fix noise: accNoise^2 D^3 / 3 per axis
 *     (fixDelayNoise = 1; 0 gives the spec's plain R; it is below 1 % of R at accNoise 0.10).
 *   - the on-ground gravity measurement includes the accelerometer bias (h = g R[2][i] + ba_i), so a tilt error and
 *     a bias are not mixed up: after the alignment they stay correlated and the drag update in flight corrects both.
 *   - the drag update is a Schmidt-consider update (no gain on p_z, v_z, ba_z, bg), refuses innovations beyond
 *     dragInnovMax and applies at most dragDvMax / dbFixMax; zuptKeepBias freezes the biases of the zero-velocity update.
 *   - CPU budget (HIL runs set ARMING_DISABLED_LOAD and the scheduler counted the task late in 23 % of its runs: 47 us a call on
 *     average, up to 121): a posEkfPredict call is bounded and steady. It is the nominal step (POS_EKF_PRED_COST, ~0.5k
 *     Cortex-M4F instructions in qemu), the link (POS_EKF_LINK_COST, ~0.4k: the loops' outputs are only taken when they change)
 *     and at most POS_EKF_CALL_BUDGET of work items, each a slice of at most POS_EKF_ITEM_MAX = 800 instructions: ~2.2k modelled in
 *     all, 1.5k on average. The hot path runs from the CCM SRAM (EKF_FAST_CODE), and on the firmware an item is started only if the
 *     DWT cycle counter says it ends before the call's deadline (24 us after the task's start). The throughput comes from the
 *     rate, not from bigger calls: the work is by time (about 0.6M modelled instructions a second at 30 Hz vision with a heading,
 *     drag and the tilt anchor: covariance steps every POS_EKF_COV_DT, the stages of a fix, the updates of P and of the state), the
 *     token bucket's refill and bank and the budget grow in proportion to the period of a task slower than POS_EKF_REF_DT.
 *     Slices, in the order of nextItem: the covariance step (COV1A-C: G = F P by column groups; COV2A, B: G F' by row groups, the
 *     noise and the limits last), the state correction and the update of P of a measurement (CORR, PU1-3), the next step, an
 *     impact, the lazy history flush (chunks), the stages of the oldest queued fix (YAW, XYG, XYF, Z: capture and rows | P H' |
 *     gain), the anchor, drag, ground scalars. Nothing reads P, the history or the state in the middle of a step: the work already
 *     begun goes first. posEkfFix only queues; the result is asynchronous (fixSeq, lastFixFlags, complete when its last update has
 *     run; posEkfSyncCov applies what is deferred). Everything is by time, not by calls (windows, anchor, covariance blocks).
 *     A fix is fused with a covariance up to POS_EKF_COV_DT old and each stage injects its own correction (sequential
 *     updates, x and y as one 2x2 update). With the optimal gain the Joseph form is P - K h', which is what is computed;
 *     the full form is used for the consider updates.
 *   - strict fix policy v2 (replay-tuned): gate variance floored at gateVarMin and capped by the error budget, which keeps
 *     growing at half rate during a refused run (up to refusedGateMaxXy / Z); a step check against the previous fix's
 *     innovation (stepK, fixVelTol); accepted fixes clamped in p, v and ba (dpFixMax, dvFixMax, dbFixMax); a run of
 *     8+ refusals re-anchors only if its innovations are a line (rms <= reanchorResid, slope <= reanchorVelMax) with
 *     |offset| <= reanchorMax, or <= reanchorMaxLong after reanchorLongS; the re-anchor shifts p by the offset and v by
 *     the slope. The non-strict path is the KF's.
 *   - tilt anchor: every tiltRefEvery predicts the body up vector is compared with Betaflight's (upBody, yaw-free), a gated 2x2
 *     update on dth_x, dth_y with sigma tiltRefSigma (5 deg), and a hard reset of the tilt (heading kept) beyond
 *     tiltResetMax (15 deg). A divergence guard, not a tilt source.
 *   - separate gates: fixGate (xy, 2 dof) and fixGateZ; in strict mode z (and xy during a refused run) never fuses a fix
 *     more than refusedGateMaxXy (z: refusedGateMaxZ) away, whatever the sigma gate says: a consistent but wrong vision stays refused.
 *   - lift-off under the ground updates (HIL 20261203 take-off, true hover below the guess): the vertical zero-velocity update
 *     is refused beyond zuptGate sigmas of its own innovation (a quad that leaves the floor is not at rest, and the update
 *     held v_z at ~0.2 m/s of a 1.2 m/s climb); an update armed by one mode's window and still waiting behind fix stages when
 *     the mode changes is dropped (a ground one after the lift-off took 0.58 m/s and 0.12 m out of the corrected state in one
 *     step); posEkfInflate(delay) adds to a velocity variance the owner opens the position error it has built over the fixes'
 *     age (d delay^2, covariance d delay), else the delayed fix's Jacobian h = [1, -delay] reads the climb as a slower one.
 *   - impact detector (impactAcc): after an impact the xy (and z) velocity and xy position variances are opened, the strict
 *     budget clock restarts and, for 0.5 s, the xy gate has no strict cap, no step check and no dp clamp (z keeps its cap).
 *   - the corrections injected by the decimated updates and by the fix stages are carried into the stored past
 *     (lazily: a quadratic in the entry's age, flushed every POS_EKF_HIST_FLUSH entries).
 */

#pragma once

#include <stdbool.h>
#include <stdint.h>

#define POS_EKF_N               15

// The hot path of the filter runs from the CCM SRAM on the STM32G4 firmware (zero wait states, the code bus; flash has several):
// section .ccm_code of src/link/stm32_flash_g474.ld, copied by the startup before main. Empty elsewhere (host tests, bench).
// rare, big code: out of line and in flash
#ifndef EKF_COLD
#define EKF_COLD                __attribute__((noinline, cold))
#endif

#ifndef EKF_FAST_CODE
#if defined(STM32G474xx) && !defined(POS_EKF_HOST)
#define EKF_FAST_CODE           __attribute__((section(".ccm_code")))
#else
#define EKF_FAST_CODE
#endif
#endif
// The scheduling is by time, not by predicts, so a task that runs slower than 250 Hz keeps the same behaviour:
#define POS_EKF_COV_DT          0.014f  // s of predicts per covariance step (and per stored history entry): 4 predicts at 250 Hz
#define POS_EKF_STEP_DT         0.004f  // s: the predict period the per-call work is sized for (n items = dt / this, 1..3)
#define POS_EKF_HIST_SPAN_US    600000  // us: older history is not used (a fix that old is stale)
#ifndef POS_EKF_HIST_LEN
#define POS_EKF_HIST_LEN        64      // power of two: an entry per >= 14 ms, 512 ms need ~37, however fast the predicts
#endif
#ifndef POS_EKF_HIST_FLUSH
#define POS_EKF_HIST_FLUSH      8       // stored entries between flushes of the lazy history correction
#endif
#define POS_EKF_FIXQ            2       // vision fixes waiting

// The cost model of one posEkfPredict call, in Cortex-M4F instructions at -Ofast (qemu/run_bench.sh measures them: BENCH=bench_items per
// slice, bench_over the fixed part): the nominal step costs POS_EKF_PRED_COST; the work items are paid from a bucket that gains
// POS_EKF_CALL_RATE per call (at most POS_EKF_CALL_BANK: what an item that did not fit leaves), and a call spends at most
// POS_EKF_CALL_BUDGET of it (an item waits until it fits; with slices of 0.3-0.8k the packing wastes a fifth of it). The three are
// for a task whose period is POS_EKF_REF_DT (800 Hz and faster) and grow in proportion to the period of a slower one, up to 16
// times: the work is by time, not by calls. A call is then at most POS_EKF_PRED_COST + POS_EKF_CALL_BUDGET = 1.8k modelled
// instructions, 2.2k with the link.
#ifndef POS_EKF_CALL_BUDGET
#define POS_EKF_CALL_BUDGET     1250
#endif
#ifndef POS_EKF_CALL_RATE       // (overridable for the per-call overhead bench: no work items)
#define POS_EKF_CALL_RATE       1250
#endif
#ifndef POS_EKF_CALL_BANK
#define POS_EKF_CALL_BANK       3000
#endif
#define POS_EKF_PRED_COST       540     // (the nominal step, the window sums and the scheduling)
#define POS_EKF_CYCLES_PER_INSTR_X4 8   // the deadline's cycles per modelled instruction x 4 (2.0: flash code at 17 ns, CCM code ~1.5)
#define POS_EKF_DEADLINE_DEFER  4       // times in a row the deadline may hold one item back; then it runs anyway (counted per item)
#define POS_EKF_AUX_SKIP        3       // fix stages that may overtake a waiting anchor / drag / ground item
#ifndef POS_EKF_REF_DT
#define POS_EKF_REF_DT          0.00125f
#endif

#define POS_EKF_FIX_XY          1
#define POS_EKF_FIX_Z           2
#define POS_EKF_FIX_YAW         4

typedef struct posEkfParams_s {
    float accNoise;             // m/s^2/sqrt(Hz)
    float gyroNoise;            // rad/s/sqrt(Hz)
    float accBiasNoise;         // m/s^2/sqrt(s)
    float gyroBiasNoise;        // rad/s/sqrt(s)
    float accBiasMax;           // m/s^2
    float gyroBiasMax;          // rad/s
    float accThrK;              // the accelerometer reads low along body z by accThrK per unit throttle ...
    float accThrKnee;           // ... above the knee
    float accThrKSigma;         // its uncertainty: the z bias moves with the slow throttle
    float fixSigma;             // m, default vision position noise
    float fixGate;              // sigmas: the xy channel's NIS gate (2 dof)
    float fixGateZ;             // sigmas: the z channel's gate
    float fixDelayNoise;        // 1: add accNoise^2 D^3 / 3 to the noise of a delayed position fix
    float yawSigma;             // rad
    float yawGate;              // rad, hard gate on the heading innovation
    float fixTimeout;           // s
    float gateVelXy, gateVelZ;  // m/s: strict-mode error budget growth
    float gateAcc;              // m/s^2
    float dvFixMax;             // m/s, strict: |dv| of one fix (0: no clamp)
    float dbFixMax;             // m/s^2, strict: |dba| of one fix (0: no clamp)
    float reanchorMax;          // m: strict re-anchor: |a| of the run's line fit up to this ...
    float reanchorSpread;       // m: (unused since the line-fit rule)
    float gateVarMin;           // m^2: strict gate floor on the position variance before R
    float refusedGateMaxXy;     // m: strict, a fix farther than this is refused (xy: during a refused run); the gate budget
    float refusedGateMaxZ;      // m: grows (half rate) in a refused run only up to it (z: always capped)
    float stepK, fixVelTol;     // strict step check: |y - y_prev| <= stepK sqrt(2) sigma + fixVelTol dt (dt < 0.2 s)
    float dpFixMax;             // m: strict, |dp| one fix may apply per axis (0: no clamp)
    float reanchorResid;        // m: rms of the run about its line, per axis
    float reanchorVelMax;       // m/s: |b| of the line
    float reanchorLongS, reanchorMaxLong;   // after a run this long (s), |a| up to this (m)
    float dragK[2];             // 1/s: body x, y specific force = -dragK * body velocity
    float dragOff[2];           // m/s^2
    uint8_t dragScale;          // 0: dragK as it is, 1: dragK f_z / g, 2: dragK rpm / dragRpmRef (1 while rpm == 0)
    float dragRpmRef;           // rpm
    float dragSigma;            // m/s^2 (at the decimated averaging)
    float dragGate;             // sigmas
    float dragInnovMax;         // m/s^2: a drag innovation beyond this is refused whatever the sigmas say (0: off)
    float dragDvMax;            // m/s: |dv_x|, |dv_y| one drag update may apply (0: no clamp); |dba| by dbFixMax
    uint8_t dragDecim;          // predicts per drag window
    uint8_t dragEvery;          // one window in this many arms a drag scalar (x and y alternate): the CPU budget
    float dragRateMax;          // rad/s: no drag update while turning faster
    bool dragOn;
    float zuptSigma;            // m/s
    float zuptGate;             // sigmas: the vertical zero-velocity update is refused beyond it (a quad that leaves the floor is no
                                // longer at rest: the update must not hold the climb back); 0 = always
    uint8_t zuptDecim;
    float gyroZeroSigma;        // rad/s
    float levelSigma;           // rad
    float impactAcc;            // m/s^2: | |f| - |f_slow| | beyond this (airborne, or 1 s after the ground flag) on two predicts in
                                // a row, or beyond twice this on one, is an impact
    uint16_t tiltRefEvery;      // predicts between tilt anchors to Betaflight's attitude (0: off)
    float tiltRefSigma;         // rad, the anchor's noise (gate 5 sigma)
    float tiltResetMax;         // rad: a tilt difference beyond this resets the tilt to Betaflight's
    float initSigmaP, initSigmaV, initSigmaTilt, initSigmaYaw, initSigmaBa, initSigmaBg;
} posEkfParams_t;

typedef struct posEkfInput_s {
    float dt;                   // s
    uint32_t nowUs;             // FC clock at the end of the step
    float dTheta[3];            // rad, body: gyro integral over dt
    float dVel[3];              // m/s, body: accelerometer (specific force) integral over dt
    float throttle;             // mixer throttle 0..1
    float rpm;                  // mean motor rpm, 0 = unknown
    bool onGround;              // landed or disarmed: zero-velocity updates
    bool airborne;              // FLY / LAND: drag updates
    bool strict;                // XY channel: in flight with a settled estimate, conservative fix policy
    bool strictZ;               // the same for the Z channel
    bool zuptKeepBias;          // with onGround: the zero-velocity update leaves ba and bg alone (taking off)
    bool upValid;               // upBody is Betaflight's attitude: anchors the tilt (yaw-free)
    float upBody[3];            // Betaflight's earth-up unit vector in body FLU (rMat row 2 mapped to FLU)
    // firmware only (0: none, the host's model alone): the task's start on the DWT cycle counter and the cycles after it by which
    // the call must be done: an item is started only if the cycles gone plus its cost times POS_EKF_CYCLES_PER_INSTR_X4 / 4 fit
    uint32_t t0Cycles, deadlineCycles;
} posEkfInput_t;

typedef struct posEkfChan_s {
    bool initialised;
    uint16_t fused, rejected;
    uint8_t rejectRun;
    float runMin[3], runMax[3]; // the refused innovations of the run, per axis
    float gapAtRun;
    uint32_t lastFixUs, lastFixCapUs, lastRxUs;
    float lastInnov[3];
    float lastFixDelay;
    float lastNis;
    // the previous received fix (strict step check) and the running sums of the refused run (strict re-anchor)
    bool prevValid;
    uint32_t prevCapUs, runCap0Us;
    float prevInnov[3];
    float runN, runSt, runSt2, runSy[3], runSty[3], runSy2[3];
} posEkfChan_t;

// a queued vision fix and its processing state (the work is spread over predicts, see posEkfPredict)
typedef struct posEkfFixSlot_s {
    bool used, hasYaw;
    uint8_t stage, chanMask, mask, decXY;
    float pos[3], yaw, sigma;
    uint32_t captureUs, arrivalUs;
    float dpApplied[3], dvApplied[3], dbaApplied[3];     // strict: what the fix has moved so far
} posEkfFixSlot_t;

typedef struct ekfHRow_s {
    uint8_t n;
    uint8_t idx[9];
    float val[9];
} ekfHRow_t;

// work items: slices of at most POS_EKF_ITEM_MAX modelled instructions, a state machine whose state is in posEkf_t (the order
// of selection is nextItem's in pos_ekf_core.c). A covariance step is COV1A..C (G = F P by column groups) and COV2A, B
// (P = G F' + noise by row groups), a measurement's P <- P - K h' is PU1, PU2 (row ranges), a fix stage or a decimated update is
// a chain of 2-3 slices (capture and rows, P H', gain and state update)
enum {
    POS_EKF_ITEM_COV1A, POS_EKF_ITEM_COV1B, POS_EKF_ITEM_COV1C, POS_EKF_ITEM_COV2A, POS_EKF_ITEM_COV2B,
    POS_EKF_ITEM_PU1, POS_EKF_ITEM_PU2, POS_EKF_ITEM_PU3, POS_EKF_ITEM_CORR, POS_EKF_ITEM_IMPACT, POS_EKF_ITEM_FLUSH,
    POS_EKF_ITEM_YAW1, POS_EKF_ITEM_YAW2, POS_EKF_ITEM_YAW3,
    POS_EKF_ITEM_XYG1, POS_EKF_ITEM_XYG2, POS_EKF_ITEM_XYG3,
    POS_EKF_ITEM_XYF1, POS_EKF_ITEM_XYF2, POS_EKF_ITEM_XYF3, POS_EKF_ITEM_XYF4,
    POS_EKF_ITEM_Z1, POS_EKF_ITEM_Z2, POS_EKF_ITEM_Z3,
    POS_EKF_ITEM_TILT1, POS_EKF_ITEM_TILT2, POS_EKF_ITEM_TILT3,
    POS_EKF_ITEM_DRAG1, POS_EKF_ITEM_DRAG2, POS_EKF_ITEM_DRAG3,
    POS_EKF_ITEM_GROUND,
    POS_EKF_ITEM_N, POS_EKF_ITEM_NONE = POS_EKF_ITEM_N
};
#define POS_EKF_ITEM_MAX        800     // modelled instructions of a slice (qemu/run_bench.sh BENCH=bench_items checks them)

// the nominal state at a capture time: between two stored entries, or between the newest and the present state
typedef struct {
    float D, fr;            // delay to the present state (s), position in the segment
    int k0;                 // first entry of the segment, -1: no history (the present state)
    bool toNow;             // the segment ends at the present state
} ekfCap_t;

// what a chain of slices carries from one slice to the next (the rows of the measurement, its innovation, its noise)
typedef struct ekfWork_s {
    ekfCap_t c;
    ekfHRow_t H[2];
    float h[2][POS_EKF_N];  // P H' of the xy gate's rows (the rows that are fused are built in pu.h)
    float y[2];             // innovations
    float dx[POS_EKF_N];    // the state correction of the xy fix's gain, before its clamps
    float pc[3];            // the nominal position at the capture time
    float Rn, Rd;           // the fix's noise, and with the delay's
    float gap;              // s since the channel's last fused fix (strict)
    float nis;
    bool strict, opened, stepBad;
    uint8_t n, pass;        // rows, the tilt anchor's pass, or: the channel's position is to be taken (a reset)
    bool anchor, inflate;   // the reset: a re-anchor to the run's line, the first fix after a gap of a non-strict channel
    float aFit[2], bFit[2]; // the line's offset and slope
} ekfWork_t;

// the block of predicts a covariance step covers (taken when the step starts), and its intermediate G = F P
typedef struct ekfCovSnap_s {
    float rf[3];            // sum of dt R f over the block
    float Rdt[3][3];        // block length times the rotation
    float D;                // block length
    float qbaz;             // the throttle model's noise
    float G[9][POS_EKF_N];
} ekfCovSnap_t;

// a covariance update P <- P - K h' (n = 1) or P - K0 h0' - K1 h1' (n = 2) that has its gain and not yet its P; a state in
// `freeze` has gain zero and its row follows P_ij - h_i K_j (Schmidt-consider)
typedef struct ekfRank_s {
    uint8_t n;              // 0: nothing pending
    uint8_t row;            // the next slice starts at this row (0: PU1, else PU2)
    bool clamp;             // the diagonal limits are applied after it
    uint16_t freeze;
    float h[2][POS_EKF_N], K[2][POS_EKF_N];
} ekfRank_t;

typedef struct posEkf_s {
    posEkfParams_t p;
    float pos[3], vel[3], q[4], ba[3], bg[3];
    float P[POS_EKF_N][POS_EKF_N];
    float R[3][3];              // body -> W, cached from q

    // history of the nominal position and heading (the state every POS_EKF_COV_DT); the heading is kept
    // as the body x axis (histCos, histSin = R[0][0], R[1][0]) plus an additive correction, atan2f is only called for
    // a heading fix
    uint32_t histUs[POS_EKF_HIST_LEN];
    float histP[POS_EKF_HIST_LEN][3];
    float histCos[POS_EKF_HIST_LEN], histSin[POS_EKF_HIST_LEN];
    float histPsi[POS_EKF_HIST_LEN];
    uint16_t histHead, histCount;
    // lazy correction of the older entries: poly[k] = a0 + a1 s + a2 s^2 with s = age before histRefUs
    uint16_t histNew;           // entries stored since the last flush (their corrections are applied eagerly)
    bool histDirty;             // histPoly holds a pending correction
    uint32_t histRefUs;
    float histPoly[3][3];       // [coefficient][axis]
    float histPolyPsi;

    // covariance block: the predicts since the last covariance step
    float blkDt, blkQbaz, blkRf[3];        // sum of dt, accThrK model noise, sum of dt R f
    float lastRa[3][3];

    // work spread over the predicts (one item per call): queued fixes, the pending drag / ground scalar
    posEkfFixSlot_t fq[POS_EKF_FIXQ];      // a ring: fqHead is the oldest, fqCount the queued
    uint8_t fqHead, fqCount;
    uint16_t fixSeq, fixDropped;           // fixes completed (lastFixFlags is theirs), fixes dropped for a newer one (full queue)
    bool dragPend;
    uint8_t dragWin;
    float tiltAccDt;
    // impact detector: |f| against its 50 ms low-pass, the response is a work item
    float fSlow;
    bool fSlowValid, impactPend, impactArm;
    uint32_t impactUs, lastGroundUs;
    // the covariance step in two items: G = F P (stage 1, with the block's sums taken), P = G F' + noise (stage 2)
    uint8_t covNext;            // 0: no covariance step in progress, else the next slice's item + 1
    ekfCovSnap_t cov;
    // the covariance update of the last scalar / 2x2 measurement, P <- P - K h' (the next item; anything that reads P first)
    ekfRank_t pu;
    uint32_t credit;            // instructions of work items the next call may spend (the token bucket)
    float dtAvg;                // s, the task's period (a moving average of dt)
    uint8_t auxSkip;            // fix stages that went before the waiting aux item (POS_EKF_AUX_SKIP)
    // the state correction of the last update (item CORR) waits here
    bool corrPend;
    float corrDx[POS_EKF_N];
    // the stage (a chain of slices) in progress: its first item and the next slice, 0xFF: none; what it carries
    uint8_t chain, sph;
    ekfWork_t w;
    // the history flush in progress: entries done / to do (flushOn), the lazy correction waits for the last chunk
    bool flushOn;
    uint8_t flushNew;
    uint16_t flushI, flushOld;
    float tiltCosReset, tiltCosFor;     // cos(tiltResetMax), for the value of tiltResetMax it was taken at
    bool fixWait;               // the oldest fix has run its last stage and waits for its covariance update
    uint32_t lastCost;          // the cost model's total of the last posEkfPredict call (instructions)
    uint32_t lastItems;         // the items (1 << POS_EKF_ITEM_*) it ran
    bool tiltPend;
    float tiltUp[3];
    uint8_t dragAxis;
    float dragFm[3], dragScale;
    bool gndPend, gndStill, gndDisarmed, gndKeepBias;
    bool gndIdle;               // the window's throttle could not lift it
    uint8_t gndNext;
    uint8_t velResets;          // velocities the floor forbade, restarted (wraps)
    float gndFm[3], gndWm[3];

    uint32_t lastUs;
    float rfMean[3];            // mean (~50 ms) of R f, the world-frame specific force (for the delayed Jacobian)
    float thrSlow, offPrev;
    bool strict, strictZ;       // of the last predict

    // decimation accumulators of the drag / ground updates
    uint8_t accMode, accCount;
    float accDt, accOff, accThrMax, accRpm;
    float accDVel[3], accDTheta[3];

    posEkfChan_t xy, z;
    bool yawInit;
    uint16_t yawFused, yawRejected;
    uint8_t yawRejectRun;
    uint32_t lastYawFixUs;
    float lastYawInnov;
    uint16_t tiltRefFused, tiltRefRejected, tiltResets;
    float tiltRefInnov[2];
    uint16_t impacts;           // impacts detected (the horizontal channel is opened for 0.5 s after each)
    uint16_t dragFused, dragRejected;
    float dragInnov[2], dragNis;
    bool tiltInit;
    uint16_t staleFixes;
    uint8_t lastFixFlags;       // the bitmask of the last fix completed (1 xy, 2 z, 4 yaw fused); fixSeq counts them
    uint32_t steps;
    uint32_t t0Cycles, deadlineCycles;      // of the call's input
    uint16_t deadlineCuts;      // calls in which an item that the budget allowed was held back by the deadline
    uint8_t deadlineDefer[POS_EKF_ITEM_N];  // per item: how often the deadline held it back since it last ran (it runs at POS_EKF_DEADLINE_DEFER)
    uint16_t evGen;             // counts the fix stages and impacts that ran (the counters the link mirrors changed)
    uint16_t pGen;              // counts the changes of P (the link takes the covariance part of its mirror after one)
} posEkf_t;

void posEkfParamsDefaults(posEkfParams_t *p);
void posEkfInit(posEkf_t *e, const posEkfParams_t *p);
void posEkfSetQuat(posEkf_t *e, const float q[4]);              // attitude from the host's AHRS (tilt prior only)
// propagate; then the work items that fit the call's budget (the cost model above; lastCost / lastItems say what the call
// spent): the covariance step every POS_EKF_COV_DT, the next stages of a queued fix, a drag / ground scalar update.
void posEkfPredict(posEkf_t *e, const posEkfInput_t *in);
// P holds no step or update in progress (it may be read as it is)
bool posEkfPSettled(const posEkf_t *e);
// the covariance with every deferred update applied (the host tests, the mirror read P as it is)
void posEkfSyncCov(posEkf_t *e);
// queue a fix (copies it, ~100 instructions): true if queued. When the queue is full the oldest is in progress and the newest replaces
// the waiting one (a stale fix is worse than none): fixDropped counts the replaced fix, false is not returned for it.
// The result arrives asynchronously within a few predicts: fixSeq increments and lastFixFlags is the bitmask (1 xy,
// 2 z, 4 yaw fused); the channel and yaw counters and lastInnov are updated as the stages run.
bool posEkfFix(posEkf_t *e, const float pos[3], bool hasYaw, float yaw, uint32_t captureUs, float sigma,
               uint32_t nowUs);                                 // chanMask 3
// the same for the channels in chanMask (1 xy, 2 z) only: a masked-out channel keeps its counters and lastRxUs
bool posEkfFixMask(posEkf_t *e, const float pos[3], uint8_t chanMask, bool hasYaw, float yaw,
                   uint32_t captureUs, float sigma, uint32_t nowUs);
uint8_t posEkfFixPending(const posEkf_t *e);                    // queued fixes not yet completed
float posEkfYaw(const posEkf_t *e);                             // heading psi, W
void posEkfRotation(const posEkf_t *e, float R[3][3]);          // body -> W
float posEkfBiasUp(const posEkf_t *e);                          // (R ba)_z: the vertical KF's "bias" equivalent
void posEkfResetXY(posEkf_t *e, const float pxy[2]);            // owner-side resets (e.g. a new origin)
void posEkfZeroHorizontalVelocity(posEkf_t *e);                 // brake / re-entry semantics
// owner-side write-backs (the section at the end of pos_ekf_core.c): the present state moves by dz, dvz (and the up-bias
// (R ba)_z by dbUp); variance floors for the world velocity error and for the bias error seen along each world axis, with the
// position error that velocity error has built over `delay` seconds (the age of the fixes about to arrive; 0 = none)
void posEkfSetVertical(posEkf_t *e, float dz, float dvz, float dbUp);
void posEkfInflate(posEkf_t *e, const float varV[3], const float varBaWorld[3], float delay);
