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
 * Vertical channel on the flight controller (USE_ALT_LOOP): the algorithms, free of Betaflight state so the host
 * tests (src/test/altloop) run them unchanged.
 *
 * - Estimator: Kalman filter on [z, vz, accelerometer bias], predicted at the task rate from the earth-frame vertical
 *   acceleration. A vision height fix is fused at its capture time: the filter keeps a short history of its height,
 *   takes the innovation against the height at the capture time and carries the correction forward through the
 *   (linear, time-invariant) model, so a 60-250 ms old fix corrects the present state exactly. The accelerometer's
 *   throttle-dependent reading below 1 g (a known effect of this airframe) is compensated before the filter; the
 *   bias state takes the rest. On the ground the filter fuses zero climb rate.
 * - Hover thrust: a one-state Kalman filter after PX4's ZeroOrderHoverThrustEkf (BSD-3-Clause, PX4 Development Team):
 *   acceleration = g * ((thrust / hover)^p - 1), with an innovation gate, variance bump on large offsets and an
 *   adaptive measurement noise.
 * - Controller: height P -> climb rate setpoint, climb rate PI -> acceleration setpoint -> thrust through the hover
 *   thrust and the tilt.
 * - Take-off, lift-off and touchdown detection (from the high-rate accelerometer, the thrust, the estimator and the
 *   motor rpm), failsafe landing on a lost host link, lost vision or a receiver failsafe.
 *
 * Frame: z up (m), the host's vision frame. Thrust: the mixer's throttle, 0..1.
 */

#pragma once

#include <stdbool.h>
#include <stdint.h>

#define ALT_LOOP_HIST_LEN       256         // estimator history: 512 ms at 500 Hz (power of two)
#define ALT_LOOP_GRAVITY        9.80665f

typedef enum {
    ALT_STATE_OFF = 0,      // not engaged: the throttle is the receiver's
    ALT_STATE_GROUND,       // engaged and landed: motors at idle until a setpoint above the floor arrives
    ALT_STATE_TAKEOFF,      // thrust ramps up until lift-off
    ALT_STATE_FLY,          // height and climb-rate control
    ALT_STATE_LAND,         // descent until touchdown
} altLoopState_e;

// telemetry flags
#define ALT_FLAG_ENGAGED        (1 << 0)
#define ALT_FLAG_FIX_OK         (1 << 1)    // a fix was fused within fixTimeoutS
#define ALT_FLAG_CMD_OK         (1 << 2)    // host commands are fresh
#define ALT_FLAG_FAILSAFE       (1 << 3)    // failsafe landing latched
#define ALT_FLAG_LANDED         (1 << 4)    // on the ground (GROUND, or not yet lifted off)
#define ALT_FLAG_CONTACT        (1 << 5)    // ground contact suspected (touchdown pending)
#define ALT_FLAG_EST_INIT       (1 << 6)    // the estimator has had a fix
#define ALT_FLAG_SATURATED      (1 << 7)    // thrust at a limit

// failsafe causes
#define ALT_FS_CMD              (1 << 0)
#define ALT_FS_FIX              (1 << 1)
#define ALT_FS_RX               (1 << 2)
#define ALT_FS_GUARD            (1 << 3)    // the estimate disagreed with the physics (altLoopGuard_e): blind, latched
#define ALT_FS_POS              (1 << 4)    // the position loop flew blind too long (no recovery either)

// why the vertical guard tripped (altLoopCore_t.guard)
typedef enum {
    ALT_GUARD_NONE = 0,
    ALT_GUARD_CLIMB,        // the accelerometer's own climb rate over guardVz
    ALT_GUARD_PUSH,         // climb thrust for guardTime while the estimate says too low
    ALT_GUARD_FLOOR,        // the estimate under the floor, or the quad held up by the floor while it says it flies
    ALT_GUARD_CEILING,      // the estimate at the ceiling
    ALT_GUARD_DISAGREE,     // the fixes moved the climb rate guardDv off the accelerometer's within guardTau
    ALT_GUARD_VISION,       // the fixes timed out while they were there and refused (the vision is elsewhere)
} altLoopGuard_e;

typedef struct altLoopParams_s {
    // estimator
    float accNoise;         // m/s^2/sqrt(Hz): accelerometer noise on the prediction
    float biasNoise;        // m/s^2/sqrt(s): bias random walk
    float biasTakeoffSigma; // m/s^2: bias uncertainty set at lift-off (offset model error at flight throttle)
    float fixSigma;         // m: vision height noise (default when the host sends none)
    float fixGate;          // innovation gate, sigmas
    float zuptSigma;        // m/s: zero climb rate on the ground
    float accThrK;          // m/s^2 the accelerometer reads low per unit throttle above accThrKnee
    float accThrKnee;       // throttle
    float accThrKSigma;     // m/s^2 per unit throttle: uncertainty of accThrK (bias noise per throttle change)
    float biasMax;          // m/s^2
    // hover thrust
    float hoverInit;
    float hoverMin, hoverMax;
    float hoverNoise;       // 1/s: process noise
    float thrExpo;          // p in acceleration = g * ((thrust / hover)^p - 1)
    float motorTau;         // s: thrust lag behind the command
    // controller
    float kpZ;              // 1/s
    float kpVz;             // 1/s
    float kiVz;             // 1/s^2
    float vzMaxUp, vzMaxDown;   // m/s
    float accMaxUp, accMaxDown; // m/s^2
    float thrMin, thrMax;
    // take-off and landing
    float takeoffDz;        // m: a setpoint this far above the floor starts a take-off
    float takeoffRamp;      // throttle per second (relative to hover) while waiting for lift-off
    float takeoffStart;     // ramp start, fraction of hover
    float takeoffRampSlow;  // ...above takeoffSlowFrac of hover
    float takeoffSlowFrac;
    float zuptBiasFrac;     // above this fraction of hover the floor's zero climb rate no longer moves the bias
    float liftoffThrFrac;   // lift-off needs at least this fraction of hover thrust
    float liftoffDz;        // m: two fixes this far above the floor, or the accelerometer alone, are a lift-off
    float liftoffVz;        // m/s: ...the accelerometer's climb rate too
    float landVz;           // m/s: landing descent rate
    float landThrFrac;      // touchdown: thrust below this fraction of hover...
    float landVzTol;        // ...while |vz| below this...
    float landTime;         // ...for this long
    float impactAcc;        // m/s^2: upward jump of the 10 ms mean acceleration that counts as touchdown when descending
    float rpmLiftFrac;      // lift-off needs rpm above this fraction of the learnt hover rpm (0 = not used)
    float blindThrMin, blindThrMax; // landing without vision: thrust band, fractions of hover
    // failsafe
    float cmdTimeout;       // s
    float fixTimeout;       // s
    float takeoffFixTimeout;    // s without a fused fix, in the take-off window, that lands it at once (0 = off)
    float takeoffSettle;    // s: the take-off window runs from the lift-off to the commanded height reached + this
    float cmdRecover;       // s: a host back within this long into a failsafe landing flies on (later: latched)
    // vision consistency in flight (est.strict): the gate's prediction variance is never more than the IMU's error
    // budget since the last fused fix allows, fixBudget(T) = fixSigma^2 + (gateVel T)^2 + (gateAcc T^2 / 2)^2,
    // whatever the throttle-driven bias variance did to P; T stops growing while fixes are being refused
    float gateVel;          // m/s, 0 = the filter's own P (as on the ground)
    float gateAcc;          // m/s^2
    float dvFixMax;         // m/s: the largest climb-rate correction one fix may make in flight
    float dbFixMax;         // m/s^2: ... bias correction
    float biasSigmaMax;     // m/s^2: the bias's standard deviation is never inflated past this
    float reanchorMax;      // m: a run of refused fixes that agree is a new height only within this, in flight
    float reanchorSpread;   // m: ... and within this of each other
    float floorMargin;      // m: in flight, fixes this far under the floor are refused, the estimate that far: guard
    float ceiling;          // m above the floor, 0 = unknown: fixes over it refused, the estimate near it: guard
    float ceilingMargin;    // m: no climb thrust this far under the ceiling, the guard ...
    // guards: the estimate against the accelerometer and the thrust (no vision); a trip lands blind (ALT_FS_GUARD)
    float guardVz;          // m/s: the accelerometer's own climb rate (leaky, guardTau) over this
    float guardDv;          // m/s: the estimate's climb rate moved this far from the accelerometer's (leaky)
    float guardTau;         // s
    float dvTau;            // s: the memory of the fixes' climb-rate corrections (dvLeak's leak)
    float biasTau;          // s: the low-pass of the bias the corrections are measured against (biasSlow)
    float guardCmdTau;      // s: the low-pass of the thrust's climb command (the disagreement's second vote)
    float guardDvAcc;       // m/s^2: a disagreement trips only with the thrust pushing the same way this hard (0 = alone)
    float guardThrAcc;      // m/s^2: thrust asking for this much climb ...
    float guardLowDz;       // m: ... while the estimate is this far under the setpoint (any, landing) ...
    float guardTime;        // s: ... for this long
    float blindLandMax;     // s: a blind landing this long is down (the band's top under hover brings it down sooner)
} altLoopParams_t;

typedef struct altLoopInput_s {
    float dt;               // s since the previous update
    uint32_t nowUs;         // flight controller clock
    float accUp;            // m/s^2: mean earth-frame specific force up minus g over the period (raw accelerometer)
    float cosTilt;
    float throttleRx;       // the receiver's throttle, 0..1 (used while not engaged and for a bumpless engage)
    float rpm;              // mean motor rpm, 0 = unknown
    bool armed;
    bool modeOk;            // ANGLE: leaving it is the pilot's override
    bool rxFailsafe;
} altLoopInput_t;

typedef struct altLoopEst_s {
    float x[3];             // z, vz, bias
    float P[3][3];
    float histZ[ALT_LOOP_HIST_LEN];
    uint32_t histUs[ALT_LOOP_HIST_LEN];
    uint16_t head;
    uint16_t count;
    bool initialised;
    uint32_t lastFixUs;     // when the last fix was fused (FC clock)
    float lastInnov;        // m
    float lastFixDelay;     // s
    uint16_t fused, rejected;
    uint8_t rejectRun;
    float thrSlow;          // throttle, 0.3 s low-pass
    float offPrev;
    // vision consistency (altLoopParams_t gateVel...)
    bool strict;            // in flight: the owner sets it
    uint32_t lastFixCapUs;  // capture time of the last fused fix
    float gapAtRun;         // s: the time since the last fused fix when the present run of refused fixes began
    float runMin, runMax;   // m: the run's innovations
    uint32_t lastRxUs;      // when the last fix arrived, fused or not
    // EKF mode (pos_loop_est = EKF, flight/pos_ekf_link.c): the estimator is elsewhere and these fields are a mirror
    // of it. The loops read the mirror (and may write x and P: the link carries such writes back); the filter calls
    // below return at once and a fix that passed the loop's own checks goes to extFix.
    bool external;
    bool (*extFix)(void *ctx, float z, uint32_t captureUs, float sigma, uint32_t nowUs);
    void *extCtx;
} altLoopEst_t;

typedef struct altLoopHover_s {
    float thr;
    float var;
    float accVar;
    float residualLpf;
    float ratioLpf;
    float sumAcc, sumThr;   // decimation
    uint16_t n;
} altLoopHover_t;

typedef struct altLoopCore_s {
    altLoopParams_t p;
    altLoopEst_t est;
    altLoopHover_t hover;
    altLoopState_e state;
    uint8_t flags;
    uint8_t failsafe;       // ALT_FS_* causes, latched until disengaged
    // host command
    bool cmdEngage, cmdLand;
    float cmdZRef, cmdVzFf;
    uint32_t cmdRxUs;
    bool cmdSeen;
    bool engageLatch;       // engage seen while modeOk and armed (re-engage needs engage to drop first)
    // control
    float thrOut;           // last output
    float thrLag;           // thrust after the motor lag
    float integ;            // m/s^2
    float vzSp;
    float zRef;
    float zGround;
    float zFloorFix;        // m: the floor from the fixes while on the ground
    float stateTime;        // s in the current state
    float contactTime;      // s of ground contact
    uint8_t fixAbove;       // consecutive fixes above the floor during the take-off
    float vzFree, zFree;    // take-off: accelerometer-only climb rate and height since hover thrust
    float accRef;           // ... a lift-off taken back: the accelerometer's slow part, taken for its offset
    float impactTime;       // s left in the window after an impact
    float accImpactLpf;     // m/s^2: 10 ms mean of the corrected vertical acceleration
    float vzSlow;           // m/s: 50 ms mean climb rate (before an impact)
    float accFloorLpf;      // m/s^2: 50 ms mean corrected vertical acceleration (the floor's push)
    float blindTime;        // s of landing without vision
    float takeoffSettled;   // s since the take-off reached the commanded height
    float thrLiftoff;       // the thrust the floor last carried it at in the take-off: the hover thrust is not above it
    bool takeoffWindow;     // lift-off .. commanded height + takeoffSettle
    bool takeoffAbort;      // the fixes went in the take-off window: landing, latched
    bool takeoffUnsure;     // FLY on the accelerometer's lift-off, the camera has not confirmed it yet (flown as any
                            // FLY: only the hover learning and the guards wait, and it may go back to TAKEOFF)
    bool takeoffHold;       // the position loop is engaged and its estimate is not one to fly on: no take-off (its owner sets it)
    float rpmHover;         // learnt in flight, 0 = unknown
    float accCorr;          // m/s^2 last bias-corrected vertical acceleration
    uint16_t liftoffs, touchdowns;
    bool disarmRequest;     // a failsafe landing ended: the glue disarms
    // guards (altLoopParams_t guardVz ...)
    float vzImu;            // m/s: the accelerometer's own climb rate (leaky integral, slow bias)
    float biasSlow;         // m/s^2: the bias, 3 s low-pass while the vision is trusted
    float pushTime;         // s of climb thrust while the estimate says too low
    float accUpCap;         // m/s^2: the climb authority now (accMaxUp, 0 near the ceiling)
    uint8_t guard;          // altLoopGuard_e of the trip (latched with ALT_FS_GUARD)
    float airTime;          // s in FLY or LAND since the last lift-off
    float dvLeak;           // m/s: accelerometer's climb-rate change minus the estimate's (leaky, guardTau)
    float accCmdLpf;        // m/s^2: the thrust's climb command, low-passed (guardCmdTau), in the air
    float supportTime;      // s held up with thrust that cannot hold it (the floor or a hand carries it)
    float vzEstPrev;
    // external thrust (the position loop, USE_POS_LOOP): used in FLY while fresh
    bool extOn;
    float extThr;
    uint32_t extUs;
} altLoopCore_t;

void altLoopParamsDefaults(altLoopParams_t *p);
void altLoopCoreInit(altLoopCore_t *c, const altLoopParams_t *p);

// host command (setpoint) received now
void altLoopCoreCommand(altLoopCore_t *c, bool engage, bool land, float zRef, float vzFf, uint32_t nowUs);
// vision height fix: z (m) captured at captureUs (FC clock); sigma <= 0 uses fixSigma. Returns true when fused.
bool altLoopCoreFix(altLoopCore_t *c, float z, uint32_t captureUs, float sigma, uint32_t nowUs);
// one control period; returns the throttle (valid while altLoopCoreActive())
float altLoopCoreUpdate(altLoopCore_t *c, const altLoopInput_t *in);
bool altLoopCoreActive(const altLoopCore_t *c);

// estimator pieces (exposed for the tests)
void altLoopEstPredict(altLoopEst_t *e, const altLoopParams_t *p, float accUp, float throttle, float dt, uint32_t nowUs);
float altLoopAccOffset(const altLoopParams_t *p, float throttle);
float altLoopHoverPredictAcc(const altLoopParams_t *p, float hover, float thrust);
void altLoopHoverFuse(altLoopHover_t *h, const altLoopParams_t *p, float acc, float thrust, float dt);

/*
 * Extensions for the on-board position loop (USE_POS_LOOP). Unused, they leave the vertical channel as it is.
 */
// External thrust: while on (and set within the last 20 ms), FLY flies this throttle (the position loop's f = F.b3)
// instead of the climb-rate loop's. Take-off, landing, touchdown, failsafes and hover learning stay here; the climb-rate
// integrator follows the external thrust so the vertical channel takes over without a step.
void altLoopCoreSetExternalThrust(altLoopCore_t *c, bool on, float thr, uint32_t nowUs);
// the hover-thrust model: throttle for a specific force f (m/s^2 along body z), and back
float altLoopThrustForSpecificForce(const altLoopCore_t *c, float f);
float altLoopSpecificForceForThrust(const altLoopCore_t *c, float thr);
// the same estimator on another axis (horizontal x, y): predict with altLoopEstPredict(e, p, acc, 0, dt, nowUs) and
// p->accThrK = p->accThrKSigma = 0 (no throttle offset)
void altLoopEstInit(altLoopEst_t *e, const altLoopParams_t *p, float x0);
// a fix fused at its capture time; sigma <= 0 uses p->fixSigma. Returns true when fused.
bool altLoopEstFuse(altLoopEst_t *e, const altLoopParams_t *p, float z, uint32_t captureUs, float sigma, uint32_t nowUs);
void altLoopEstZeroVelocity(altLoopEst_t *e, const altLoopParams_t *p);
