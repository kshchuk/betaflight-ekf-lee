/*
 * This file is part of Betaflight.
 *
 * Betaflight is free software. You can redistribute this software
 * and/or modify this software under the terms of the GNU General
 * Public License as published by the Free Software Foundation,
 * either version 3 of the License, or (at your option) any later
 * version.
 *
 * Betaflight is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 *
 * See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public
 * License along with this software.
 *
 * If not, see <http://www.gnu.org/licenses/>.
 */

/*
 * HIL-SIH glue: the on-board model (hil_sih_model.c) in Betaflight's sensor, motor, battery and MSP paths.
 *
 * - Timing: the model steps at hil_rate_hz from the gyro task, locked to micros() (fixed dt, accumulator); the real
 *   gyro keeps clocking the loop. The gyro sample is the model rate extrapolated to the sample time.
 * - Sensors: right after the driver read, the raw gyro and accelerometer samples are replaced by the model's, in
 *   sensor axes (inverse of Betaflight's own sensor and board alignment) and counts, so scaling, alignment,
 *   calibration, filters and the attitude estimator all run as in flight. The accelerometer gets the board's
 *   stored trims (captured at boot) added back, which the pipeline then removes again.
 * - Motors: a motor device that only records the mixer's output. No timer, DMA channel or pin is ever configured
 *   for motor output; the motor pins are claimed and held as pulled-up inputs. With DShot it emulates the command
 *   handling and bidirectional telemetry (eRPM from the model) so RPM filter, dynamic idle and arming checks see
 *   what they see in flight.
 * - Battery: Betaflight's voltage and current meters read the simulated pack. The real VBAT ADC only feeds the
 *   lockout: above 2.50 V the FC disarms and refuses to arm until it is rebooted.
 */

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>

#include "platform.h"

#ifdef USE_HIL_SIH

#include "cli/cli.h"

#include "common/filter.h"
#include "common/maths.h"
#include "common/streambuf.h"
#include "common/utils.h"

#include "drivers/accgyro/accgyro.h"
#ifdef SIMULATOR_BUILD
#include "drivers/accgyro/accgyro_virtual.h"
#endif
#include "drivers/adc.h"
#include "drivers/display.h"
#ifdef USE_DSHOT
#include "drivers/dshot.h"
#include "drivers/dshot_command.h"
#include "drivers/dshot_dpwm.h"
#endif
#include "drivers/io.h"
#include "drivers/motor.h"
#include "drivers/pwm_output.h"
#include "drivers/time.h"
#ifdef USE_VTX_COMMON
#include "drivers/vtx_common.h"
#endif
#include "drivers/vtx_table.h"

#include "fc/core.h"
#include "fc/runtime_config.h"

#include "flight/failsafe.h"

#include "hil/hil_sih.h"
#include "hil/hil_sih_model.h"
#include "hil/hil_sih_proto.h"

#include "msp/msp.h"
#include "msp/msp_serial.h"

#include "pg/motor.h"
#include "pg/pg_ids.h"

#include "rx/rx.h"

#include "sensors/acceleration.h"
#include "sensors/acceleration_init.h"
#include "sensors/adcinternal.h"
#include "sensors/boardalignment.h"
#include "sensors/gyro.h"
#include "sensors/voltage.h"

#define RAD_TO_DEG              57.2957795f
#define TWO_PI_F                6.28318531f
#define HIL_MAX_CATCHUP_STEPS   8           // model steps per gyro sample: a longer backlog takes a few samples
#define HIL_MAX_BACKLOG_US      50000       // a stall longer than this (flash write, ...) is skipped, not replayed
#define HIL_LOCKOUT_SAMPLES     3           // consecutive real VBAT readings above the limit
#define HIL_VTX_PIT_ATTEMPTS    5
#define HIL_VIB_REF_RPM         30000.0f

// version 2: the real airframe's thrust curve, motor lag and accelerometer offset (blackbox of the first real SE(3)
// flights, 20261203_se3_real btfl_001/002) as the defaults
PG_REGISTER_WITH_RESET_TEMPLATE(hilSihConfig_t, hilSihConfig, PG_HIL_SIH_CONFIG, 2);

PG_RESET_TEMPLATE(hilSihConfig_t, hilSihConfig,
    .massMg = 29000,
    .armUm = 37500,
    .inertia = { 12000, 12000, 20000 },
    // the Meteor75 Pro's blackbox (2 kHz, eRPM, 20261203): acc z follows eRPM^2 within 14 ms and the collective
    // eRPM trails the motor command by 51-60 ms. Its thrust gain at hover, 34-43 m/s^2 per unit of motor command,
    // is ~0.7x this n^2 model's (eRPM ~ cmd^0.75 there); hil_thrust_expo 14 with hil_thrust_max_mn ~260 gives it
    // at the same hover voltage, but the hover then moves with the cell and the take-off (hover guess 0.40)
    // climbs into the ceiling. A 55 ms rotor lag makes Betaflight's yaw loop oscillate here (this model has no
    // rotor reaction torque, which the real yaw has at once): the default keeps n^2 and 20 ms, a plant faster and
    // stronger than the real one, and the measured lag lives in src/test/posloop's real airframe
    .thrustMaxMn = 455,
    .thrustExpo = 20,
    .torqueRatioUm = 6000,
    .motorTauUs = 20000,
    .motorTauDownUs = 0,
    .dragLin = 500,
    .dragRot = 20,
    .rotorInertia = 0,
    .groundEffect = 0,
    .propDiameterMm = 40,
    .cgHeightMm = 12,
    .friction = 60,
    .kvRpm = 22000,
    .vRefCv = 345,
    .batCapacityMah = 300,
    .batResistanceMohm = 70,
    .avionicsMa = 350,
    .batCells = 1,
    .batSoc = 100,
    .motorEfficiency = 50,
    .propsOut = 1,
    .gyroNoiseMdps = 0,
    .accNoiseUg = 0,
    .vibGyro = 0,
    .vibAcc = 0,
    .seed = 1,
    .rateHz = 1000,
    .startXCm = 0,
    .startYCm = 0,
    .startYawDeg = 0,
    .vtxPit = 1,
    .accThrK = 720,             // the same blackbox: 9.33 m/s^2 in a quiet hover at motor 0.356 (-7.1 per unit over 0.29)
    .accThrKnee = 290,
);

typedef struct {
    const void *dev;
    float m[3][3];              // Betaflight alignment: body = m * sensor
} hilAlignment_t;

static struct {
    bool initialised;
    bool running;               // the gyro loop has started: the model clock follows it
    hilSihModelParams_t params;
    hilSihModelState_t model;
    hilSihModelInput_t input;
    uint32_t stepUs;
    float dt;
    timeUs_t stepAtUs;          // FC time the model state belongs to
    timeUs_t sampleUs;          // FC time of the current gyro sample
    uint32_t simTimeUs;
    uint32_t overruns;
    bool frozen;
    bool gustActive;
    timeUs_t gustEndUs;
    // battery lockout
    bool lockout;
    uint8_t lockoutCount;
    uint16_t realVbatCv;
    // sensors
    float accTrim[3];
    uint32_t rng;
    float vibPhase[HIL_SIH_MOTOR_COUNT];
    timeUs_t vibLastUs;
    hilAlignment_t gyroAlign[2];
    hilAlignment_t accAlign;
    // state stream
    mspDescriptor_t streamDesc;
    uint16_t streamRateHz;
    uint16_t streamLeaseMs;
    timeMs_t streamLastCmdMs;
    timeUs_t streamNextUs;
    uint32_t streamSent;
    uint32_t streamDropped;
    uint16_t seq;
    // VTX
    uint8_t vtxPitAttempts;
    bool vtxPitRequested;
    timeUs_t vtxNextTryUs;
} hil;

static struct {
    motorDevice_t dev;
    uint8_t count;
    bool dshot;
    uint16_t pending[MAX_SUPPORTED_MOTORS];
    uint16_t applied[MAX_SUPPORTED_MOTORS];
    float throttle[HIL_SIH_MOTOR_COUNT];        // ESC throttle 0..1 the model sees
    bool reversed[HIL_SIH_MOTOR_COUNT];         // ESC spin direction from DShot commands
} hilMotor;

// --- helpers --------------------------------------------------------------------------------------------------

static float randUniform(void)
{
    // xorshift32, uniform in [-0.5, 0.5)
    uint32_t x = hil.rng;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    hil.rng = x;
    return (float)(x >> 8) * (1.0f / 16777216.0f) - 0.5f;
}

static float randGauss(void)
{
    // Irwin-Hall with 4 terms, scaled to unit variance: cheap and close enough to normal for sensor noise
    return (randUniform() + randUniform() + randUniform() + randUniform()) * 1.7320508f;
}

static int16_t clampInt16(float v)
{
    if (v >= 32767.0f) {
        return 32767;
    }
    if (v <= -32767.0f) {
        return -32767;
    }
    return (int16_t)lrintf(v);
}

static void buildAlignment(hilAlignment_t *a, const void *dev, sensor_align_e align, fp_rotationMatrix_t *custom)
{
    for (int j = 0; j < 3; j++) {
        float v[3] = { 0.0f, 0.0f, 0.0f };
        v[j] = 1.0f;
        if (align == ALIGN_CUSTOM) {
            alignSensorViaMatrix(v, custom);
        } else {
            alignSensorViaRotation(v, align);
        }
        for (int i = 0; i < 3; i++) {
            a->m[i][j] = v[i];
        }
    }
    a->dev = dev;
}

static void toSensor(const hilAlignment_t *a, const float body[3], float sensor[3])
{
    // the alignments are rotations: sensor = m^T * body
    for (int k = 0; k < 3; k++) {
        sensor[k] = a->m[0][k] * body[0] + a->m[1][k] * body[1] + a->m[2][k] * body[2];
    }
}

static void paramsFromConfig(hilSihModelParams_t *p, const hilSihConfig_t *c)
{
    hilSihModelDefaults(p);
    p->mass = c->massMg * 1e-6f;
    p->arm = c->armUm * 1e-6f;
    for (int k = 0; k < 3; k++) {
        p->inertia[k] = c->inertia[k] * 1e-9f;
    }
    p->thrustMax = c->thrustMaxMn * 1e-3f;
    p->thrustExpo = c->thrustExpo ? c->thrustExpo * 0.1f : 2.0f;
    p->torqueRatio = c->torqueRatioUm * 1e-6f;
    p->motorTauUp = c->motorTauUs * 1e-6f;
    p->motorTauDown = (c->motorTauDownUs ? c->motorTauDownUs : c->motorTauUs) * 1e-6f;
    p->dragLin = c->dragLin * 1e-3f;
    p->dragRot = c->dragRot * 1e-7f;
    p->rotorInertia = c->rotorInertia * 1e-9f;
    p->groundEffect = c->groundEffect * 0.01f;
    p->propRadius = c->propDiameterMm * 0.5e-3f;
    p->cgHeight = c->cgHeightMm * 1e-3f;
    p->contactRadius = p->arm + p->propRadius + 0.002f;
    p->friction = c->friction * 0.01f;
    p->kv = c->kvRpm * (TWO_PI_F / 60.0f);
    p->vRefCell = c->vRefCv * 0.01f;
    p->cells = c->batCells ? c->batCells : 1;
    p->capacity = c->batCapacityMah * 3.6f;
    p->rInternal = c->batResistanceMohm * 1e-3f;
    p->avionicsCurrent = c->avionicsMa * 1e-3f;
    p->motorEfficiency = c->motorEfficiency * 0.01f;
    p->socInit = c->batSoc * 0.01f;
    p->propsOut = c->propsOut != 0;
}

static void hilReset(const float pos[3], float roll, float pitch, float yaw, bool keepBattery)
{
    const float soc = hil.model.soc;
    const float drawn = hil.model.drawnAs;
    hilSihModelReset(&hil.model, &hil.params, pos, roll, pitch, yaw);
    if (keepBattery) {
        hil.model.soc = soc;
        hil.model.drawnAs = drawn;
        hil.model.vbat = hil.params.cells * hilSihModelCellOcv(soc);
    }
    hilSihModelInputInit(&hil.input);
    hil.gustActive = false;
    hil.frozen = false;
    hil.simTimeUs = 0;
}

static void freezeState(void)
{
    // held still where it is: what the sensors of a quad clamped in place would read
    float R[3][3];
    hilSihQuatToMatrix(hil.model.q, R);
    for (int k = 0; k < 3; k++) {
        hil.model.vel[k] = 0.0f;
        hil.model.rate[k] = 0.0f;
        hil.model.rateDot[k] = 0.0f;
        hil.model.specificForce[k] = R[2][k] * HIL_SIH_GRAVITY;
    }
}

// --- real battery lockout -------------------------------------------------------------------------------------

#ifdef USE_ADC
static uint32_t adcToCv(uint32_t raw, uint32_t scale, uint32_t div, uint32_t mult, uint32_t vrefMv)
{
    // voltage.c voltageAdcToVoltage()
    if (!div) {
        div = 1;
    }
    if (!mult) {
        mult = 1;
    }
    return ((raw * scale * vrefMv / 10 + (0xFFF * 5)) / (0xFFF * div)) / mult;
}
#endif

static uint16_t readRealVbatCv(void)
{
#ifdef USE_ADC
    const uint32_t raw = adcGetChannel(ADC_BATTERY);
#ifdef USE_ADC_INTERNAL
    const uint32_t vref = getVrefMv() ? getVrefMv() : 3300;
#else
    const uint32_t vref = 3300;
#endif
    const voltageSensorADCConfig_t *c = voltageSensorADCConfig(VOLTAGE_SENSOR_ADC_VBAT);
    // the configured divider, and the default one in case the configuration was changed: the higher counts
    const uint32_t configured = adcToCv(raw, c->vbatscale, c->vbatresdivval, c->vbatresdivmultiplier, vref);
    const uint32_t standard = adcToCv(raw, 110, 10, 1, vref);
    const uint32_t cv = configured > standard ? configured : standard;
    return cv > 65535 ? 65535 : (uint16_t)cv;
#else
    return 0;
#endif
}

static void checkRealBattery(void)
{
    hil.realVbatCv = readRealVbatCv();
    if (hil.lockout) {
        return;
    }
    if (hil.realVbatCv > HIL_REAL_VBAT_LOCKOUT_CV) {
        if (++hil.lockoutCount >= HIL_LOCKOUT_SAMPLES) {
            // latched until reboot: Betaflight never clears ARMING_DISABLED_MOTOR_PROTOCOL
            hil.lockout = true;
            setArmingDisabled(ARMING_DISABLED_MOTOR_PROTOCOL);
            if (ARMING_FLAG(ARMED)) {
                disarm(DISARM_REASON_ARMING_DISABLED);
            }
        }
    } else {
        hil.lockoutCount = 0;
    }
}

bool hilSihArmingBlocked(void)
{
    checkRealBattery();
    return hil.lockout;
}

// --- model timing ---------------------------------------------------------------------------------------------

static void modelStep(void)
{
    for (int i = 0; i < HIL_SIH_MOTOR_COUNT; i++) {
        hil.input.cmd[i] = i < hilMotor.count ? hilMotor.throttle[i] : 0.0f;
        hil.input.reversed[i] = hilMotor.reversed[i];
    }
    if (hil.gustActive && cmpTimeUs(hil.stepAtUs, hil.gustEndUs) >= 0) {
        hil.gustActive = false;
        for (int k = 0; k < 3; k++) {
            hil.input.extForce[k] = 0.0f;
            hil.input.extTorque[k] = 0.0f;
        }
    }
    if (hil.frozen) {
        freezeState();
        return;
    }
    hilSihModelStep(&hil.model, &hil.params, &hil.input, hil.dt);
    hil.simTimeUs += hil.stepUs;
}

static void advanceVibration(timeUs_t now)
{
    const float dt = cmpTimeUs(now, hil.vibLastUs) * 1e-6f;
    hil.vibLastUs = now;
    if (!(dt > 0.0f) || dt > 0.01f) {
        return;
    }
    const float wMax = hil.params.kv * hil.params.vRefCell;
    for (int i = 0; i < HIL_SIH_MOTOR_COUNT; i++) {
        float ph = hil.vibPhase[i] + hil.model.out[i] * wMax * dt;
        while (ph > M_PIf) {
            ph -= TWO_PI_F;
        }
        hil.vibPhase[i] = ph;
    }
}

static void vibration(float amplitude, float out[3])
{
    // rotor-synchronous: one sine per rotor and axis at its rotation rate, amplitude growing with rpm^2
    const float wMax = hil.params.kv * hil.params.vRefCell * (60.0f / TWO_PI_F);
    for (int k = 0; k < 3; k++) {
        out[k] = 0.0f;
    }
    for (int i = 0; i < HIL_SIH_MOTOR_COUNT; i++) {
        const float rel = hil.model.out[i] * wMax / HIL_VIB_REF_RPM;
        const float a = amplitude * rel * rel;
        for (int k = 0; k < 3; k++) {
            float ph = hil.vibPhase[i] + (float)(i * 3 + k) * 2.3999632f;
            while (ph > M_PIf) {
                ph -= TWO_PI_F;
            }
            out[k] += a * sin_approx(ph);
        }
    }
}

void hilSihGyroTick(void)
{
    if (!hil.initialised) {
        return;
    }
    const timeUs_t now = micros();
    hil.sampleUs = now;
    if (!hil.running) {
        hil.running = true;                 // the rest of the boot is not simulated time
        hil.stepAtUs = now;
        hil.vibLastUs = now;
    }
    int32_t behind = cmpTimeUs(now, hil.stepAtUs);
    if (behind > HIL_MAX_BACKLOG_US) {
        // the FC stalled: the physics skips the gap instead of replaying it at high speed
        hil.overruns++;
        hil.stepAtUs = now - hil.stepUs;
        behind = hil.stepUs;
    }
    // fixed steps locked to the FC clock; a short backlog (a slow task, CLI) is caught up over a few samples
    for (int steps = 0; behind >= (int32_t)hil.stepUs && steps < HIL_MAX_CATCHUP_STEPS; steps++) {
        modelStep();
        hil.stepAtUs += hil.stepUs;
        behind -= (int32_t)hil.stepUs;
    }
    if (hilSihConfig()->vibGyro || hilSihConfig()->vibAcc) {
        advanceVibration(now);
    }
#ifdef SIMULATOR_BUILD
    if (virtualGyroDev) {
        virtualGyroSet(virtualGyroDev, 0, 0, 0);    // mark a sample ready; hilSihOverrideGyro() fills it in
    }
#endif
}

// --- sensors --------------------------------------------------------------------------------------------------

void hilSihOverrideGyro(gyroDev_t *dev)
{
    if (!hil.initialised) {
        // before the model exists: a still quad, never the real sensor
        dev->gyroADCRaw[X] = dev->gyroADCRaw[Y] = dev->gyroADCRaw[Z] = 0;
        return;
    }
    // the inverse of this sensor's alignment, built on its first sample (alignment changes need a reboot)
    hilAlignment_t *a = NULL;
    for (unsigned i = 0; i < ARRAYLEN(hil.gyroAlign) && !a; i++) {
        if (hil.gyroAlign[i].dev == dev) {
            a = &hil.gyroAlign[i];
        }
    }
    if (!a) {
        a = hil.gyroAlign[0].dev ? &hil.gyroAlign[1] : &hil.gyroAlign[0];
        buildAlignment(a, dev, dev->gyroAlign, &dev->rotationMatrix);
    }

    // the model rate, extrapolated with its rate of change to the time of this sample
    float dts = cmpTimeUs(hil.sampleUs, hil.stepAtUs) * 1e-6f;
    if (dts < 0.0f) {
        dts = 0.0f;
    } else if (dts > 2.0f * hil.dt) {
        dts = 2.0f * hil.dt;
    }
    float body[3];
    for (int k = 0; k < 3; k++) {
        body[k] = (hil.model.rate[k] + hil.model.rateDot[k] * dts) * RAD_TO_DEG;
    }
    const float noise = hilSihConfig()->gyroNoiseMdps * 1e-3f;
    if (noise > 0.0f) {
        for (int k = 0; k < 3; k++) {
            body[k] += noise * randGauss();
        }
    }
    if (hilSihConfig()->vibGyro) {
        float v[3];
        vibration(hilSihConfig()->vibGyro * 0.1f, v);
        for (int k = 0; k < 3; k++) {
            body[k] += v[k];
        }
    }

    float sensor[3];
    toSensor(a, body, sensor);
    const float countsPerDps = dev->scale > 0.0f ? 1.0f / dev->scale : 16.4f;
    for (int k = 0; k < 3; k++) {
        dev->gyroADCRaw[k] = clampInt16(sensor[k] * countsPerDps);
    }
}

void hilSihVirtualAccReady(void)
{
#ifdef SIMULATOR_BUILD
    if (hil.initialised && virtualAccDev) {
        virtualAccSet(virtualAccDev, 0, 0, 0);      // mark a sample ready; hilSihOverrideAcc() fills it in
    }
#endif
}

void hilSihOverrideAcc(accDev_t *dev)
{
    if (hil.accAlign.dev != dev) {
        buildAlignment(&hil.accAlign, dev, dev->accAlign, &dev->rotationMatrix);
    }
    const float lsbPerMss = dev->acc_1G / HIL_SIH_GRAVITY;
    float body[3];
    if (!hil.initialised) {
        // before the model exists: level and still, never the real sensor
        for (int k = 0; k < 3; k++) {
            const float trim = accelerationRuntime.accelerationTrims ? accelerationRuntime.accelerationTrims->raw[k] : 0;
            body[k] = (k == Z ? dev->acc_1G : 0.0f) + trim;
        }
        float sensor[3];
        toSensor(&hil.accAlign, body, sensor);
        for (int k = 0; k < 3; k++) {
            dev->ADCRaw[k] = clampInt16(sensor[k]);
        }
        return;
    }
    for (int k = 0; k < 3; k++) {
        // the board's stored trims go in here and come out again in Betaflight's applyAccelerationTrims()
        body[k] = hil.model.specificForce[k] * lsbPerMss + hil.accTrim[k];
    }
    if (hilSihConfig()->accThrK) {
        // the real airframe's accelerometer reads below 1 g with the motors on, growing with the throttle
        float mean = 0.0f;
        for (int i = 0; i < HIL_SIH_MOTOR_COUNT; i++) {
            mean += hil.input.cmd[i] * (1.0f / HIL_SIH_MOTOR_COUNT);
        }
        const float over = mean - hilSihConfig()->accThrKnee * 0.001f;
        if (over > 0.0f) {
            body[Z] -= hilSihConfig()->accThrK * 0.01f * over * lsbPerMss;
        }
    }
    const float noise = hilSihConfig()->accNoiseUg * 1e-6f * dev->acc_1G;
    if (noise > 0.0f) {
        for (int k = 0; k < 3; k++) {
            body[k] += noise * randGauss();
        }
    }
    if (hilSihConfig()->vibAcc) {
        float v[3];
        vibration(hilSihConfig()->vibAcc * 1e-3f * dev->acc_1G, v);
        for (int k = 0; k < 3; k++) {
            body[k] += v[k];
        }
    }
    float sensor[3];
    toSensor(&hil.accAlign, body, sensor);
    for (int k = 0; k < 3; k++) {
        dev->ADCRaw[k] = clampInt16(sensor[k]);
    }
}

// --- battery --------------------------------------------------------------------------------------------------

uint16_t hilSihBatteryVoltageCv(void)
{
    const float cv = hil.model.vbat * 100.0f;
    return cv > 0.0f ? (cv < 65535.0f ? (uint16_t)lrintf(cv) : 65535) : 0;
}

int32_t hilSihBatteryCurrentCa(void)
{
    return lrintf(hil.model.ibat * 100.0f);
}

// --- motor device ---------------------------------------------------------------------------------------------

static float throttleFromValue(uint16_t value)
{
#ifdef USE_DSHOT
    if (hilMotor.dshot) {
        if (value < DSHOT_MIN_THROTTLE) {
            return 0.0f;                                // stop, or a command
        }
        return (value - DSHOT_MIN_THROTTLE) * (1.0f / (DSHOT_MAX_THROTTLE - DSHOT_MIN_THROTTLE));
    }
#endif
    // analog protocols: 1000..2000 us
    if (value <= PWM_RANGE_MIN) {
        return 0.0f;
    }
    const float u = (value - PWM_RANGE_MIN) * (1.0f / (PWM_RANGE_MAX - PWM_RANGE_MIN));
    return u > 1.0f ? 1.0f : u;
}

static void hilMotorPostInit(void)
{
}

static bool hilMotorEnable(void)
{
    return true;            // nothing to enable: there is no output stage
}

static void hilMotorDisable(void)
{
}

static bool hilMotorIsEnabled(uint8_t index)
{
    return index < hilMotor.count;
}

static void hilMotorWriteInt(uint8_t index, uint16_t value)
{
    if (index >= hilMotor.count) {
        return;
    }
#ifdef USE_DSHOT
    if (hilMotor.dshot) {
        // as the DShot devices do: a queued command replaces the throttle value
        if (dshotCommandIsProcessing()) {
            value = dshotCommandGetCurrent(index);
        }
        motorDmaOutput_t *const motor = getMotorDmaOutput(index);
        motor->protocolControl.requestTelemetry = false;
        motor->protocolControl.value = value;           // dshot_command.c allMotorsAreIdle() reads it
    }
#endif
    hilMotor.pending[index] = value;
}

static void hilMotorWrite(uint8_t index, float value)
{
    hilMotorWriteInt(index, lrintf(value));
}

static void hilMotorUpdateComplete(void)
{
#ifdef USE_DSHOT
    if (hilMotor.dshot && !dshotCommandQueueEmpty()) {
        if (!dshotCommandOutputIsEnabled(hilMotor.count)) {
            return;                                     // command timing: no frame this loop, the ESC holds
        }
    }
#endif
    for (int i = 0; i < hilMotor.count && i < MAX_SUPPORTED_MOTORS; i++) {
        const uint16_t value = hilMotor.pending[i];
        hilMotor.applied[i] = value;
        if (i < HIL_SIH_MOTOR_COUNT) {
#ifdef USE_DSHOT
            if (hilMotor.dshot) {
                if (value == DSHOT_CMD_SPIN_DIRECTION_NORMAL) {
                    hilMotor.reversed[i] = false;
                } else if (value == DSHOT_CMD_SPIN_DIRECTION_REVERSED) {
                    hilMotor.reversed[i] = true;
                }
            }
#endif
            hilMotor.throttle[i] = throttleFromValue(value);
        }
    }
}

#ifdef USE_DSHOT_TELEMETRY
static uint16_t erpmToTelemetry(float erpm)
{
    // the ESC's GCR payload "eeem mmmm mmmm": period in us = m << e, mantissa normalised (EDT-safe)
    const float erpm100 = erpm * 0.01f;
    if (erpm100 < 9.2f) {
        return 0x0fff;                                  // too slow to time: reads as 0 rpm
    }
    uint32_t period = lrintf(600000.0f / erpm100);
    uint32_t e = 0;
    while (period > 511 && e < 7) {
        period = (period + 1) >> 1;
        e++;
    }
    if (period > 511) {
        return 0x0fff;
    }
    return (uint16_t)((e << 9) | period);
}
#endif

static bool hilMotorDecodeTelemetry(void)
{
#ifdef USE_DSHOT_TELEMETRY
    if (hilMotor.dshot && useDshotTelemetry) {
#ifdef USE_DSHOT_TELEMETRY_STATS
        const timeMs_t nowMs = millis();
#endif
        const float polePairs = motorConfig()->motorPoleCount * 0.5f;
        for (int i = 0; i < hilMotor.count && i < MAX_SUPPORTED_MOTORS; i++) {
            const float rpm = i < HIL_SIH_MOTOR_COUNT ? hilSihModelRotorRpm(&hil.model, &hil.params, i) : 0.0f;
            dshotTelemetryState.motorState[i].rawValue = erpmToTelemetry(rpm * polePairs);
            dshotTelemetryState.readCount++;
#ifdef USE_DSHOT_TELEMETRY_STATS
            updateDshotTelemetryQuality(&dshotTelemetryQuality[i], true, nowMs);
#endif
        }
        dshotTelemetryState.rawValueState = DSHOT_RAW_VALUE_STATE_NOT_PROCESSED;
    }
#endif
    return true;
}

static void hilMotorShutdown(void)
{
    for (int i = 0; i < HIL_SIH_MOTOR_COUNT; i++) {
        hilMotor.throttle[i] = 0.0f;
    }
}

static float hilConvertFromExternal(uint16_t externalValue)
{
#ifdef USE_DSHOT
    if (hilMotor.dshot) {
        return dshotConvertFromExternal(externalValue);
    }
#endif
    return (float)externalValue;
}

static uint16_t hilConvertToExternal(float motorValue)
{
#ifdef USE_DSHOT
    if (hilMotor.dshot) {
        return dshotConvertToExternal(motorValue);
    }
#endif
    return (uint16_t)motorValue;
}

motorDevice_t *hilSihMotorDevInit(const motorDevConfig_t *motorDevConfig, uint8_t motorCount)
{
    memset(&hilMotor, 0, sizeof(hilMotor));
    hilMotor.count = motorCount < MAX_SUPPORTED_MOTORS ? motorCount : MAX_SUPPORTED_MOTORS;
    hilMotor.dshot = isMotorProtocolDshot();
#ifdef USE_DSHOT_TELEMETRY
    useDshotTelemetry = hilMotor.dshot && motorDevConfig->useDshotTelemetry;
#endif

#ifndef SIMULATOR_BUILD
    // claim the ESC signal pins so nothing else can drive them, and hold them as pulled-up inputs (the idle
    // level of bidirectional DShot): an ESC sees no frame, ever
    for (int i = 0; i < hilMotor.count; i++) {
        const IO_t io = IOGetByTag(motorDevConfig->ioTags[i]);
        if (io && IOIsFreeOrPreinit(io)) {
            IOInit(io, OWNER_MOTOR, RESOURCE_INDEX(i));
            IOConfigGPIO(io, IOCFG_IPU);
        }
    }
#else
    UNUSED(motorDevConfig);
#endif

    hilMotor.dev.vTable.postInit = hilMotorPostInit;
    hilMotor.dev.vTable.convertExternalToMotor = hilConvertFromExternal;
    hilMotor.dev.vTable.convertMotorToExternal = hilConvertToExternal;
    hilMotor.dev.vTable.enable = hilMotorEnable;
    hilMotor.dev.vTable.disable = hilMotorDisable;
    hilMotor.dev.vTable.isMotorEnabled = hilMotorIsEnabled;
    hilMotor.dev.vTable.telemetryWait = NULL;
    hilMotor.dev.vTable.decodeTelemetry = hilMotorDecodeTelemetry;
    hilMotor.dev.vTable.updateInit = NULL;
    hilMotor.dev.vTable.write = hilMotorWrite;
    hilMotor.dev.vTable.writeInt = hilMotorWriteInt;
    hilMotor.dev.vTable.updateComplete = hilMotorUpdateComplete;
    hilMotor.dev.vTable.shutdown = hilMotorShutdown;
    return &hilMotor.dev;
}

// --- state stream and commands --------------------------------------------------------------------------------

static int serializeState(uint8_t *buf)
{
    hilSihStateMsg_t m;
    memset(&m, 0, sizeof(m));
    m.flags = (ARMING_FLAG(ARMED) ? HIL_FLAG_ARMED : 0)
        | (hil.model.resting ? HIL_FLAG_RESTING : 0)
        | (hil.model.contacts ? HIL_FLAG_CONTACT : 0)
        | (hil.frozen ? HIL_FLAG_FROZEN : 0)
        | (hil.lockout ? HIL_FLAG_LOCKOUT : 0)
        | (FLIGHT_MODE(ANGLE_MODE) ? HIL_FLAG_ANGLE : 0)
        | (failsafeIsActive() ? HIL_FLAG_FAILSAFE : 0)
        | (!gyroIsCalibrationComplete() ? HIL_FLAG_GYRO_CAL : 0);
    m.seq = hil.seq++;
    m.tFcUs = hil.stepAtUs;
    m.tSimUs = hil.simTimeUs;
    for (int k = 0; k < 3; k++) {
        m.pos[k] = hil.model.pos[k];
        m.vel[k] = hil.model.vel[k];
        m.rate[k] = hil.model.rate[k];
        m.specificForce[k] = hil.model.specificForce[k];
    }
    for (int k = 0; k < 4; k++) {
        m.q[k] = hil.model.q[k];
        m.motorCmd[k] = hilSihProtoScale1e4(hilMotor.throttle[k]);
        m.motorOut[k] = hilSihProtoScale1e4(hil.model.out[k]);
    }
    const float mv = hil.model.vbat * 1000.0f;
    m.vbatMv = mv > 0.0f ? (mv < 65535.0f ? (uint16_t)lrintf(mv) : 65535) : 0;
    const float ca = hil.model.ibat * 100.0f;
    m.ibatCa = ca > 0.0f ? (ca < 65535.0f ? (uint16_t)lrintf(ca) : 65535) : 0;
    m.vbatRealMv = hil.realVbatCv < 6553 ? hil.realVbatCv * 10 : 65535;
    m.soc = hilSihProtoScale1e4(hil.model.soc);
    m.faults = hil.model.faults < 255 ? hil.model.faults : 255;
#ifdef USE_ADC_INTERNAL
    const int16_t t = getCoreTemperatureCelsius();
    m.coreTempC = t < -127 ? -127 : (t > 127 ? 127 : (int8_t)t);
#else
    m.coreTempC = INT8_MIN;
#endif
    m.armingDisableFlags = getArmingDisableFlags();
    m.overruns = hil.overruns < 65535 ? hil.overruns : 65535;
    return hilSihProtoWriteState(buf, HIL_STATE_PAYLOAD_SIZE, &m);
}

static int serializeInfo(uint8_t *buf)
{
    hilSihInfoMsg_t m;
    memset(&m, 0, sizeof(m));
    m.modelRateHz = 1000000 / hil.stepUs;
    m.gyroRateHz = gyro.sampleRateHz;
    m.streamRateHz = hil.streamRateHz;
    m.motorCount = HIL_SIH_MOTOR_COUNT;
    m.flags = (hil.params.propsOut ? 1 : 0) | ((hilMotor.dshot && isMotorProtocolBidirDshot()) ? 2 : 0)
#ifdef SIMULATOR_BUILD
        | 4
#endif
        ;
    m.mass = hil.params.mass;
    m.arm = hil.params.arm;
    for (int k = 0; k < 3; k++) {
        m.inertia[k] = hil.params.inertia[k];
    }
    m.thrustMax = hil.params.thrustMax;
    m.torqueRatio = hil.params.torqueRatio;
    m.motorTau = hil.params.motorTauUp;
    m.dragLin = hil.params.dragLin;
    m.dragRot = hil.params.dragRot;
    m.cgHeight = hil.params.cgHeight;
    m.kvRpm = hil.params.kv * (60.0f / TWO_PI_F);
    m.vRefCell = hil.params.vRefCell;
    return hilSihProtoWriteInfo(buf, HIL_INFO_PAYLOAD_SIZE, &m);
}

static hilSihCmdStatus_e applyCmd(const hilSihCmd_t *c, mspDescriptor_t desc)
{
    if (desc == hil.streamDesc) {
        hil.streamLastCmdMs = millis();                 // any command from the streaming host renews its lease
    }
    switch (c->op) {
    case HIL_CMD_PING:
        return HIL_CMD_OK;

    case HIL_CMD_RESET:
        if (ARMING_FLAG(ARMED) && !(c->u.reset.flags & HIL_RESET_ALLOW_ARMED)) {
            return HIL_CMD_ERR_ARMED;
        }
        hilReset(c->u.reset.pos, c->u.reset.roll, c->u.reset.pitch, c->u.reset.yaw,
            (c->u.reset.flags & HIL_RESET_KEEP_BATTERY) != 0);
        return HIL_CMD_OK;

    case HIL_CMD_FREEZE:
        // held where it is; released, it starts from rest (a quad let go from the hand)
        hil.frozen = c->u.freeze.on;
        if (hil.frozen) {
            freezeState();
        }
        return HIL_CMD_OK;

    case HIL_CMD_GUST:
        for (int k = 0; k < 3; k++) {
            hil.input.extForce[k] = c->u.gust.durationMs ? c->u.gust.force[k] : 0.0f;
            hil.input.extTorque[k] = c->u.gust.durationMs ? c->u.gust.torque[k] : 0.0f;
        }
        hil.gustActive = c->u.gust.durationMs > 0;
        hil.gustEndUs = micros() + c->u.gust.durationMs * 1000;
        return HIL_CMD_OK;

    case HIL_CMD_WIND:
        for (int k = 0; k < 3; k++) {
            hil.input.wind[k] = c->u.wind.wind[k];
        }
        return HIL_CMD_OK;

    case HIL_CMD_MOTOR:
        for (int i = 0; i < HIL_SIH_MOTOR_COUNT; i++) {
            if (c->u.motor.mask & (1 << i)) {
                hil.input.thrustScale[i] = c->u.motor.thrustPercent * 0.01f;
            }
        }
        return HIL_CMD_OK;

    case HIL_CMD_STREAM:
        hil.streamDesc = desc;
        hil.streamRateHz = c->u.stream.rateHz;
        hil.streamLeaseMs = c->u.stream.leaseMs;
        hil.streamLastCmdMs = millis();
        hil.streamNextUs = micros();
        return HIL_CMD_OK;

    case HIL_CMD_BATTERY:
        hil.model.soc = c->u.battery.soc * 1e-4f;
        hil.model.vbat = hil.params.cells * hilSihModelCellOcv(hil.model.soc);
        return HIL_CMD_OK;

    default:
        return HIL_CMD_ERR_OP;
    }
}

int hilSihMspCommand(int mspDescriptor, int16_t cmdMSP, sbuf_t *src, sbuf_t *dst)
{
    uint8_t buf[HIL_STATE_PAYLOAD_SIZE > HIL_INFO_PAYLOAD_SIZE ? HIL_STATE_PAYLOAD_SIZE : HIL_INFO_PAYLOAD_SIZE];

    switch ((uint16_t)cmdMSP) {
    case MSP2_HIL_STATE: {
        const int n = serializeState(buf);
        if (n > 0) {
            sbufWriteData(dst, buf, n);
        }
        return MSP_RESULT_ACK;
    }
    case MSP2_HIL_INFO: {
        const int n = serializeInfo(buf);
        if (n > 0) {
            sbufWriteData(dst, buf, n);
        }
        return MSP_RESULT_ACK;
    }
    case MSP2_HIL_CMD: {
        const int len = sbufBytesRemaining(src);
        uint8_t op = 0xff;
        hilSihCmdStatus_e status;
        if (len > 32) {
            op = sbufReadU8(src);
            sbufAdvance(src, len - 1);
            status = HIL_CMD_ERR_LENGTH;
        } else {
            uint8_t in[32];
            sbufReadData(src, in, len);
            hilSihCmd_t cmd;
            status = hilSihProtoParseCmd(in, len, &cmd);
            if (len > 0) {
                op = in[0];
            }
            if (status == HIL_CMD_OK && hil.initialised) {
                status = applyCmd(&cmd, mspDescriptor);
            }
        }
        sbufWriteU8(dst, op);
        sbufWriteU8(dst, status);
        sbufWriteU16(dst, hil.seq);
        return MSP_RESULT_ACK;
    }
    default:
        return MSP_RESULT_CMD_UNKNOWN;
    }
}

static void streamUpdate(timeUs_t now)
{
    if (!hil.streamRateHz || cliMode) {
        return;
    }
    if (hil.streamLeaseMs && cmp32(millis(), hil.streamLastCmdMs) > (int32_t)hil.streamLeaseMs) {
        hil.streamRateHz = 0;                           // the host went quiet
        return;
    }
    if (cmpTimeUs(now, hil.streamNextUs) < 0) {
        return;
    }
    const uint32_t period = 1000000 / hil.streamRateHz;
    hil.streamNextUs += period;
    if (cmpTimeUs(now, hil.streamNextUs) >= 0) {
        hil.streamNextUs = now + period;                // fell behind: no burst to catch up
    }
    uint8_t buf[HIL_STATE_PAYLOAD_SIZE];
    const int n = serializeState(buf);
    if (n > 0 && mspSerialPushV2NonBlocking(hil.streamDesc, MSP2_HIL_STATE, buf, n) > 0) {
        hil.streamSent++;
    } else {
        hil.streamDropped++;
    }
}

// --- VTX, OSD, status -----------------------------------------------------------------------------------------

uint8_t hilSihVtxPowerIndex(void)
{
    // the lowest power level of the VTX table, armed or not (on USB the board has no airflow)
    return VTX_TABLE_DEFAULT_POWER;
}

static void vtxUpdate(timeUs_t now)
{
#ifdef USE_VTX_COMMON
    if (!hilSihConfig()->vtxPit || hil.vtxPitAttempts >= HIL_VTX_PIT_ATTEMPTS || ARMING_FLAG(ARMED)
        || cmpTimeUs(now, hil.vtxNextTryUs) < 0) {
        return;
    }
    hil.vtxNextTryUs = now + 2000000;
    vtxDevice_t *vtxDevice = vtxCommonDevice();
    if (!vtxDevice || !vtxCommonDeviceIsReady(vtxDevice)) {
        return;
    }
    unsigned status;
    if (vtxCommonGetStatus(vtxDevice, &status) && (status & VTX_STATUS_PIT_MODE)) {
        hil.vtxPitAttempts = HIL_VTX_PIT_ATTEMPTS;      // in pit mode: done
        return;
    }
    // RAM only, no settings change; SmartAudio before 2.1 cannot enter pit mode by command and stays at the
    // lowest power level
    vtxCommonSetPitMode(vtxDevice, true);
    hil.vtxPitRequested = true;
    hil.vtxPitAttempts++;
#else
    UNUSED(now);
#endif
}

void hilSihOsdDraw(displayPort_t *displayPort)
{
    const char *text = hil.lockout ? "HIL LOCKOUT: BATTERY" : "HIL SIM - NOT FOR FLIGHT";
    const int len = strlen(text);
    const int x = displayPort->cols > len ? (displayPort->cols - len) / 2 : 0;
    const int y = displayPort->rows >= 13 ? 1 : 0;     // row 0 can be lost in the overscan of analog goggles
    displayWrite(displayPort, x, y, hil.lockout ? DISPLAYPORT_SEVERITY_CRITICAL : DISPLAYPORT_SEVERITY_NORMAL, text);
}

void hilSihGetStatus(hilSihStatus_t *st)
{
    memset(st, 0, sizeof(*st));
    st->lockout = hil.lockout;
    st->frozen = hil.frozen;
    st->resting = hil.model.resting;
    st->realVbatCv = hil.realVbatCv;
    st->simVbatCv = hilSihBatteryVoltageCv();
    const int32_t ca = hilSihBatteryCurrentCa();
    st->simIbatCa = ca > 0 ? (ca < 65535 ? ca : 65535) : 0;
    st->socPercent = (uint8_t)lrintf(hil.model.soc * 100.0f);
    st->simTimeMs = hil.simTimeUs / 1000;
    for (int k = 0; k < 3; k++) {
        st->posMm[k] = lrintf(hil.model.pos[k] * 1000.0f);
    }
    st->faults = hil.model.faults;
    st->overruns = hil.overruns;
    st->modelRateHz = hil.stepUs ? 1000000 / hil.stepUs : 0;
    st->streamRateHz = hil.streamRateHz;
    st->streamSent = hil.streamSent;
    st->streamDropped = hil.streamDropped;
    st->vtxPitRequested = hil.vtxPitRequested;
}

// --- init and task --------------------------------------------------------------------------------------------

void hilSihInit(void)
{
    const hilSihConfig_t *c = hilSihConfig();
    paramsFromConfig(&hil.params, c);
    uint32_t rate = c->rateHz;
    if (rate < 250) {
        rate = 250;
    } else if (rate > 8000) {
        rate = 8000;
    }
    hil.stepUs = 1000000 / rate;
    hil.dt = hil.stepUs * 1e-6f;
    const float start[3] = { c->startXCm * 0.01f, c->startYCm * 0.01f, 0.0f };
    hilReset(start, 0.0f, 0.0f, c->startYawDeg * (M_PIf / 180.0f), false);
    hil.rng = c->seed ? c->seed * 2654435761u : (micros() | 1u);
    if (!hil.rng) {
        hil.rng = 1;
    }
#ifdef USE_ACC
    if (accelerationRuntime.accelerationTrims) {
        for (int k = 0; k < 3; k++) {
            hil.accTrim[k] = accelerationRuntime.accelerationTrims->raw[k];
        }
    }
#endif
    hil.streamDesc = -1;
    hil.stepAtUs = micros();
    hil.sampleUs = hil.stepAtUs;
    hil.vibLastUs = hil.stepAtUs;
    hil.vtxNextTryUs = hil.stepAtUs + 3000000;          // let the VTX driver find its device first
    hil.initialised = true;
}

void hilSihTask(timeUs_t currentTimeUs)
{
    checkRealBattery();
    if (hil.lockout && ARMING_FLAG(ARMED)) {
        disarm(DISARM_REASON_ARMING_DISABLED);
    }
    streamUpdate(currentTimeUs);
    vtxUpdate(currentTimeUs);
}

#endif // USE_HIL_SIH
