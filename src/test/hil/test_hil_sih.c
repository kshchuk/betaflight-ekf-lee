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
 * Host tests of the HIL-SIH model and MSP payloads (src/main/hil/hil_sih_model.c, hil_sih_proto.c). They need no
 * Betaflight test framework: `make -C src/test/hil` builds and runs them with the host compiler, once as is and
 * once with -ffast-math like the firmware. `./test_hil_sih --vectors` prints the protocol test vectors of
 * HIL_STATE_SPEC.md.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "hil/hil_sih_model.h"
#include "hil/hil_sih_proto.h"

static int failures;
static int checks;

#define CHECK(cond, ...) do { \
    checks++; \
    if (!(cond)) { \
        failures++; \
        printf("FAIL %s:%d: ", __FILE__, __LINE__); \
        printf(__VA_ARGS__); \
        printf("\n"); \
    } \
} while (0)

#define DT 0.001f

static const float G = HIL_SIH_GRAVITY;

static void cmdAll(hilSihModelInput_t *in, float u)
{
    for (int i = 0; i < HIL_SIH_MOTOR_COUNT; i++) {
        in->cmd[i] = u;
    }
}

static void run(hilSihModelState_t *s, const hilSihModelParams_t *p, const hilSihModelInput_t *in, float seconds)
{
    const int n = (int)lrintf(seconds / DT);
    for (int k = 0; k < n; k++) {
        hilSihModelStep(s, p, in, DT);
    }
}

static void euler(const float q[4], float *roll, float *pitch, float *yaw)
{
    float R[3][3];
    hilSihQuatToMatrix(q, R);
    *roll = atan2f(R[2][1], R[2][2]);
    *pitch = -asinf(fmaxf(-1.0f, fminf(1.0f, R[2][0])));
    *yaw = atan2f(R[1][0], R[0][0]);
}

// a battery that holds the cell at the reference voltage: motor output = command, as in whoop's QuadModel
static void idealBattery(hilSihModelParams_t *p)
{
    p->vRefCell = hilSihModelCellOcv(1.0f);
    p->rInternal = 0.0f;
    p->avionicsCurrent = 0.0f;
    p->capacity = 0.0f;         // no drain
}

static float hoverCommand(const hilSihModelParams_t *p)
{
    return sqrtf(p->mass * G / (4.0f * p->thrustMax));
}

static void testQuaternion(void)
{
    float q[4];
    hilSihQuatFromEuler(q, 0.1f, -0.2f, 0.3f);
    float r, pi, y;
    euler(q, &r, &pi, &y);
    CHECK(fabsf(r - 0.1f) < 1e-5f && fabsf(pi + 0.2f) < 1e-5f && fabsf(y - 0.3f) < 1e-5f,
        "euler round trip %f %f %f", (double)r, (double)pi, (double)y);
    // pitch > 0 is nose down: the body x axis points below the horizon
    hilSihQuatFromEuler(q, 0.0f, 0.3f, 0.0f);
    float R[3][3];
    hilSihQuatToMatrix(q, R);
    CHECK(R[2][0] < -0.2f, "positive pitch must point the nose down, R20 = %f", (double)R[2][0]);
}

static void testRestOnFloor(void)
{
    hilSihModelParams_t p;
    hilSihModelDefaults(&p);
    hilSihModelState_t s = { 0 };
    hilSihModelInput_t in;
    hilSihModelInputInit(&in);
    const float start[3] = { 0.0f, 0.0f, 0.0f };
    hilSihModelReset(&s, &p, start, 0.0f, 0.0f, 0.3f);
    CHECK(s.resting && fabsf(s.pos[2] - p.cgHeight) < 1e-6f, "reset on the floor rests at the CG height");
    run(&s, &p, &in, 2.0f);
    CHECK(s.resting, "stays asleep");
    CHECK(fabsf(s.specificForce[2] - G) < 1e-4f && fabsf(s.specificForce[0]) < 1e-6f, "accelerometer reads +1 g");
    CHECK(s.rate[0] == 0.0f && s.rate[1] == 0.0f && s.rate[2] == 0.0f, "gyro reads exactly 0 at rest");

    // idle motors (dynamic idle at ~3000 rpm) do not wake it
    cmdAll(&in, 0.05f);
    run(&s, &p, &in, 1.0f);
    CHECK(s.resting, "idle thrust keeps it on the floor");
    CHECK(fabsf(s.pos[0]) < 1e-6f && fabsf(s.pos[1]) < 1e-6f, "no drift at idle");
}

static void testDropAndSettle(void)
{
    hilSihModelParams_t p;
    hilSihModelDefaults(&p);
    hilSihModelState_t s = { 0 };
    hilSihModelInput_t in;
    hilSihModelInputInit(&in);
    const float start[3] = { 0.2f, -0.1f, 0.30f };
    hilSihModelReset(&s, &p, start, 0.35f, -0.2f, 1.0f);
    CHECK(!s.resting, "starts in the air");
    float vzMin = 0.0f;
    float zMin = 1.0f;
    for (int k = 0; k < 4000; k++) {
        hilSihModelStep(&s, &p, &in, DT);
        vzMin = fminf(vzMin, s.vel[2]);
        zMin = fminf(zMin, s.pos[2]);
    }
    float r, pi, y;
    euler(s.q, &r, &pi, &y);
    CHECK(vzMin < -2.0f, "it fell (vz min %f)", (double)vzMin);
    CHECK(s.resting, "came to rest after the drop (z %f, v %f %f %f)", (double)s.pos[2], (double)s.vel[0], (double)s.vel[1], (double)s.vel[2]);
    CHECK(fabsf(r) < 0.02f && fabsf(pi) < 0.02f, "rests level on the ducts (roll %f pitch %f)", (double)r, (double)pi);
    CHECK(fabsf(s.pos[2] - p.cgHeight) < 0.001f, "rests at the CG height (z %f)", (double)s.pos[2]);
    CHECK(zMin > 0.0f, "never went through the floor (z min %f)", (double)zMin);
    CHECK(s.faults == 0, "no model faults");
    CHECK(fabsf(s.specificForce[2] - G * cosf(r) * cosf(pi)) < 0.05f, "accelerometer at rest after the drop");

    // dropped upside down from 30 cm: it hits a duct rim off its centre of mass, tumbles (as a real whoop can)
    // and must still end up asleep somewhere above the floor
    hilSihModelReset(&s, &p, start, 3.0f, 0.0f, 0.0f);
    zMin = 1.0f;
    for (int k = 0; k < 6000; k++) {
        hilSihModelStep(&s, &p, &in, DT);
        zMin = fminf(zMin, s.pos[2]);
    }
    CHECK(s.resting && s.faults == 0 && zMin > 0.0f, "tumbling drop ends at rest (resting %d, z min %f)", s.resting, (double)zMin);

    // put down upside down: rests on the canopy and the duct tops (a crash, it does not right itself)
    const float low[3] = { 0.0f, 0.0f, 0.03f };
    hilSihModelReset(&s, &p, low, 3.14159265f, 0.0f, 0.0f);
    run(&s, &p, &in, 3.0f);
    euler(s.q, &r, &pi, &y);
    CHECK(s.resting && fabsf(r) > 2.6f, "rests inverted (roll %f, resting %d)", (double)r, s.resting);
    CHECK(s.pos[2] > 0.0f && s.pos[2] < 0.03f && s.faults == 0, "inverted rest just above the floor (z %f)", (double)s.pos[2]);
    CHECK(s.specificForce[2] < -9.0f, "the accelerometer reads -1 g upside down (%f)", (double)s.specificForce[2]);
}

static void testHover(void)
{
    hilSihModelParams_t p;
    hilSihModelDefaults(&p);
    idealBattery(&p);
    hilSihModelState_t s = { 0 };
    hilSihModelInput_t in;
    hilSihModelInputInit(&in);
    const float start[3] = { 0.0f, 0.0f, 1.0f };
    hilSihModelReset(&s, &p, start, 0.0f, 0.0f, 0.0f);
    const float u = hoverCommand(&p);
    for (int i = 0; i < HIL_SIH_MOTOR_COUNT; i++) {
        s.out[i] = u;           // motors already at hover speed
    }
    cmdAll(&in, u);
    run(&s, &p, &in, 2.0f);
    CHECK(fabsf(s.vel[2]) < 1e-3f && fabsf(s.pos[2] - 1.0f) < 1e-3f, "holds height at the hover command (z %f vz %f)", (double)s.pos[2], (double)s.vel[2]);
    CHECK(fabsf(s.specificForce[2] - G) < 1e-3f, "accelerometer reads 1 g in hover (%f)", (double)s.specificForce[2]);
    CHECK(fabsf(s.rate[0]) < 1e-5f && fabsf(s.rate[1]) < 1e-5f && fabsf(s.rate[2]) < 1e-5f, "symmetric thrust: no rotation");

    // Meteor75 defaults: hover at 0.42 stick needs ~0.394 output at the reference cell voltage
    hilSihModelDefaults(&p);
    const float uh = hoverCommand(&p);
    CHECK(fabsf(uh - 0.3945f) < 0.002f, "default thrust_max hovers at %f output", (double)uh);
    const float rpm = uh * p.kv * p.vRefCell * 60.0f / 6.2831853f;
    CHECK(rpm > 25000.0f && rpm < 35000.0f, "hover rpm %f", (double)rpm);

    // with the default pack the terminal voltage at hover current is in a plausible place
    hilSihModelReset(&s, &p, start, 0.0f, 0.0f, 0.0f);
    cmdAll(&in, uh * p.vRefCell / 3.9f);
    run(&s, &p, &in, 0.5f);
    CHECK(s.ibat > 2.0f && s.ibat < 5.0f, "hover current %f A", (double)s.ibat);
    CHECK(s.vbat > 3.8f && s.vbat < 4.35f, "pack voltage under hover load %f V", (double)s.vbat);
}

static void testSigns(void)
{
    // Betaflight frames: body FLU; positive rates roll right, pitch nose down, yaw counter-clockwise from above
    hilSihModelParams_t p;
    hilSihModelDefaults(&p);
    idealBattery(&p);
    const float u = hoverCommand(&p);
    const float start[3] = { 0.0f, 0.0f, 2.0f };
    hilSihModelState_t s = { 0 };
    hilSihModelInput_t in;

    // more thrust on the left motors (3, 4): roll right
    hilSihModelInputInit(&in);
    hilSihModelReset(&s, &p, start, 0.0f, 0.0f, 0.0f);
    cmdAll(&in, u);
    in.cmd[2] = in.cmd[3] = u * 1.1f;
    run(&s, &p, &in, 0.05f);
    CHECK(s.rate[0] > 0.1f && fabsf(s.rate[1]) < 0.01f, "left motors up: roll right (%f %f)", (double)s.rate[0], (double)s.rate[1]);

    // more thrust on the rear motors (1, 3): nose down = positive pitch rate, as Betaflight's mixer expects
    hilSihModelInputInit(&in);
    hilSihModelReset(&s, &p, start, 0.0f, 0.0f, 0.0f);
    cmdAll(&in, u);
    in.cmd[0] = in.cmd[2] = u * 1.1f;
    run(&s, &p, &in, 0.05f);
    CHECK(s.rate[1] > 0.1f && fabsf(s.rate[0]) < 0.01f, "rear motors up: nose down (%f %f)", (double)s.rate[1], (double)s.rate[0]);
    float r, pi, y;
    euler(s.q, &r, &pi, &y);
    CHECK(pi > 0.0f, "positive pitch rate gives positive pitch (%f)", (double)pi);

    // props out (yaw_motors_reversed ON): motors 2 and 3 spin clockwise; speeding them up yaws counter-clockwise,
    // which is what Betaflight's mixer does for a positive yaw PID output when yaw_motors_reversed is ON
    hilSihModelInputInit(&in);
    hilSihModelReset(&s, &p, start, 0.0f, 0.0f, 0.0f);
    cmdAll(&in, u);
    in.cmd[1] = in.cmd[2] = u * 1.1f;
    run(&s, &p, &in, 0.1f);
    CHECK(s.rate[2] > 0.05f, "props out, motors 2 and 3 up: yaw CCW (%f)", (double)s.rate[2]);
    CHECK(fabsf(s.rate[0]) < 0.01f && fabsf(s.rate[1]) < 0.01f, "pure yaw (%f %f)", (double)s.rate[0], (double)s.rate[1]);

    // props in: the same motors spin counter-clockwise and yaw it clockwise
    p.propsOut = false;
    hilSihModelReset(&s, &p, start, 0.0f, 0.0f, 0.0f);
    run(&s, &p, &in, 0.1f);
    CHECK(s.rate[2] < -0.05f, "props in, motors 2 and 3 up: yaw CW (%f)", (double)s.rate[2]);
    p.propsOut = true;

    // tilted thrust accelerates the body along its tilt: roll right moves it to the right (-y)
    hilSihModelInputInit(&in);
    const float ut = u / sqrtf(cosf(0.2f));         // holds height at 0.2 rad of tilt
    hilSihModelReset(&s, &p, start, 0.2f, 0.0f, 0.0f);
    cmdAll(&in, ut);
    for (int i = 0; i < HIL_SIH_MOTOR_COUNT; i++) {
        s.out[i] = ut;
    }
    run(&s, &p, &in, 0.3f);
    CHECK(s.vel[1] < -0.05f && fabsf(s.vel[2]) < 0.01f, "rolled right: moves right (vy %f vz %f)", (double)s.vel[1], (double)s.vel[2]);
    // a nose-down pitch moves it forward (+x)
    hilSihModelReset(&s, &p, start, 0.0f, 0.2f, 0.0f);
    for (int i = 0; i < HIL_SIH_MOTOR_COUNT; i++) {
        s.out[i] = ut;
    }
    run(&s, &p, &in, 0.3f);
    CHECK(s.vel[0] > 0.05f && fabsf(s.vel[2]) < 0.01f, "nose down: moves forward (vx %f)", (double)s.vel[0]);
}

static void testMotorLagAndReverse(void)
{
    hilSihModelParams_t p;
    hilSihModelDefaults(&p);
    idealBattery(&p);
    hilSihModelState_t s = { 0 };
    hilSihModelInput_t in;
    hilSihModelInputInit(&in);
    const float start[3] = { 0.0f, 0.0f, 0.0f };
    hilSihModelReset(&s, &p, start, 0.0f, 0.0f, 0.0f);
    cmdAll(&in, 0.3f);
    run(&s, &p, &in, p.motorTauUp);
    const float expect = 0.3f * (1.0f - expf(-1.0f));
    CHECK(fabsf(s.out[0] - expect) < 0.01f, "first-order lag: %f after tau, expected %f", (double)s.out[0], (double)expect);

    // a reversal request only takes effect once the rotor has spun down
    run(&s, &p, &in, 0.2f);
    in.reversed[0] = true;
    hilSihModelStep(&s, &p, &in, DT);
    CHECK(!s.reversed[0] && s.out[0] > 0.2f, "still forward right after the request");
    run(&s, &p, &in, 0.3f);
    CHECK(s.reversed[0], "reversed after spinning down");
    CHECK(s.thrust[0] < 0.0f, "a reversed prop pulls down (%f)", (double)s.thrust[0]);
}

static void testFloorTakeoffAndLanding(void)
{
    hilSihModelParams_t p;
    hilSihModelDefaults(&p);
    idealBattery(&p);
    hilSihModelState_t s = { 0 };
    hilSihModelInput_t in;
    hilSihModelInputInit(&in);
    const float start[3] = { 0.0f, 0.0f, 0.0f };
    hilSihModelReset(&s, &p, start, 0.0f, 0.0f, 0.0f);
    const float u = hoverCommand(&p);
    cmdAll(&in, u * 1.15f);
    run(&s, &p, &in, 0.8f);
    CHECK(!s.resting && s.pos[2] > 0.1f, "takes off above hover thrust (z %f)", (double)s.pos[2]);
    float r, pi, y;
    euler(s.q, &r, &pi, &y);
    CHECK(fabsf(r) < 1e-3f && fabsf(pi) < 1e-3f, "straight up (roll %f pitch %f)", (double)r, (double)pi);
    // gentle landing: a bit under hover thrust
    cmdAll(&in, u * 0.95f);
    run(&s, &p, &in, 4.0f);
    cmdAll(&in, 0.05f);
    run(&s, &p, &in, 1.0f);
    CHECK(s.resting, "back asleep on the floor (z %f)", (double)s.pos[2]);
    CHECK(fabsf(s.pos[2] - p.cgHeight) < 0.001f, "at the CG height (z %f)", (double)s.pos[2]);
    CHECK(s.faults == 0, "no faults");
}

static void testBattery(void)
{
    hilSihModelParams_t p;
    hilSihModelDefaults(&p);
    hilSihModelState_t s = { 0 };
    hilSihModelInput_t in;
    hilSihModelInputInit(&in);
    const float start[3] = { 0.0f, 0.0f, 1.0f };
    hilSihModelReset(&s, &p, start, 0.0f, 0.0f, 0.0f);
    CHECK(fabsf(s.vbat - 4.35f) < 1e-4f && s.soc == 1.0f, "full LiHV pack (%f V)", (double)s.vbat);
    cmdAll(&in, 0.4f);
    run(&s, &p, &in, 10.0f);
    CHECK(s.soc < 0.999f && s.soc > 0.9f, "10 s of hover drains a little (soc %f)", (double)s.soc);
    CHECK(fabsf(s.drawnAs - (1.0f - s.soc) * p.capacity) < 0.01f * p.capacity, "charge bookkeeping");
    CHECK(s.vbat < 4.30f, "voltage sags under load (%f)", (double)s.vbat);

    // a fault reset keeps the battery
    const float soc = s.soc;
    s.pos[2] = -1.0f;
    hilSihModelStep(&s, &p, &in, DT);
    CHECK(s.faults == 1, "tunnelling through the floor is a fault");
    CHECK(fabsf(s.soc - soc) < 1e-3f, "fault reset keeps the state of charge (%f, was %f)", (double)s.soc, (double)soc);
    CHECK(s.resting && fabsf(s.pos[2] - p.cgHeight) < 1e-6f, "fault reset puts it on the floor");
}

static uint32_t rng = 12345;

static float randf(void)
{
    rng ^= rng << 13;
    rng ^= rng >> 17;
    rng ^= rng << 5;
    return (float)(rng >> 8) / 16777216.0f;
}

static void testStability(void)
{
    // 20 minutes of random commands, crashes and gusts at 1 kHz in float32: nothing may blow up
    hilSihModelParams_t p;
    hilSihModelDefaults(&p);
    p.groundEffect = 1.0f;
    p.rotorInertia = 2.0e-9f;
    hilSihModelState_t s = { 0 };
    hilSihModelInput_t in;
    hilSihModelInputInit(&in);
    const float start[3] = { 0.0f, 0.0f, 0.0f };
    hilSihModelReset(&s, &p, start, 0.0f, 0.0f, 0.0f);
    float maxRate = 0.0f;
    float maxNormErr = 0.0f;
    for (int k = 0; k < 20 * 60 * 1000; k++) {
        if (k % 50 == 0) {
            for (int i = 0; i < HIL_SIH_MOTOR_COUNT; i++) {
                in.cmd[i] = randf() < 0.1f ? 1.0f : 0.5f * randf();
            }
            const bool gust = randf() < 0.05f;
            for (int j = 0; j < 3; j++) {
                in.extForce[j] = gust ? 0.2f * (randf() - 0.5f) : 0.0f;
                in.extTorque[j] = gust ? 0.002f * (randf() - 0.5f) : 0.0f;
            }
        }
        hilSihModelStep(&s, &p, &in, DT);
        for (int j = 0; j < 3; j++) {
            maxRate = fmaxf(maxRate, fabsf(s.rate[j]));
        }
        const float n = sqrtf(s.q[0] * s.q[0] + s.q[1] * s.q[1] + s.q[2] * s.q[2] + s.q[3] * s.q[3]);
        maxNormErr = fmaxf(maxNormErr, fabsf(n - 1.0f));
        if (s.pos[2] > 30.0f) {
            const float back[3] = { 0.0f, 0.0f, 0.0f };
            hilSihModelReset(&s, &p, back, 0.0f, 0.0f, 0.0f);
        }
    }
    bool finite = true;
    for (int j = 0; j < 3; j++) {
        finite = finite && hilSihIsFinite(s.pos[j]) && hilSihIsFinite(s.vel[j]) && hilSihIsFinite(s.rate[j]);
    }
    CHECK(finite, "state finite after 20 min");
    CHECK(s.faults == 0, "no model faults in 20 min of abuse (%u)", (unsigned)s.faults);
    CHECK(maxNormErr < 1e-5f, "quaternion stays normalised (%g)", (double)maxNormErr);
    CHECK(maxRate < 200.0f, "rates bounded (%f rad/s)", (double)maxRate);
    CHECK(s.pos[2] > -0.01f, "above the floor");
}

// --- protocol -------------------------------------------------------------------------------------------------

static void hex(const char *name, const uint8_t *b, int n)
{
    printf("%s (%d bytes):\n", name, n);
    for (int i = 0; i < n; i++) {
        printf("%02x%s", b[i], (i % 16 == 15 || i == n - 1) ? "\n" : " ");
    }
}

static void stateVector1(hilSihStateMsg_t *m)
{
    // disarmed, asleep on the floor in front of the chessboard
    memset(m, 0, sizeof(*m));
    m->flags = HIL_FLAG_RESTING | HIL_FLAG_CONTACT;
    m->seq = 0x1234;
    m->tFcUs = 123456789;
    m->tSimUs = 5000000;
    m->pos[0] = 0.5f; m->pos[1] = -0.25f; m->pos[2] = 0.012f;
    m->q[0] = 1.0f;
    m->specificForce[2] = 9.80665f;
    m->vbatMv = 4350;
    m->ibatCa = 35;
    m->vbatRealMv = 120;
    m->soc = 10000;
    m->coreTempC = 41;
    m->armingDisableFlags = 1u << 9;    // BOOTGRACE
}

static void stateVector2(hilSihStateMsg_t *m)
{
    // armed in ANGLE, hovering
    memset(m, 0, sizeof(*m));
    m->flags = HIL_FLAG_ARMED | HIL_FLAG_ANGLE;
    m->seq = 65535;
    m->tFcUs = 0xFFFFFF00u;
    m->tSimUs = 12345678;
    m->pos[0] = 1.25f; m->pos[1] = 2.5f; m->pos[2] = 1.0f;
    m->vel[0] = 0.125f; m->vel[1] = -0.5f; m->vel[2] = 0.0625f;
    m->q[0] = 0.5f; m->q[1] = 0.5f; m->q[2] = -0.5f; m->q[3] = 0.5f;
    m->rate[0] = 0.25f; m->rate[1] = -1.5f; m->rate[2] = 3.0f;
    m->specificForce[0] = 0.75f; m->specificForce[1] = -0.375f; m->specificForce[2] = 9.75f;
    m->motorCmd[0] = 3950; m->motorCmd[1] = 4010; m->motorCmd[2] = 3990; m->motorCmd[3] = 10000;
    m->motorOut[0] = 3900; m->motorOut[1] = 3950; m->motorOut[2] = 3960; m->motorOut[3] = 4000;
    m->vbatMv = 3912;
    m->ibatCa = 412;
    m->vbatRealMv = 0;
    m->soc = 8765;
    m->faults = 2;
    m->coreTempC = -5;
    m->armingDisableFlags = 0;
    m->overruns = 7;
}

static void infoVector(hilSihInfoMsg_t *m)
{
    memset(m, 0, sizeof(*m));
    hilSihModelParams_t p;
    hilSihModelDefaults(&p);
    m->modelRateHz = 1000;
    m->gyroRateHz = 8000;
    m->streamRateHz = 200;
    m->motorCount = 4;
    m->flags = 0x03;
    m->mass = p.mass;
    m->arm = p.arm;
    for (int k = 0; k < 3; k++) {
        m->inertia[k] = p.inertia[k];
    }
    m->thrustMax = p.thrustMax;
    m->torqueRatio = p.torqueRatio;
    m->motorTau = p.motorTauUp;
    m->dragLin = p.dragLin;
    m->dragRot = p.dragRot;
    m->cgHeight = p.cgHeight;
    m->kvRpm = 22000.0f;
    m->vRefCell = p.vRefCell;
}

static void putF(uint8_t *b, float f)
{
    uint32_t v;
    memcpy(&v, &f, 4);
    b[0] = v & 0xff; b[1] = (v >> 8) & 0xff; b[2] = (v >> 16) & 0xff; b[3] = v >> 24;
}

static void putBits(uint8_t *b, uint32_t v)
{
    b[0] = v & 0xff; b[1] = (v >> 8) & 0xff; b[2] = (v >> 16) & 0xff; b[3] = v >> 24;
}

static float fromBits(uint32_t v)
{
    float f;
    memcpy(&f, &v, sizeof(f));
    return f;
}

#define BITS_NAN    0x7fc00000u
#define BITS_INF    0x7f800000u

static int resetCmd(uint8_t *b, float x, float y, float z, float roll, float pitch, float yaw, uint8_t flags)
{
    b[0] = HIL_CMD_RESET;
    putF(b + 1, x); putF(b + 5, y); putF(b + 9, z);
    putF(b + 13, roll); putF(b + 17, pitch); putF(b + 21, yaw);
    b[25] = flags;
    return 26;
}

static uint8_t crc8DvbS2(uint8_t crc, const uint8_t *b, int n)
{
    for (int i = 0; i < n; i++) {
        crc ^= b[i];
        for (int k = 0; k < 8; k++) {
            crc = (crc & 0x80) ? (uint8_t)((crc << 1) ^ 0xD5) : (uint8_t)(crc << 1);
        }
    }
    return crc;
}

static int mspV2Frame(uint8_t *out, char dir, uint16_t cmd, const uint8_t *payload, int len)
{
    out[0] = '$'; out[1] = 'X'; out[2] = (uint8_t)dir;
    out[3] = 0;
    out[4] = cmd & 0xff; out[5] = cmd >> 8;
    out[6] = len & 0xff; out[7] = len >> 8;
    memcpy(out + 8, payload, len);
    out[8 + len] = crc8DvbS2(0, out + 3, 5 + len);
    return 9 + len;
}

static void testProtocol(bool print)
{
    uint8_t buf[256];
    uint8_t frame[300];
    hilSihStateMsg_t m;

    stateVector1(&m);
    int n = hilSihProtoWriteState(buf, sizeof(buf), &m);
    CHECK(n == HIL_STATE_PAYLOAD_SIZE, "state payload size %d", n);
    static const uint8_t v1[HIL_STATE_PAYLOAD_SIZE] = {
        0x01, 0x06, 0x34, 0x12, 0x15, 0xcd, 0x5b, 0x07, 0x40, 0x4b, 0x4c, 0x00, 0x00, 0x00, 0x00, 0x3f,
        0x00, 0x00, 0x80, 0xbe, 0xa6, 0x9b, 0x44, 0x3c, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x80, 0x3f, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x0a, 0xe8, 0x1c, 0x41, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xfe, 0x10, 0x23, 0x00,
        0x78, 0x00, 0x10, 0x27, 0x00, 0x29, 0x00, 0x02, 0x00, 0x00, 0x00, 0x00,
    };
    CHECK(n == HIL_STATE_PAYLOAD_SIZE && memcmp(buf, v1, sizeof(v1)) == 0, "state vector 1 bytes");
    if (print) {
        hex("S1 MSP2_HIL_STATE payload", buf, n);
        hex("S1 frame", frame, mspV2Frame(frame, '>', MSP2_HIL_STATE, buf, n));
    }

    stateVector2(&m);
    n = hilSihProtoWriteState(buf, sizeof(buf), &m);
    static const uint8_t v2[HIL_STATE_PAYLOAD_SIZE] = {
        0x01, 0x21, 0xff, 0xff, 0x00, 0xff, 0xff, 0xff, 0x4e, 0x61, 0xbc, 0x00, 0x00, 0x00, 0xa0, 0x3f,
        0x00, 0x00, 0x20, 0x40, 0x00, 0x00, 0x80, 0x3f, 0x00, 0x00, 0x00, 0x3e, 0x00, 0x00, 0x00, 0xbf,
        0x00, 0x00, 0x80, 0x3d, 0x00, 0x00, 0x00, 0x3f, 0x00, 0x00, 0x00, 0x3f, 0x00, 0x00, 0x00, 0xbf,
        0x00, 0x00, 0x00, 0x3f, 0x00, 0x00, 0x80, 0x3e, 0x00, 0x00, 0xc0, 0xbf, 0x00, 0x00, 0x40, 0x40,
        0x00, 0x00, 0x40, 0x3f, 0x00, 0x00, 0xc0, 0xbe, 0x00, 0x00, 0x1c, 0x41, 0x6e, 0x0f, 0xaa, 0x0f,
        0x96, 0x0f, 0x10, 0x27, 0x3c, 0x0f, 0x6e, 0x0f, 0x78, 0x0f, 0xa0, 0x0f, 0x48, 0x0f, 0x9c, 0x01,
        0x00, 0x00, 0x3d, 0x22, 0x02, 0xfb, 0x00, 0x00, 0x00, 0x00, 0x07, 0x00,
    };
    CHECK(n == HIL_STATE_PAYLOAD_SIZE && memcmp(buf, v2, sizeof(v2)) == 0, "state vector 2 bytes");
    if (print) {
        hex("S2 MSP2_HIL_STATE payload", buf, n);
    }
    CHECK(hilSihProtoWriteState(buf, HIL_STATE_PAYLOAD_SIZE - 1, &m) < 0, "short buffer is refused");

    hilSihInfoMsg_t info;
    infoVector(&info);
    n = hilSihProtoWriteInfo(buf, sizeof(buf), &info);
    CHECK(n == HIL_INFO_PAYLOAD_SIZE, "info payload size %d", n);
    static const uint8_t vi[HIL_INFO_PAYLOAD_SIZE] = {
        0x01, 0x01, 0xe8, 0x03, 0x40, 0x1f, 0xc8, 0x00, 0x04, 0x03, 0x68, 0x91, 0xed, 0x3c, 0x9a, 0x99,
        0x19, 0x3d, 0x9c, 0x53, 0x49, 0x37, 0x9c, 0x53, 0x49, 0x37, 0xac, 0xc5, 0xa7, 0x37, 0xc3, 0xf5,
        0xe8, 0x3e, 0xa6, 0x9b, 0xc4, 0x3b, 0x0a, 0xd7, 0xa3, 0x3c, 0x00, 0x00, 0x00, 0x3f, 0xbd, 0x37,
        0x06, 0x36, 0xa6, 0x9b, 0x44, 0x3c, 0x00, 0xe0, 0xab, 0x46, 0xcd, 0xcc, 0x5c, 0x40,
    };
    CHECK(n == HIL_INFO_PAYLOAD_SIZE && memcmp(buf, vi, sizeof(vi)) == 0, "info vector bytes");
    if (print) {
        hex("I1 MSP2_HIL_INFO payload", buf, n);
    }

    // commands
    hilSihCmd_t cmd;
    n = resetCmd(buf, 0.5f, -0.25f, 0.0f, 0.0f, 0.0f, 1.5707964f, 0);
    CHECK(hilSihProtoParseCmd(buf, n, &cmd) == HIL_CMD_OK && cmd.op == HIL_CMD_RESET, "reset parses");
    CHECK(cmd.u.reset.pos[0] == 0.5f && cmd.u.reset.pos[1] == -0.25f && cmd.u.reset.yaw == 1.5707964f && cmd.u.reset.flags == 0, "reset fields");
    if (print) {
        hex("C1 RESET payload", buf, n);
        hex("C1 RESET request frame", frame, mspV2Frame(frame, '<', MSP2_HIL_CMD, buf, n));
    }
    CHECK(hilSihProtoParseCmd(buf, n - 1, &cmd) == HIL_CMD_ERR_LENGTH, "short reset");
    // NaN and infinity as raw bits: -ffast-math may fold the NAN and INFINITY macros
    n = resetCmd(buf, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0);
    putBits(buf + 1, BITS_NAN);
    CHECK(hilSihProtoParseCmd(buf, n, &cmd) == HIL_CMD_ERR_ARG, "NaN position refused");
    n = resetCmd(buf, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0);
    putBits(buf + 13, BITS_INF);
    CHECK(hilSihProtoParseCmd(buf, n, &cmd) == HIL_CMD_ERR_ARG, "infinite angle refused");
    putBits(buf + 13, BITS_INF | 0x80000000u);
    CHECK(hilSihProtoParseCmd(buf, n, &cmd) == HIL_CMD_ERR_ARG, "minus infinity refused");
    n = resetCmd(buf, 2000.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0);
    CHECK(hilSihProtoParseCmd(buf, n, &cmd) == HIL_CMD_ERR_ARG, "far position refused");

    const uint8_t ping[1] = { HIL_CMD_PING };
    CHECK(hilSihProtoParseCmd(ping, 1, &cmd) == HIL_CMD_OK, "ping");
    CHECK(hilSihProtoParseCmd(ping, 0, &cmd) == HIL_CMD_ERR_LENGTH, "empty");
    if (print) {
        hex("C0 PING request frame", frame, mspV2Frame(frame, '<', MSP2_HIL_CMD, ping, 1));
        const uint8_t reply[4] = { HIL_CMD_PING, HIL_CMD_OK, 0x34, 0x12 };
        hex("C0 PING reply frame (seq 0x1234)", frame, mspV2Frame(frame, '>', MSP2_HIL_CMD, reply, 4));
        hex("STATE request frame", frame, mspV2Frame(frame, '<', MSP2_HIL_STATE, NULL, 0));
        hex("INFO request frame", frame, mspV2Frame(frame, '<', MSP2_HIL_INFO, NULL, 0));
    }

    const uint8_t freezeOn[2] = { HIL_CMD_FREEZE, 1 }, freezeBad[2] = { HIL_CMD_FREEZE, 2 };
    CHECK(hilSihProtoParseCmd(freezeOn, 2, &cmd) == HIL_CMD_OK && cmd.u.freeze.on, "freeze");
    CHECK(hilSihProtoParseCmd(freezeBad, 2, &cmd) == HIL_CMD_ERR_ARG, "freeze 2");

    uint8_t gust[27] = { HIL_CMD_GUST };
    putF(gust + 1, 0.1f); putF(gust + 5, 0.0f); putF(gust + 9, 0.0f);
    putF(gust + 13, 0.0f); putF(gust + 17, 0.0f); putF(gust + 21, 0.001f);
    gust[25] = 0xf4; gust[26] = 0x01;   // 500 ms
    CHECK(hilSihProtoParseCmd(gust, 27, &cmd) == HIL_CMD_OK && cmd.u.gust.durationMs == 500 && cmd.u.gust.force[0] == 0.1f
        && cmd.u.gust.torque[2] == 0.001f, "gust");
    if (print) {
        hex("C3 GUST payload", gust, 27);
    }
    putF(gust + 1, 1.5f);
    CHECK(hilSihProtoParseCmd(gust, 27, &cmd) == HIL_CMD_ERR_ARG, "gust over 1 N refused");

    uint8_t wind[13] = { HIL_CMD_WIND };
    putF(wind + 1, 1.0f); putF(wind + 5, -0.5f); putF(wind + 9, 0.0f);
    CHECK(hilSihProtoParseCmd(wind, 13, &cmd) == HIL_CMD_OK && cmd.u.wind.wind[1] == -0.5f, "wind");
    putF(wind + 9, 25.0f);
    CHECK(hilSihProtoParseCmd(wind, 13, &cmd) == HIL_CMD_ERR_ARG, "wind over 20 m/s refused");

    const uint8_t motor[3] = { HIL_CMD_MOTOR, 0x04, 50 }, motorBad[3] = { HIL_CMD_MOTOR, 0x10, 50 },
        motorBad2[3] = { HIL_CMD_MOTOR, 0x01, 101 };
    CHECK(hilSihProtoParseCmd(motor, 3, &cmd) == HIL_CMD_OK && cmd.u.motor.mask == 4 && cmd.u.motor.thrustPercent == 50, "motor");
    CHECK(hilSihProtoParseCmd(motorBad, 3, &cmd) == HIL_CMD_ERR_ARG, "motor mask beyond 4 motors");
    CHECK(hilSihProtoParseCmd(motorBad2, 3, &cmd) == HIL_CMD_ERR_ARG, "motor over 100 %%");

    const uint8_t stream[5] = { HIL_CMD_STREAM, 0xc8, 0x00, 0xe8, 0x03 }, streamBad[5] = { HIL_CMD_STREAM, 0xe9, 0x03, 0, 0 };
    CHECK(hilSihProtoParseCmd(stream, 5, &cmd) == HIL_CMD_OK && cmd.u.stream.rateHz == 200 && cmd.u.stream.leaseMs == 1000, "stream");
    CHECK(hilSihProtoParseCmd(streamBad, 5, &cmd) == HIL_CMD_ERR_ARG, "stream over 1000 Hz");
    if (print) {
        hex("C6 STREAM 200 Hz, lease 1000 ms, request frame", frame, mspV2Frame(frame, '<', MSP2_HIL_CMD, stream, 5));
    }

    const uint8_t bat[3] = { HIL_CMD_BATTERY, 0x88, 0x13 }, batBad[3] = { HIL_CMD_BATTERY, 0x11, 0x27 };
    CHECK(hilSihProtoParseCmd(bat, 3, &cmd) == HIL_CMD_OK && cmd.u.battery.soc == 5000, "battery");
    CHECK(hilSihProtoParseCmd(batBad, 3, &cmd) == HIL_CMD_ERR_ARG, "battery over 100 %%");

    const uint8_t unknown[1] = { 0x42 };
    CHECK(hilSihProtoParseCmd(unknown, 1, &cmd) == HIL_CMD_ERR_OP, "unknown op");

    CHECK(hilSihProtoScale1e4(0.39451f) == 3945, "scale 1e-4");
    CHECK(hilSihProtoScale1e4(-1.0f) == 0 && hilSihProtoScale1e4(fromBits(BITS_NAN)) == 0 && hilSihProtoScale1e4(100.0f) == 65535
        && hilSihProtoScale1e4(fromBits(BITS_INF)) == 0, "scale clamps");
    CHECK(!hilSihIsFinite(fromBits(BITS_NAN)) && !hilSihIsFinite(fromBits(BITS_INF)) && hilSihIsFinite(1e30f), "finite bit test");
}

int main(int argc, char **argv)
{
    const bool vectors = argc > 1 && strcmp(argv[1], "--vectors") == 0;
    testQuaternion();
    testRestOnFloor();
    testDropAndSettle();
    testHover();
    testSigns();
    testMotorLagAndReverse();
    testFloorTakeoffAndLanding();
    testBattery();
    if (!vectors) {
        testStability();
    }
    testProtocol(vectors);
    printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
