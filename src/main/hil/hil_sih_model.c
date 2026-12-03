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

// HIL-SIH rigid-body model: see hil_sih_model.h for frames and equations.

#include <math.h>
#include <string.h>

#include "hil/hil_sih_model.h"

#define SQRT1_2                 0.70710678f
#define TWO_PI                  6.28318531f

// Floor contact: penalty springs at the duct rims and the canopy, sub-stepped near the floor so the stiff
// contacts stay stable at a 1 kHz model rate; a vehicle that comes to rest is put to sleep (exactly still).
#define CONTACT_STIFFNESS       4000.0f     // N/m per point
#define CONTACT_DAMPING         3.0f        // N s/m per point
#define CONTACT_SLIP_SPEED      0.05f       // m/s: below it friction is viscous (regularised Coulomb)
#define CONTACT_SUBSTEPS        4
#define CONTACT_ZONE            0.10f       // m above the largest contact extent: sub-step below it
#define REST_SPEED              0.02f       // m/s
#define REST_RATE               0.10f       // rad/s
#define REST_LIFT               0.98f       // of the weight: less vertical thrust than this keeps it on the floor
#define REVERSED_THRUST         0.6f        // thrust of a prop spun backwards, per unit of forward thrust
#define REVERSE_SPEED           0.05f       // a rotor changes direction only below this output
#define FALL_LIMIT              -0.05f      // m: a CG this far below the floor is a fault

// Betaflight quad X: 1 rear right, 2 front right, 3 rear left, 4 front left
static const float motorX[HIL_SIH_MOTOR_COUNT] = { -1.0f, 1.0f, -1.0f, 1.0f };
static const float motorY[HIL_SIH_MOTOR_COUNT] = { -1.0f, -1.0f, 1.0f, 1.0f };
// +1 = counter-clockwise seen from above, props in (yaw_motors_reversed = OFF): 1 and 4 clockwise
static const float spinPropsIn[HIL_SIH_MOTOR_COUNT] = { -1.0f, 1.0f, 1.0f, -1.0f };

// LiHV open-circuit voltage per cell at state of charge 0.0, 0.1, ... 1.0
static const float ocvTable[11] = { 3.30f, 3.60f, 3.69f, 3.75f, 3.80f, 3.85f, 3.91f, 3.99f, 4.08f, 4.20f, 4.35f };

bool hilSihIsFinite(float x)
{
    // Bit test behind an optimisation barrier: with -ffast-math (the firmware's flags) the compiler may assume a
    // float is never NaN or infinite and fold isfinite(), or even this test, to true.
    uint32_t u;
    memcpy(&u, &x, sizeof(u));
    __asm__ volatile ("" : "+r" (u));
    return (u & 0x7f800000u) != 0x7f800000u;
}

static float clampf(float x, float lo, float hi)
{
    return x < lo ? lo : (x > hi ? hi : x);
}

float hilSihModelCellOcv(float soc)
{
    const float x = clampf(soc, 0.0f, 1.0f) * 10.0f;
    int i = (int)x;
    if (i > 9) {
        i = 9;
    }
    const float f = x - (float)i;
    return ocvTable[i] + f * (ocvTable[i + 1] - ocvTable[i]);
}

void hilSihQuatFromEuler(float q[4], float roll, float pitch, float yaw)
{
    // R = Rz(yaw) Ry(pitch) Rx(roll), pitch > 0 nose down (FLU)
    const float cr = cosf(0.5f * roll), sr = sinf(0.5f * roll);
    const float cp = cosf(0.5f * pitch), sp = sinf(0.5f * pitch);
    const float cy = cosf(0.5f * yaw), sy = sinf(0.5f * yaw);
    q[0] = cy * cp * cr + sy * sp * sr;
    q[1] = cy * cp * sr - sy * sp * cr;
    q[2] = cy * sp * cr + sy * cp * sr;
    q[3] = sy * cp * cr - cy * sp * sr;
}

void hilSihQuatToMatrix(const float q[4], float R[3][3])
{
    const float w = q[0], x = q[1], y = q[2], z = q[3];
    R[0][0] = 1.0f - 2.0f * (y * y + z * z);
    R[0][1] = 2.0f * (x * y - w * z);
    R[0][2] = 2.0f * (x * z + w * y);
    R[1][0] = 2.0f * (x * y + w * z);
    R[1][1] = 1.0f - 2.0f * (x * x + z * z);
    R[1][2] = 2.0f * (y * z - w * x);
    R[2][0] = 2.0f * (x * z - w * y);
    R[2][1] = 2.0f * (y * z + w * x);
    R[2][2] = 1.0f - 2.0f * (x * x + y * y);
}

void hilSihModelDefaults(hilSihModelParams_t *p)
{
    // Meteor75 Pro with a 1S 300 mAh LiHV pack. Names follow whoop's bf_sitl.QuadModel where it has them.
    memset(p, 0, sizeof(*p));
    p->mass = 0.029f;
    p->inertia[0] = 1.2e-5f;
    p->inertia[1] = 1.2e-5f;
    p->inertia[2] = 2.0e-5f;
    p->arm = 0.0375f;
    p->thrustMax = 0.455f;
    p->thrustExpo = 2.0f;
    p->torqueRatio = 0.006f;
    p->motorTauUp = 0.020f;
    p->motorTauDown = 0.020f;
    p->dragLin = 0.5f;
    p->dragRot = 2.0e-6f;
    p->rotorInertia = 0.0f;
    p->groundEffect = 0.0f;
    p->propRadius = 0.020f;
    p->cgHeight = 0.012f;
    p->topHeight = 0.015f;
    p->canopyHeight = 0.022f;
    p->contactRadius = 0.0595f;
    p->friction = 0.6f;
    p->kv = 22000.0f * TWO_PI / 60.0f;
    p->vRefCell = 3.45f;
    p->cells = 1;
    p->capacity = 0.300f * 3600.0f;
    p->rInternal = 0.070f;
    p->avionicsCurrent = 0.35f;
    p->motorEfficiency = 0.5f;
    p->socInit = 1.0f;
    p->propsOut = true;
}

void hilSihModelInputInit(hilSihModelInput_t *in)
{
    memset(in, 0, sizeof(*in));
    for (int i = 0; i < HIL_SIH_MOTOR_COUNT; i++) {
        in->thrustScale[i] = 1.0f;
    }
}

static float restHeight(const hilSihModelParams_t *p)
{
    return p->cgHeight;
}

void hilSihModelReset(hilSihModelState_t *s, const hilSihModelParams_t *p, const float pos[3], float roll, float pitch, float yaw)
{
    const uint32_t faults = s->faults;
    memset(s, 0, sizeof(*s));
    s->faults = faults;
    s->pos[0] = pos[0];
    s->pos[1] = pos[1];
    s->pos[2] = pos[2];
    hilSihQuatFromEuler(s->q, roll, pitch, yaw);
    s->soc = clampf(p->socInit, 0.0f, 1.0f);
    s->vbat = (float)(p->cells ? p->cells : 1) * hilSihModelCellOcv(s->soc);
    float R[3][3];
    hilSihQuatToMatrix(s->q, R);
    // on (or below) the floor and upright: rest on the duct bottoms
    if (s->pos[2] <= restHeight(p) && R[2][2] > 0.9f) {
        s->pos[2] = restHeight(p);
        s->resting = true;
        s->contacts = 4;
    }
    s->specificForce[0] = R[2][0] * HIL_SIH_GRAVITY;
    s->specificForce[1] = R[2][1] * HIL_SIH_GRAVITY;
    s->specificForce[2] = R[2][2] * HIL_SIH_GRAVITY;
}

float hilSihModelRotorRpm(const hilSihModelState_t *s, const hilSihModelParams_t *p, int motor)
{
    return s->out[motor] * p->kv * p->vRefCell * (60.0f / TWO_PI);
}

static void contactPoint(const hilSihModelParams_t *p, int j, float c[3])
{
    // 0..3: duct bottoms, 4..7: duct tops (outer rims, on the motor diagonals), 8: canopy top
    if (j < 8) {
        const int i = j & 3;
        c[0] = motorX[i] * p->contactRadius * SQRT1_2;
        c[1] = motorY[i] * p->contactRadius * SQRT1_2;
        c[2] = j < 4 ? -p->cgHeight : p->topHeight;
    } else {
        c[0] = 0.0f;
        c[1] = 0.0f;
        c[2] = p->canopyHeight;
    }
}

static void modelSubStep(hilSihModelState_t *s, const hilSihModelParams_t *p, const hilSihModelInput_t *in, float h)
{
    float R[3][3];
    hilSihQuatToMatrix(s->q, R);

    const float cells = (float)(p->cells ? p->cells : 1);
    const float vcell = s->vbat / cells;
    const float invH = 1.0f / h;
    const float wMax = p->kv * p->vRefCell;           // rotor rad/s at n = 1
    const float a = p->arm * SQRT1_2;
    const float weight = p->mass * HIL_SIH_GRAVITY;

    // rotors
    float thrustSum = 0.0f, tx = 0.0f, ty = 0.0f, tz = 0.0f, shaftPower = 0.0f, rotorMomentum = 0.0f;
    for (int i = 0; i < HIL_SIH_MOTOR_COUNT; i++) {
        const float cmd = clampf(in->cmd[i], 0.0f, 1.0f);
        // a rotor changes direction only once it has (nearly) stopped
        if (in->reversed[i] != s->reversed[i] && s->out[i] < REVERSE_SPEED) {
            s->reversed[i] = in->reversed[i];
        }
        const float target = (in->reversed[i] == s->reversed[i]) ? cmd * vcell / p->vRefCell : 0.0f;
        const float tau = target > s->out[i] ? p->motorTauUp : p->motorTauDown;
        float k = tau > 0.0f ? h / tau : 1.0f;
        if (k > 1.0f) {
            k = 1.0f;
        }
        const float dn = (target - s->out[i]) * k;
        s->out[i] += dn;
        const float nDot = dn * invH;

        float ge = 1.0f;
        if (p->groundEffect > 0.0f && R[2][2] > 0.5f) {
            const float hub = s->pos[2] + R[2][0] * motorX[i] * a + R[2][1] * motorY[i] * a;
            if (hub > 1e-3f) {
                float g = p->propRadius / (4.0f * hub);
                g = g * g;
                if (g > 0.25f) {
                    g = 0.25f;
                }
                ge = 1.0f + p->groundEffect * (1.0f / (1.0f - g) - 1.0f);
            }
        }

        const float scale = clampf(in->thrustScale[i], 0.0f, 1.0f);
        const float n2 = p->thrustExpo == 2.0f ? s->out[i] * s->out[i] : powf(s->out[i], p->thrustExpo);
        float thrust = scale * p->thrustMax * n2 * ge;
        float spin = p->propsOut ? -spinPropsIn[i] : spinPropsIn[i];
        if (s->reversed[i]) {
            thrust = -REVERSED_THRUST * thrust;
            spin = -spin;
        }
        s->thrust[i] = thrust;
        thrustSum += thrust;
        tx += motorY[i] * a * thrust;           // r x F, F along +z: (y F, -x F, 0)
        ty -= motorX[i] * a * thrust;
        const float drag = p->torqueRatio * fabsf(thrust);
        tz -= spin * (drag + p->rotorInertia * wMax * nDot);     // reaction against the spin and its change
        rotorMomentum += spin * p->rotorInertia * wMax * s->out[i];
        shaftPower += drag * s->out[i] * wMax;
    }
    // gyroscopic torque of the rotors: -w x (0, 0, H)
    tx -= s->rate[1] * rotorMomentum;
    ty += s->rate[0] * rotorMomentum;

    // battery: the current of this step sets the terminal voltage the ESCs see in the next one
    const float ocv = cells * hilSihModelCellOcv(s->soc);
    const float eff = p->motorEfficiency > 0.05f ? p->motorEfficiency : 0.05f;
    const float vForCurrent = s->vbat > 0.5f ? s->vbat : 0.5f;
    s->ibat = p->avionicsCurrent + shaftPower / (eff * vForCurrent);
    s->vbat = ocv - s->ibat * p->rInternal;
    if (s->vbat < 0.0f) {
        s->vbat = 0.0f;
    }
    if (p->capacity > 0.0f) {
        s->soc -= s->ibat * h / p->capacity;
        if (s->soc < 0.0f) {
            s->soc = 0.0f;
        }
    }
    s->drawnAs += s->ibat * h;

    const bool external = in->extForce[0] != 0.0f || in->extForce[1] != 0.0f || in->extForce[2] != 0.0f
        || in->extTorque[0] != 0.0f || in->extTorque[1] != 0.0f || in->extTorque[2] != 0.0f;
    const float lift = R[2][2] * thrustSum + in->extForce[2];

    if (s->resting) {
        // asleep on the floor until thrust, a push, or a motor torque able to tip or turn it would move it
        const float tipLimit = 0.5f * weight * p->contactRadius * SQRT1_2;
        const float turnLimit = 0.5f * p->friction * weight * p->contactRadius;
        const bool wake = lift > REST_LIFT * weight || external || fabsf(tx) > tipLimit || fabsf(ty) > tipLimit
            || fabsf(tz) > turnLimit;
        if (!wake) {
            for (int k = 0; k < 3; k++) {
                s->vel[k] = 0.0f;
                s->rate[k] = 0.0f;
                s->rateDot[k] = 0.0f;
                s->specificForce[k] = R[2][k] * HIL_SIH_GRAVITY;    // the floor carries the weight: R^T (0, 0, g)
            }
            return;
        }
        s->resting = false;
    }

    // forces in the world frame (thrust along body z), torques in the body frame
    float F[3];
    for (int k = 0; k < 3; k++) {
        F[k] = R[k][2] * thrustSum + in->extForce[k] - p->mass * p->dragLin * (s->vel[k] - in->wind[k]);
    }
    float tb[3] = {
        tx - p->dragRot * s->rate[0] + in->extTorque[0],
        ty - p->dragRot * s->rate[1] + in->extTorque[1],
        tz - p->dragRot * s->rate[2] + in->extTorque[2],
    };

    // floor contacts: none possible while the CG is higher than the farthest contact point reaches
    s->contacts = 0;
    float rateWorld[3] = { 0.0f, 0.0f, 0.0f };
    float tw[3] = { 0.0f, 0.0f, 0.0f };
    const bool nearFloor = s->pos[2] < p->contactRadius + p->canopyHeight + p->cgHeight + p->topHeight;
    if (nearFloor) {
        for (int k = 0; k < 3; k++) {
            rateWorld[k] = R[k][0] * s->rate[0] + R[k][1] * s->rate[1] + R[k][2] * s->rate[2];
        }
    }
    for (int j = 0; nearFloor && j < HIL_SIH_CONTACT_COUNT; j++) {
        float c[3];
        contactPoint(p, j, c);
        float rw[3];
        for (int k = 0; k < 3; k++) {
            rw[k] = R[k][0] * c[0] + R[k][1] * c[1] + R[k][2] * c[2];
        }
        const float z = s->pos[2] + rw[2];
        if (z >= 0.0f) {
            continue;
        }
        const float vp[3] = {
            s->vel[0] + rateWorld[1] * rw[2] - rateWorld[2] * rw[1],
            s->vel[1] + rateWorld[2] * rw[0] - rateWorld[0] * rw[2],
            s->vel[2] + rateWorld[0] * rw[1] - rateWorld[1] * rw[0],
        };
        const float fn = -CONTACT_STIFFNESS * z - CONTACT_DAMPING * vp[2];
        if (fn <= 0.0f) {
            continue;                           // the floor only pushes
        }
        s->contacts++;
        const float slip = sqrtf(vp[0] * vp[0] + vp[1] * vp[1]);
        const float ft = p->friction * fn / (slip > CONTACT_SLIP_SPEED ? slip : CONTACT_SLIP_SPEED);
        const float f[3] = { -ft * vp[0], -ft * vp[1], fn };
        for (int k = 0; k < 3; k++) {
            F[k] += f[k];
        }
        tw[0] += rw[1] * f[2] - rw[2] * f[1];
        tw[1] += rw[2] * f[0] - rw[0] * f[2];
        tw[2] += rw[0] * f[1] - rw[1] * f[0];
    }
    for (int k = 0; k < 3; k++) {
        tb[k] += R[0][k] * tw[0] + R[1][k] * tw[1] + R[2][k] * tw[2];     // R^T
    }

    // specific force (body) and accelerations
    const float invMass = 1.0f / p->mass;
    for (int k = 0; k < 3; k++) {
        s->specificForce[k] = (R[0][k] * F[0] + R[1][k] * F[1] + R[2][k] * F[2]) * invMass;
    }
    const float J[3] = { p->inertia[0], p->inertia[1], p->inertia[2] };
    const float invJ[3] = { 1.0f / J[0], 1.0f / J[1], 1.0f / J[2] };
    const float Jw[3] = { J[0] * s->rate[0], J[1] * s->rate[1], J[2] * s->rate[2] };
    const float gyro[3] = {
        s->rate[1] * Jw[2] - s->rate[2] * Jw[1],
        s->rate[2] * Jw[0] - s->rate[0] * Jw[2],
        s->rate[0] * Jw[1] - s->rate[1] * Jw[0],
    };

    // semi-implicit Euler: rates and velocities first, then attitude and position with the new ones
    for (int k = 0; k < 3; k++) {
        s->rateDot[k] = (tb[k] - gyro[k]) * invJ[k];
        s->rate[k] += s->rateDot[k] * h;
        s->vel[k] += (F[k] * invMass - (k == 2 ? HIL_SIH_GRAVITY : 0.0f)) * h;
        s->pos[k] += s->vel[k] * h;
    }

    // q <- q * exp(w h / 2), then renormalise
    const float wx = s->rate[0] * h, wy = s->rate[1] * h, wz = s->rate[2] * h;
    const float angle = sqrtf(wx * wx + wy * wy + wz * wz);
    float dq[4];
    if (angle < 0.2f) {
        // series of cos(a/2) and sin(a/2)/a: below 0.2 rad per step (200 rad/s at 1 kHz) the error is under 1e-8,
        // and it saves the FC a sinf() and a cosf() per step
        const float a2 = angle * angle;
        const float sh = 0.5f - a2 * (1.0f / 48.0f) + a2 * a2 * (1.0f / 3840.0f);
        dq[0] = 1.0f - a2 * 0.125f + a2 * a2 * (1.0f / 384.0f);
        dq[1] = wx * sh;
        dq[2] = wy * sh;
        dq[3] = wz * sh;
    } else {
        const float sh = sinf(0.5f * angle) / angle;
        dq[0] = cosf(0.5f * angle);
        dq[1] = wx * sh;
        dq[2] = wy * sh;
        dq[3] = wz * sh;
    }
    const float *q = s->q;
    float qn[4] = {
        q[0] * dq[0] - q[1] * dq[1] - q[2] * dq[2] - q[3] * dq[3],
        q[0] * dq[1] + q[1] * dq[0] + q[2] * dq[3] - q[3] * dq[2],
        q[0] * dq[2] - q[1] * dq[3] + q[2] * dq[0] + q[3] * dq[1],
        q[0] * dq[3] + q[1] * dq[2] - q[2] * dq[1] + q[3] * dq[0],
    };
    const float norm = sqrtf(qn[0] * qn[0] + qn[1] * qn[1] + qn[2] * qn[2] + qn[3] * qn[3]);
    const float invNorm = norm > 1e-6f ? 1.0f / norm : 1.0f;
    for (int k = 0; k < 4; k++) {
        s->q[k] = qn[k] * invNorm;
    }

    // come to rest: slow, on enough contact points and not lifting
    const float speed2 = s->vel[0] * s->vel[0] + s->vel[1] * s->vel[1] + s->vel[2] * s->vel[2];
    const float rate2 = s->rate[0] * s->rate[0] + s->rate[1] * s->rate[1] + s->rate[2] * s->rate[2];
    if (s->contacts >= 3 && speed2 < REST_SPEED * REST_SPEED && rate2 < REST_RATE * REST_RATE
        && lift < REST_LIFT * weight && !external) {
        s->resting = true;
        for (int k = 0; k < 3; k++) {
            s->vel[k] = 0.0f;
            s->rate[k] = 0.0f;
            s->rateDot[k] = 0.0f;
        }
    }
}

static bool stateIsFinite(const hilSihModelState_t *s)
{
    bool ok = hilSihIsFinite(s->vbat) && hilSihIsFinite(s->soc);
    for (int k = 0; k < 3; k++) {
        ok = ok && hilSihIsFinite(s->pos[k]) && hilSihIsFinite(s->vel[k]) && hilSihIsFinite(s->rate[k])
            && hilSihIsFinite(s->specificForce[k]);
    }
    for (int k = 0; k < 4; k++) {
        ok = ok && hilSihIsFinite(s->q[k]) && hilSihIsFinite(s->out[k]);
    }
    return ok;
}

void hilSihModelStep(hilSihModelState_t *s, const hilSihModelParams_t *p, const hilSihModelInput_t *in, float dt)
{
    if (!(dt > 0.0f) || !(p->mass > 0.0f) || !(p->inertia[0] > 0.0f) || !(p->inertia[1] > 0.0f) || !(p->inertia[2] > 0.0f)) {
        return;
    }
    const float extent = p->contactRadius + p->canopyHeight;
    const int substeps = (s->pos[2] < extent + CONTACT_ZONE) ? CONTACT_SUBSTEPS : 1;
    const float h = dt / (float)substeps;
    for (int k = 0; k < substeps; k++) {
        modelSubStep(s, p, in, h);
    }
    if (!stateIsFinite(s) || s->pos[2] < FALL_LIMIT) {
        // numerical blow-up or tunnelled through the floor: start again level on the floor below, with the
        // battery as it was
        const float pos[3] = {
            hilSihIsFinite(s->pos[0]) ? s->pos[0] : 0.0f,
            hilSihIsFinite(s->pos[1]) ? s->pos[1] : 0.0f,
            0.0f,
        };
        const float soc = s->soc;
        const float drawn = s->drawnAs;
        s->faults++;
        hilSihModelReset(s, p, pos, 0.0f, 0.0f, 0.0f);
        if (hilSihIsFinite(soc) && hilSihIsFinite(drawn)) {
            s->soc = clampf(soc, 0.0f, 1.0f);
            s->drawnAs = drawn;
            s->vbat = (float)(p->cells ? p->cells : 1) * hilSihModelCellOcv(s->soc);
        }
    }
}
