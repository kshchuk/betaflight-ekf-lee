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
 * HIL-SIH: rigid-body model of a quad X whoop (Meteor75 Pro class), stepped on the flight controller itself.
 *
 * Plain C with float32 only and no Betaflight dependencies, so the same file builds into the firmware, the SITL
 * target and host tests. Units are SI.
 *
 * Frames:
 * - world: right-handed, z up (ENU convention), the floor is the plane z = 0;
 * - body: FLU (x forward, y left, z up), the Betaflight body frame after sensor and board alignment.
 *   Positive rates: x = roll right, y = nose down, z = yaw left (counter-clockwise seen from above).
 * - q rotates body vectors into the world: v_world = q * v_body * conj(q), stored w, x, y, z.
 *
 * Motors in Betaflight's quad X order: 1 rear right, 2 front right, 3 rear left, 4 front left (index 0..3).
 * Equations (documented with the CLI settings in hil_sih.c and HIL_STATE_SPEC.md):
 *   n_cmd = u * vcell / vRefCell        u: ESC throttle 0..1, vcell: battery terminal voltage per cell
 *   n    += (n_cmd - n) * min(dt / tau, 1)               (tau = motorTauUp or motorTauDown)
 *   T     = thrustMax * n^thrustExpo                      (thrust along +z body; reversed rotors push less, along -z)
 *   Q     = torqueRatio * |T|, yaw reaction -spin * Q     (+ rotor inertia reaction, optional)
 *   F     = R (0, 0, sum T) - m dragLin (v - wind) + contacts + external
 *   tau   = (sum y T, -sum x T, yaw) - dragRot w + contacts + external
 */

#pragma once

#include <stdbool.h>
#include <stdint.h>

#define HIL_SIH_MOTOR_COUNT     4
#define HIL_SIH_CONTACT_COUNT   9
#define HIL_SIH_GRAVITY         9.80665f

typedef struct hilSihModelParams_s {
    float mass;                 // kg
    float inertia[3];           // kg m^2, principal axes of the FLU body
    float arm;                  // m, centre to motor; motors at (+-arm/sqrt2, +-arm/sqrt2)
    float thrustMax;            // N, one rotor at full output with the cell at vRefCell: T = thrustMax * n^thrustExpo
    float thrustExpo;           // 2 for an ideal prop at a speed proportional to the command
    float torqueRatio;          // m, rotor drag torque per newton of thrust
    float motorTauUp;           // s, first-order rotor response when speeding up
    float motorTauDown;         // s, ... when slowing down
    float dragLin;              // 1/s, linear drag acceleration per m/s of air-relative velocity (world frame)
    float dragRot;              // N m s/rad, rotational drag
    float rotorInertia;         // kg m^2, one rotor (bell + prop); 0 = no reaction or gyroscopic torque
    float groundEffect;         // scale of the Cheeseman-Bennett ground effect term; 0 = off
    float propRadius;           // m
    float cgHeight;             // m, CG above the floor when resting level (bottom contact points)
    float topHeight;            // m, duct tops above the CG
    float canopyHeight;         // m, canopy top above the CG
    float contactRadius;        // m, contact points from the CG along the motor diagonals
    float friction;             // floor Coulomb coefficient
    float kv;                   // rad/s per V: rotor speed = n * kv * vRefCell
    float vRefCell;             // V
    uint8_t cells;
    float capacity;             // A s
    float rInternal;            // ohm, whole pack
    float avionicsCurrent;      // A, everything but the motors
    float motorEfficiency;      // shaft power / electrical power
    float socInit;              // 0..1, state of charge after a reset
    bool propsOut;              // spin directions (Betaflight yaw_motors_reversed = ON)
} hilSihModelParams_t;

typedef struct hilSihModelInput_s {
    float cmd[HIL_SIH_MOTOR_COUNT];         // ESC throttle 0..1
    bool reversed[HIL_SIH_MOTOR_COUNT];     // rotor spins backwards (DShot spin direction reversed: crash flip)
    float thrustScale[HIL_SIH_MOTOR_COUNT]; // 1 = healthy, 0 = dead (failure injection)
    float extForce[3];                      // N, world (gusts, pushes)
    float extTorque[3];                     // N m, body
    float wind[3];                          // m/s, world
} hilSihModelInput_t;

typedef struct hilSihModelState_s {
    float pos[3];               // m, world: the CG
    float vel[3];               // m/s, world
    float q[4];                 // body -> world, w x y z
    float rate[3];              // rad/s, body FLU
    float rateDot[3];           // rad/s^2, body, of the last step (sensor extrapolation)
    float specificForce[3];     // m/s^2, body: non-gravitational force / mass, what an accelerometer measures
    float out[HIL_SIH_MOTOR_COUNT];         // rotor output n: speed / (kv * vRefCell), 0 = stopped
    float thrust[HIL_SIH_MOTOR_COUNT];      // N, along +z body (negative when reversed)
    bool reversed[HIL_SIH_MOTOR_COUNT];
    float soc;                  // 0..1
    float vbat;                 // V at the pack terminals (under load)
    float ibat;                 // A
    float drawnAs;              // A s drawn since the reset
    uint8_t contacts;           // contact points touching the floor in the last step
    bool resting;               // asleep on the floor: no integration until a force would move it
    uint32_t faults;            // non-finite states caught (the model resets itself)
} hilSihModelState_t;

void hilSihModelDefaults(hilSihModelParams_t *p);
void hilSihModelReset(hilSihModelState_t *s, const hilSihModelParams_t *p, const float pos[3], float roll, float pitch, float yaw);
void hilSihModelStep(hilSihModelState_t *s, const hilSihModelParams_t *p, const hilSihModelInput_t *in, float dt);
void hilSihModelInputInit(hilSihModelInput_t *in);
float hilSihModelRotorRpm(const hilSihModelState_t *s, const hilSihModelParams_t *p, int motor);
float hilSihModelCellOcv(float soc);
void hilSihQuatFromEuler(float q[4], float roll, float pitch, float yaw);
void hilSihQuatToMatrix(const float q[4], float R[3][3]);
bool hilSihIsFinite(float x);
