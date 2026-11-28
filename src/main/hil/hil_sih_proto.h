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
 * HIL-SIH MSP v2 messages (payload layouts; MSP framing is Betaflight's own). Little-endian, floats IEEE-754
 * binary32. Specification with test vectors: HIL_STATE_SPEC.md in the whoop repository.
 *
 * IDs: Betaflight 4.5 uses 0x1009-0x100A, 0x1F03 and 0x3000-0x300A (msp_protocol_v2_*.h), INAV 0x1F01-0x1F06 and
 * 0x2000-0x2FFF. This fork takes 0x4801-0x4803; mspPacket_t.cmd is int16_t, so IDs stay below 0x8000.
 */

#pragma once

#include <stdbool.h>
#include <stdint.h>

#define MSP2_HIL_STATE                  0x4801  // FC -> host: true simulated state (reply, or pushed)
#define MSP2_HIL_CMD                    0x4802  // host -> FC: reset, freeze, disturbances, stream control
#define MSP2_HIL_INFO                   0x4803  // FC -> host: build and model description

#define HIL_STATE_VERSION               1
#define HIL_STATE_PAYLOAD_SIZE          108
#define HIL_INFO_VERSION                1
#define HIL_INFO_PAYLOAD_SIZE           62
#define HIL_CMD_REPLY_SIZE              4

// state flags
#define HIL_FLAG_ARMED                  (1 << 0)
#define HIL_FLAG_RESTING                (1 << 1)    // asleep on the floor
#define HIL_FLAG_CONTACT                (1 << 2)    // at least one contact point on the floor
#define HIL_FLAG_FROZEN                 (1 << 3)
#define HIL_FLAG_LOCKOUT                (1 << 4)    // a real battery was seen: disarmed until reboot
#define HIL_FLAG_ANGLE                  (1 << 5)    // Betaflight ANGLE mode active
#define HIL_FLAG_FAILSAFE               (1 << 6)    // Betaflight failsafe active
#define HIL_FLAG_GYRO_CAL               (1 << 7)    // Betaflight gyro calibration running

// command opcodes (first payload byte of MSP2_HIL_CMD)
typedef enum {
    HIL_CMD_PING = 0x00,
    HIL_CMD_RESET = 0x01,
    HIL_CMD_FREEZE = 0x02,
    HIL_CMD_GUST = 0x03,
    HIL_CMD_WIND = 0x04,
    HIL_CMD_MOTOR = 0x05,
    HIL_CMD_STREAM = 0x06,
    HIL_CMD_BATTERY = 0x07,
} hilSihCmdOp_e;

// command reply status
typedef enum {
    HIL_CMD_OK = 0,
    HIL_CMD_ERR_LENGTH = 1,
    HIL_CMD_ERR_ARG = 2,
    HIL_CMD_ERR_ARMED = 3,
    HIL_CMD_ERR_LOCKOUT = 4,
    HIL_CMD_ERR_OP = 5,
} hilSihCmdStatus_e;

#define HIL_RESET_ALLOW_ARMED           (1 << 0)
#define HIL_RESET_KEEP_BATTERY          (1 << 1)

typedef struct hilSihStateMsg_s {
    uint8_t flags;
    uint16_t seq;
    uint32_t tFcUs;             // FC micros() of the model step (same clock as the CRSF IMU frames' t_end_us)
    uint32_t tSimUs;            // simulated time since the last reset
    float pos[3];               // m, world ENU (z up), CG
    float vel[3];               // m/s, world
    float q[4];                 // body FLU -> world, w x y z
    float rate[3];              // rad/s, body FLU
    float specificForce[3];     // m/s^2, body FLU, what an ideal accelerometer measures
    uint16_t motorCmd[4];       // ESC throttle, 1e-4 (0..10000), Betaflight motor order
    uint16_t motorOut[4];       // rotor output reached, 1e-4 of full output at hil_motor_vref
    uint16_t vbatMv;            // simulated pack voltage at the terminals
    uint16_t ibatCa;            // simulated pack current, 10 mA
    uint16_t vbatRealMv;        // real VBAT ADC reading (the battery lockout input)
    uint16_t soc;               // simulated state of charge, 1e-4
    uint8_t faults;             // model blow-ups caught since boot (saturating)
    int8_t coreTempC;           // MCU core temperature, INT8_MIN when unknown
    uint32_t armingDisableFlags;
    uint16_t overruns;          // FC stalls over 50 ms that the physics skipped instead of replaying (saturating)
} hilSihStateMsg_t;

typedef struct hilSihInfoMsg_s {
    uint16_t modelRateHz;
    uint16_t gyroRateHz;
    uint16_t streamRateHz;
    uint8_t motorCount;
    uint8_t flags;              // b0 props out, b1 DShot telemetry emulated, b2 SITL build
    float mass, arm, inertia[3], thrustMax, torqueRatio, motorTau, dragLin, dragRot, cgHeight, kvRpm, vRefCell;
} hilSihInfoMsg_t;

typedef struct hilSihCmd_s {
    uint8_t op;
    union {
        struct { float pos[3]; float roll, pitch, yaw; uint8_t flags; } reset;
        struct { bool on; } freeze;
        struct { float force[3]; float torque[3]; uint16_t durationMs; } gust;
        struct { float wind[3]; } wind;
        struct { uint8_t mask; uint8_t thrustPercent; } motor;
        struct { uint16_t rateHz; uint16_t leaseMs; } stream;
        struct { uint16_t soc; } battery;
    } u;
} hilSihCmd_t;

int hilSihProtoWriteState(uint8_t *buf, int size, const hilSihStateMsg_t *m);
int hilSihProtoWriteInfo(uint8_t *buf, int size, const hilSihInfoMsg_t *m);
hilSihCmdStatus_e hilSihProtoParseCmd(const uint8_t *buf, int len, hilSihCmd_t *cmd);
uint16_t hilSihProtoScale1e4(float x);
