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
 * HIL-SIH ("simulation in hardware", build option USE_HIL_SIH): the quad's physics runs on the flight controller,
 * its simulated gyro, accelerometer, battery and ESC telemetry replace the real ones, and no motor output is ever
 * initialised. Everything else (RX, modes, PID, mixer, filters, attitude estimation, telemetry) runs as in flight.
 * Not for flight: the HIL build refuses to arm while a real battery is connected.
 */

#pragma once

#include <stdbool.h>
#include <stdint.h>

#include "common/time.h"

#include "pg/pg.h"

#ifdef USE_HIL_SIH

#define HIL_REAL_VBAT_LOCKOUT_CV    250     // a real VBAT above 2.50 V latches the lockout until reboot

typedef struct hilSihConfig_s {
    uint16_t massMg;                // hil_mass_mg
    uint16_t armUm;                 // hil_arm_um: centre to motor
    uint16_t inertia[3];            // hil_inertia_x/y/z: g mm^2 (1e-9 kg m^2)
    uint16_t thrustMaxMn;           // hil_thrust_max_mn: one rotor at full output, cell at hil_motor_vref
    uint16_t torqueRatioUm;         // hil_torque_ratio_um: rotor drag torque per thrust
    uint16_t motorTauUs;            // hil_motor_tau_us
    uint16_t motorTauDownUs;        // hil_motor_tau_dn_us: 0 = hil_motor_tau_us
    uint16_t dragLin;               // hil_drag_lin: 0.001 1/s
    uint16_t dragRot;               // hil_drag_rot: 1e-7 N m s/rad
    uint16_t rotorInertia;          // hil_rotor_inertia: g mm^2
    uint8_t groundEffect;           // hil_ground_effect: %
    uint8_t propDiameterMm;         // hil_prop_mm
    uint8_t cgHeightMm;             // hil_cg_height_mm
    uint8_t friction;               // hil_friction: 0.01
    uint16_t kvRpm;                 // hil_kv: rpm/V
    uint16_t vRefCv;                // hil_motor_vref: 0.01 V per cell
    uint16_t batCapacityMah;        // hil_bat_mah
    uint16_t batResistanceMohm;     // hil_bat_mohm
    uint16_t avionicsMa;            // hil_avionics_ma
    uint8_t batCells;               // hil_bat_cells
    uint8_t batSoc;                 // hil_bat_soc: % after boot and reset
    uint8_t motorEfficiency;        // hil_motor_eff: %
    uint8_t propsOut;               // hil_props_out
    uint16_t gyroNoiseMdps;         // hil_gyro_noise: white noise sigma per sample, mdeg/s
    uint16_t accNoiseUg;            // hil_acc_noise: ... micro-g
    uint16_t vibGyro;               // hil_vib_gyro: 0.1 deg/s per rotor at 30000 rpm (grows with rpm^2)
    uint16_t vibAcc;                // hil_vib_acc: mg per rotor at 30000 rpm
    uint16_t seed;                  // hil_seed: noise generator; 0 = different every boot
    uint16_t rateHz;                // hil_rate_hz: model steps per second
    int16_t startXCm;               // hil_start_x_cm: pose after boot (on the floor)
    int16_t startYCm;               // hil_start_y_cm
    int16_t startYawDeg;            // hil_start_yaw_deg
    uint8_t vtxPit;                 // hil_vtx_pit: also ask the VTX for pit mode (lowest power is always forced)
    uint16_t accThrK;               // hil_acc_thr_k: 0.01 m/s^2 the accelerometer reads low along body z per unit of
                                    // mean motor command above hil_acc_thr_knee (the real Meteor75: about 720)
    uint16_t accThrKnee;            // hil_acc_thr_knee: 0.001 motor command
    uint8_t thrustExpo;             // hil_thrust_expo: 0.1, a rotor's thrust ~ n^expo (20: the ideal prop, n^2)
} hilSihConfig_t;

PG_DECLARE(hilSihConfig_t, hilSihConfig);

typedef struct hilSihStatus_s {
    bool lockout;
    bool frozen;
    bool resting;
    uint16_t realVbatCv;
    uint16_t simVbatCv;
    uint16_t simIbatCa;
    uint8_t socPercent;
    uint32_t simTimeMs;
    int32_t posMm[3];
    uint32_t faults;
    uint32_t overruns;
    uint16_t modelRateHz;
    uint16_t streamRateHz;
    uint32_t streamSent;
    uint32_t streamDropped;
    bool vtxPitRequested;
} hilSihStatus_t;

struct gyroDev_s;
struct accDev_s;
struct motorDevice_s;
struct motorDevConfig_s;
struct sbuf_s;
struct displayPort_s;

void hilSihInit(void);
void hilSihGyroTick(void);
void hilSihOverrideGyro(struct gyroDev_s *dev);
void hilSihOverrideAcc(struct accDev_s *dev);
void hilSihVirtualAccReady(void);
struct motorDevice_s *hilSihMotorDevInit(const struct motorDevConfig_s *motorDevConfig, uint8_t motorCount);
uint16_t hilSihBatteryVoltageCv(void);
int32_t hilSihBatteryCurrentCa(void);
bool hilSihArmingBlocked(void);
void hilSihTask(timeUs_t currentTimeUs);
int hilSihMspCommand(int mspDescriptor, int16_t cmdMSP, struct sbuf_s *src, struct sbuf_s *dst);
uint8_t hilSihVtxPowerIndex(void);
void hilSihOsdDraw(struct displayPort_s *displayPort);
void hilSihGetStatus(hilSihStatus_t *status);

#endif // USE_HIL_SIH
