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
 * Error-state EKF as the estimator of the vertical channel and the position loop (USE_POS_LOOP), Betaflight side:
 * configuration (pos_loop_est = KF|EKF, default KF, and the pos_ekf_* tunables, a PG of its own so the loops' stored
 * settings survive), the gyro and accelerometer taps, the TASK_POS_EKF task and the telemetry (DEBUG_POS_EKF). The
 * algorithms are in pos_ekf_core.c, their link to the two loops in pos_ekf_link.c.
 *
 * With pos_loop_est = KF none of this runs: the taps return at once and the task stays disabled.
 *
 * DEBUG_POS_EKF: 0..2 the last fix's innovation x, y, z (mm), 3 xy NIS and 4 z NIS (x100), 5 and 6 the drag
 * pseudo-measurement's innovation x, y (cm/s^2), 7 the EKF's tilt against Betaflight's (0.1 deg).
 */

#pragma once

#include <stdbool.h>
#include <stdint.h>

#include "common/time.h"
#include "pg/pg.h"

#define POS_EKF_EST_KF      0
#define POS_EKF_EST_EKF     1

typedef struct posEkfConfig_s {
    uint8_t est;                // pos_loop_est: KF (the loops' own filters, default) or EKF
    uint16_t rateHz;            // pos_ekf_rate_hz
    uint16_t accNoise;          // pos_ekf_acc_noise: 0.01 m/s^2/sqrt(Hz)
    uint16_t gyroNoise;         // pos_ekf_gyro_noise: 1e-4 rad/s/sqrt(Hz)
    uint16_t accBiasNoise;      // pos_ekf_acc_bias_noise: 0.001 m/s^2/sqrt(s)
    uint16_t gyroBiasNoise;     // pos_ekf_gyro_bias_noise: 1e-6 rad/s/sqrt(s)
    uint16_t accBiasMax;        // pos_ekf_acc_bias_max: 0.01 m/s^2
    uint16_t gyroBiasMax;       // pos_ekf_gyro_bias_max: 0.001 rad/s
    uint16_t accThrK;           // pos_ekf_acc_thr_k: 0.01 m/s^2 the accelerometer reads low per unit throttle
    uint16_t accThrKnee;        // pos_ekf_acc_thr_knee: 0.001 throttle
    uint16_t accThrKSigma;      // pos_ekf_acc_thr_k_sigma: 0.01 m/s^2 per unit throttle
    uint16_t fixSigmaMm;        // pos_ekf_fix_sigma
    uint8_t fixGate;            // pos_ekf_fix_gate: sigmas
    uint16_t yawSigma;          // pos_ekf_yaw_sigma: 0.001 rad
    uint8_t yawGate;            // pos_ekf_yaw_gate: deg
    uint8_t gateVelXy;          // pos_ekf_gate_vel_xy: 0.01 m/s
    uint8_t gateVelZ;           // pos_ekf_gate_vel_z: 0.01 m/s
    uint8_t gateAcc;            // pos_ekf_gate_acc: 0.01 m/s^2
    uint8_t dvFixMax;           // pos_ekf_dv_fix_max: 0.01 m/s (0 = no clamp)
    uint8_t dbFixMax;           // pos_ekf_db_fix_max: 0.001 m/s^2 (0 = no clamp)
    uint16_t reanchorMaxMm;     // pos_ekf_reanchor_max
    uint16_t reanchorSpreadMm;  // pos_ekf_reanchor_spread
    uint16_t dragKx, dragKy;    // pos_ekf_drag_kx, _ky: 0.001 1/s
    int16_t dragOffX, dragOffY; // pos_ekf_drag_off_x, _y: 0.001 m/s^2
    uint8_t dragScale;          // pos_ekf_drag_scale: 0 none, 1 f_z / g, 2 rpm / pos_ekf_drag_rpm_ref
    uint16_t dragRpmRef;        // pos_ekf_drag_rpm_ref: 100 rpm (0 = the core's default)
    uint16_t dragSigma;         // pos_ekf_drag_sigma: 0.01 m/s^2
    uint8_t dragGate;           // pos_ekf_drag_gate: sigmas
    uint8_t dragDecim;          // pos_ekf_drag_decim: EKF steps per drag update
    uint16_t dragRateMax;       // pos_ekf_drag_rate_max: deg/s
    uint8_t dragOn;             // pos_ekf_drag_on
    uint16_t zuptSigma;         // pos_ekf_zupt_sigma: 0.001 m/s
    uint8_t zuptDecim;          // pos_ekf_zupt_decim
    uint16_t gyroZeroSigma;     // pos_ekf_gyro_zero_sigma: 1e-4 rad/s
    uint16_t levelSigma;        // pos_ekf_level_sigma: 0.001 rad
} posEkfConfig_t;

PG_DECLARE(posEkfConfig_t, posEkfConfig);

void posEkfSetup(void);                                     // after altLoopInit and posLoopInit
bool posEkfIsActive(void);                                  // pos_loop_est = EKF
uint16_t posEkfRateHz(void);
void posEkfTask(timeUs_t currentTimeUs);
void posEkfGyroSample(const float gyroDps[3]);              // filtered gyro, deg/s, every PID loop
void posEkfAccSample(const float accADC[3], uint16_t acc1G);   // calibrated, aligned, before the low-pass
