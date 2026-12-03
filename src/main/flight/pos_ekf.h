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
#include "flight/pos_ekf_link.h"
#include "pg/pg.h"

#define POS_EKF_EST_KF      0
#define POS_EKF_EST_EKF     1

typedef struct posEkfConfig_s {
    uint8_t est;                // pos_loop_est: KF (the loops' own filters, default) or EKF
    uint16_t rateHz;            // pos_ekf_rate_hz
    posEkfScaled_t s;           // the tunables (flight/pos_ekf_link.h has the units)
} posEkfConfig_t;

PG_DECLARE(posEkfConfig_t, posEkfConfig);

void posEkfSetup(void);                                     // after altLoopInit and posLoopInit
bool posEkfIsActive(void);                                  // pos_loop_est = EKF
uint16_t posEkfRateHz(void);
void posEkfTask(timeUs_t currentTimeUs);
void posEkfGyroSample(const float gyroDps[3]);              // filtered gyro, deg/s, every PID loop
void posEkfAccSample(const float accADC[3], uint16_t acc1G);   // calibrated, aligned, before the low-pass
