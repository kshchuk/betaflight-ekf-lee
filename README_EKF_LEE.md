# Betaflight 4.5 with an on-board EKF and Lee position control

This fork adds vision-guided position control to Betaflight 4.5.0 for small quadrotors. A companion VIO computer
(not part of this repo) sends position fixes and setpoints; the flight controller estimates its own state and
flies the loop on board. Status: experimental. It has flown on a 75 mm whoop. Not for anything you cannot afford to crash.

## What it adds

- **Error-state EKF** (`src/main/flight/pos_ekf_core.[ch]`, link in `pos_ekf.h`, `pos_ekf_link.h`): 15 states
  (position, velocity, attitude, accelerometer bias, gyro bias), IMU-driven, with delayed external position fixes
  (fixes are stamped on the FC clock and fused at their capture time), yaw fixes, gating, zero-velocity and level
  pseudo-measurements, and a rotor-drag model (drag coefficients, motor-rpm scaling). Pure C, float only, no
  Betaflight includes, so the host tests run it unchanged.
- **Geometric SE(3) position loop** (`pos_loop_core.[ch]`, `pos_loop.[ch]`): the controller of Lee, Leok and McClamroch
  (CDC 2010), ported from FDCL's `uav_geometric_control` (MIT notice kept in `pos_loop_core.c`). It outputs thrust and
  attitude targets that go into Betaflight's rate or angle loop (`pos_loop_att`); the rate PID, filters and mixer are untouched.
- **Vertical channel** (`alt_loop_core.[ch]`, `alt_loop.[ch]`): height estimate, hover-thrust learning, take-off,
  landing and touchdown detection, guards (vision gaps, floor and ceiling refusals, impact, failsafes). It owns the
  throttle override; the position loop hands it its thrust while flying.
- **HIL-SIH** (`src/main/hil/`, `USE_HIL_SIH`): the quad's physics runs on the flight controller; simulated gyro,
  accelerometer, battery and ESC telemetry replace the real ones and no motor output is initialised. The HIL build
  refuses to arm with a real battery connected. Not for flight.
- **Host tests** (plain C compiler, no Betaflight framework): `src/test/posekf`, `src/test/posloop`, `src/test/altloop`,
  `src/test/hil`, plus replays of recorded flight windows and a QEMU Cortex-M4F instruction-count bench (`src/test/posekf/qemu`).

## Feeding it from a VIO or mocap system

All messages are little endian MSP v2, over the FC's serial MSP port or wrapped in CRSF MSP frames (pass-through
of MSP over the CRSF link). Exact layouts are documented at the top of `src/main/flight/pos_loop.h` and `alt_loop.h`.

- `MSP2_POS_LOOP` (0x4811): `u8 version (1), u8 seq, u8 flags, u8 n fixes (0..3)`, then an optional 22-byte setpoint
  (`i16 p[3] mm, v[3] mm/s, a[3] mm/s^2, yaw 1e-4 rad, yaw rate 1e-4 rad/s`, vision frame, z up), then `n` fixes of 13 bytes
  (`i16 x, y, z mm, i16 yaw 1e-4 rad (-32768 = none), u32 captureUs on the FC clock (0 = now minus pos_loop_link_delay), u8 sigma mm`).
  Flags: bit0 engage, bit1 land, bit2 quiet (no reply), bit3 setpoint present, bit4 reply wanted. The reply (48 bytes)
  carries mode, vertical state, failsafe causes, estimated position, velocity, yaw, and fix statistics. A setpoint plus
  two fixes is 52 bytes and fits one CRSF MSP push. Over CRSF the reply is sent every `pos_loop_reply_div`-th request.
- `MSP2_ALT_LOOP` (0x4810): height-only version (engage, land, `zRef`, `vzFf`, up to 2 height fixes, 36-byte reply).
- The FC clock time is in every reply, so the host can map its camera timestamps to `captureUs`.

The loop engages only when `pos_loop_enable` is on, the craft is armed, in ANGLE mode, the host sets engage, and the
sticks are centred (deflection beyond `pos_loop_stick_release` hands roll, pitch and yaw back to the pilot). Arming is
always done by the pilot. If fixes stop, the loop holds, then the vertical channel lands.

## CLI settings

- `pos_loop_est = KF | EKF` selects the estimator (the EKF replaces only the estimator; take-off, landing and guards keep their logic).
- `pos_loop_*`: enable, attitude mode (`pos_loop_att`), gains (`kx`, `kv`, `ki`, `c1`, `kr`), limits (`tilt_max`, `v_max`,
  `rate_max`), geofence (`fence_*`), fix handling (`fix_sigma`, `fix_gate`, `fix_timeout`, `link_delay`), `cmd_timeout`.
- `pos_ekf_*`: noise and bias parameters, fix and yaw gates, drag model, zero-velocity, level and tilt pseudo-measurements. Units are in `pos_ekf_link.h`.
- `alt_loop_*`: height filter, hover guess, thrust map, climb and descent rates, landing and impact thresholds, timeouts.

`dump` lists everything. Settings are tolerated as missing in an older EEPROM.

## Supported target

Tested on BETAFPVG473 (STM32G474) only. Other G4, F7 and H7 targets build the same code but are untested. The
estimator timing was measured on G474 (Cortex-M4F @ 170 MHz).

## CPU and RAM notes (STM32G474)

- The EKF code runs from the CCM SRAM, speed-optimised, to meet its deadline at the configured `pos_ekf_rate_hz` (default 1000, range 100..1000).
- The flight image needs more RAM than the HIL layout leaves, so `src/link/stm32_flash_g474_flight.ld` (selected in
  `mk/mcu/STM32G4.mk` when `USE_HIL_SIH` is off) spills 6.5 KB of RAM into the CCM SRAM.
- Check CPU load in the CLI (`tasks`) before flying a new build.

## Build

```
make configs                      # fetch the Betaflight target configs
make CONFIG=BETAFPVG473 OPTIONS="USE_ALT_LOOP USE_POS_LOOP"                  # flight image
make CONFIG=BETAFPVG473 OPTIONS="USE_ALT_LOOP USE_POS_LOOP USE_HIL_SIH"      # HIL-SIH image (no real flight)
```

Host tests:

```
make -C src/test/posekf test
make -C src/test/posloop test
make -C src/test/altloop test
make -C src/test/hil test
```

## Branches

`main` is the current flight line (the EKF with the flight fixes). The other branches are the steps and experiments it grew from
(`fc/alt-loop`, `fc/pos-loop`, `fc/ekf*`, `hil/sih`). `master` follows upstream Betaflight.

## License

GPLv3, like Betaflight (see `LICENSE`). The Lee controller port keeps the MIT notice of FDCL's `uav_geometric_control`.
