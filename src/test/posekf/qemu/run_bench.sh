#!/bin/sh
# Instruction counts of the position EKF's calls on a Cortex-M4F (QEMU netduinoplus2, -icount shift=0: 1 instruction =
# 1 ns of virtual time, read through SysTick). Needs arm-none-eabi-gcc and qemu-system-arm. The budget on the board: a
# posEkfLinkStep call <= ~6.3k instructions (~60 us) in the HIL-like call mixes of bench_link, posEkfFix (it only queues) <= 1k.
#   ARM_GCC_BIN=<dir of arm-none-eabi-gcc> ./run_bench.sh                  the core alone (bench.c), call by kind of item
#   BENCH=bench_link ./run_bench.sh                                        the link and the loops, 200/250 Hz tasks with jitter,
#                                                                          VO fixes 0.03-0.24 s old, take-off, floor
#   CFLAGS=-DMASKS BENCH=bench_link ./run_bench.sh                         also the cost per set of items a call ran (fits itemCost)
#   BENCH=bench_items ./run_bench.sh                                       every work item (slice) alone: avg / max instructions, n
#   CFLAGS="-DPOS_EKF_CALL_RATE=0 -DPOS_EKF_CALL_BANK=0" BENCH=bench_over ./run_bench.sh   the fixed per-call overhead by part
# Built like the firmware's EKF files (-Ofast -fsingle-precision-constant -ffast-math); OPT=-O2 for the old model's flags.
HERE=$(cd "$(dirname "$0")" && pwd)
M=$HERE/../../../main
SDK=${ARM_GCC_BIN:-$HOME/tools/xpack-arm-none-eabi-gcc-10.3.1-2.3/bin}
cd "$HERE" || exit 1
B=${BENCH:-bench}      # bench (the core alone) or bench_link (the link, the loops, HIL-like call mixes)
EXTRA=""
[ "$B" = bench_link ] && EXTRA="$M/flight/pos_ekf_core.c $M/flight/pos_ekf_link.c $M/flight/alt_loop_core.c $M/flight/pos_loop_core.c"
[ "$B" = bench_items ] && EXTRA="$M/flight/alt_loop_core.c $M/flight/pos_loop_core.c"      # (it includes the core and the link)
[ "$B" = bench_over ] && EXTRA="$M/flight/alt_loop_core.c $M/flight/pos_loop_core.c"      # (it includes the core and the link)
"$SDK/arm-none-eabi-gcc" -mcpu=cortex-m4 -mthumb -mfpu=fpv4-sp-d16 -mfloat-abi=hard ${OPT:--Ofast -fsingle-precision-constant} -ffast-math $CFLAGS -std=gnu17 -Wno-pedantic -I"$M" \
  -ffunction-sections -fdata-sections -Wl,--gc-sections -T link.ld -specs=nano.specs -specs=nosys.specs -nostartfiles \
  "$B.c" $EXTRA -lm -o "$B.elf" || exit 1
qemu-system-arm -M netduinoplus2 -kernel "$B.elf" -nographic -semihosting-config enable=on,target=native \
  -icount shift=0,align=off -serial null -monitor none > "$B.out" 2>&1 &
pid=$!
i=0
while [ $i -lt 80 ]; do sleep 0.5; grep -q "^done" "$B.out" && break; i=$((i + 1)); done
kill $pid 2>/dev/null
cat "$B.out"
