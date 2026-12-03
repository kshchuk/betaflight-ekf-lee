#!/bin/sh
# Instruction counts of the position EKF's calls on a Cortex-M4F (QEMU netduinoplus2, -icount shift=0: 1 instruction =
# 1 ns of virtual time, read through SysTick). Needs arm-none-eabi-gcc and qemu-system-arm; the budget on the board:
# every posEkfPredict call <= 5k instructions, <= 3.5k on average, posEkfFix (it only queues) <= 1k.
#   ARM_GCC_BIN=<dir of arm-none-eabi-gcc> ./run_bench.sh
HERE=$(cd "$(dirname "$0")" && pwd)
M=$HERE/../../../main
SDK=${ARM_GCC_BIN:-$HOME/tools/xpack-arm-none-eabi-gcc-10.3.1-2.3/bin}
cd "$HERE" || exit 1
"$SDK/arm-none-eabi-gcc" -mcpu=cortex-m4 -mthumb -mfpu=fpv4-sp-d16 -mfloat-abi=hard -O2 -ffast-math -std=gnu17 -Wno-pedantic -I"$M" \
  -ffunction-sections -fdata-sections -Wl,--gc-sections -T link.ld -specs=nano.specs -specs=nosys.specs -nostartfiles \
  bench.c -lm -o bench.elf || exit 1
qemu-system-arm -M netduinoplus2 -kernel bench.elf -nographic -semihosting-config enable=on,target=native \
  -icount shift=0,align=off -serial null -monitor none > bench.out 2>&1 &
pid=$!
i=0
while [ $i -lt 80 ]; do sleep 0.5; grep -q "^done" bench.out && break; i=$((i + 1)); done
kill $pid 2>/dev/null
cat bench.out
