# Host tests of the on-board position EKF (USE_POS_LOOP): make -C src/test/posekf
# Needs only a C compiler. Two builds, as in ../posloop: the firmware is built with -ffast-math.
CC      ?= cc
MAIN    := ../../main
SRC     := test_pos_ekf.c $(MAIN)/flight/pos_ekf_core.c
HDR     := $(MAIN)/flight/pos_ekf_core.h
CFLAGS  := -std=gnu17 -O2 -Wall -Wextra -Wshadow -Wpedantic -Werror -I$(MAIN)

.PHONY: test clean

test: test_pos_ekf test_pos_ekf_fastmath test_pos_ekf_deadline
	./test_pos_ekf
	./test_pos_ekf_fastmath
	./test_pos_ekf_deadline

test_pos_ekf: $(SRC) $(HDR)
	$(CC) $(CFLAGS) -o $@ $(SRC) -lm

test_pos_ekf_fastmath: $(SRC) $(HDR)
	$(CC) $(CFLAGS) -ffast-math -o $@ $(SRC) -lm

# the deadline gate with a fake cycle counter (the same core, POS_EKF_TEST_CYCLES; the suite's file is included for its helpers)
test_pos_ekf_deadline: test_pos_ekf_deadline.c test_pos_ekf.c $(MAIN)/flight/pos_ekf_core.c $(HDR)
	$(CC) $(CFLAGS) -Wno-unused-function -DPOS_EKF_TEST_CYCLES -o $@ test_pos_ekf_deadline.c $(MAIN)/flight/pos_ekf_core.c -lm

clean:
	rm -f test_pos_ekf test_pos_ekf_fastmath test_pos_ekf_deadline
