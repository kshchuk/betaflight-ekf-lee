# Offline replay of the position/height estimators on recorded flights (see replay.py for the entry point).
#   make -C src/test/posekf_replay          builds build/replay_main (KF; and the EKF when pos_ekf_core.c is present)
# Host C compiler only; -O2 -ffast-math as the firmware.
CC      ?= cc
MAIN    := ../../main
FLIGHT  := $(MAIN)/flight
BUILD   := build
SRC     := replay_main.c $(FLIGHT)/alt_loop_core.c $(FLIGHT)/pos_loop_core.c
HDR     := $(FLIGHT)/alt_loop_core.h $(FLIGHT)/pos_loop_core.h
SPECS   := $(FLIGHT)/alt_loop_core.h:altLoopParams_t:altParams $(FLIGHT)/pos_loop_core.h:posLoopParams_t:posParams
CFLAGS  := -std=gnu17 -O2 -ffast-math -Wall -Wextra -Wshadow -I$(MAIN) -I$(BUILD)

ifneq ($(wildcard $(FLIGHT)/pos_ekf_core.c),)
SRC     += $(FLIGHT)/pos_ekf_core.c
HDR     += $(FLIGHT)/pos_ekf_core.h
SPECS   += $(FLIGHT)/pos_ekf_core.h:posEkfParams_t:ekfParams
CFLAGS  += -DHAVE_EKF
endif

.PHONY: all clean
all: $(BUILD)/replay_main

$(BUILD)/params_table.h: gen_params.py $(HDR)
	@mkdir -p $(BUILD)
	python3 gen_params.py $@ $(SPECS)

$(BUILD)/replay_main: $(SRC) $(HDR) $(BUILD)/params_table.h
	$(CC) $(CFLAGS) -o $@ $(SRC) -lm

clean:
	rm -rf $(BUILD)
