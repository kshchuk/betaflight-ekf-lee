# Host tests of the HIL-SIH model and MSP payloads. Needs only a C compiler: make -C src/test/hil
CC      ?= cc
MAIN    := ../../main
SRC     := test_hil_sih.c $(MAIN)/hil/hil_sih_model.c $(MAIN)/hil/hil_sih_proto.c
CFLAGS  := -std=gnu17 -O2 -Wall -Wextra -Wdouble-promotion -Wshadow -Werror -I$(MAIN)

.PHONY: test vectors clean

test: test_hil_sih test_hil_sih_fastmath
	./test_hil_sih
	./test_hil_sih_fastmath

vectors: test_hil_sih
	./test_hil_sih --vectors

test_hil_sih: $(SRC) $(MAIN)/hil/hil_sih_model.h $(MAIN)/hil/hil_sih_proto.h
	$(CC) $(CFLAGS) -o $@ $(SRC) -lm

# the firmware is built with -ffast-math: the finite checks must survive it
test_hil_sih_fastmath: $(SRC) $(MAIN)/hil/hil_sih_model.h $(MAIN)/hil/hil_sih_proto.h
	$(CC) $(CFLAGS) -ffast-math -Wno-nan-infinity-disabled -Wno-unknown-warning-option -o $@ $(SRC) -lm

clean:
	rm -f test_hil_sih test_hil_sih_fastmath
