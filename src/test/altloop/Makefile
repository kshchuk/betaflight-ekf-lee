# Host tests of the on-board vertical channel (USE_ALT_LOOP). Needs only a C compiler: make -C src/test/altloop
CC      ?= cc
MAIN    := ../../main
SRC     := test_alt_loop.c $(MAIN)/flight/alt_loop_core.c
CFLAGS  := -std=gnu17 -O2 -Wall -Wextra -Wdouble-promotion -Wshadow -Werror -Wno-double-promotion -I$(MAIN)

.PHONY: test clean

test: test_alt_loop test_alt_loop_fastmath
	./test_alt_loop
	./test_alt_loop_fastmath

test_alt_loop: $(SRC) $(MAIN)/flight/alt_loop_core.h
	$(CC) $(CFLAGS) -o $@ $(SRC) -lm

# the firmware is built with -ffast-math
test_alt_loop_fastmath: $(SRC) $(MAIN)/flight/alt_loop_core.h
	$(CC) $(CFLAGS) -ffast-math -o $@ $(SRC) -lm

clean:
	rm -f test_alt_loop test_alt_loop_fastmath
