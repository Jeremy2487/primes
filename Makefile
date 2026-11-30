CC ?= cc
BUILD ?= build
CFLAGS ?= -O3
STRICT = -std=c17 -Wall -Wextra -Wpedantic -Werror
SAN = -O2 -g -fsanitize=address,undefined -fno-omit-frame-pointer
LDFLAGS += -lm

CORE_SRCS = wheel_dag.c sieve.c
CORE_HDRS = sieve.h wheel_dag.h

.PHONY: all check bench ablation clean

all: zipper-sieve

$(BUILD):
	mkdir -p "$@"

zipper-sieve: main.c $(CORE_SRCS) $(CORE_HDRS)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) -DNDEBUG main.c $(CORE_SRCS) $(LDFLAGS) -o "$@"

$(BUILD)/check_zipper: check_zipper.c $(CORE_SRCS) $(CORE_HDRS) | $(BUILD)
	$(CC) $(CPPFLAGS) $(STRICT) $(SAN) check_zipper.c $(CORE_SRCS) $(LDFLAGS) -o "$@"

bench_sieve: bench_sieve.c $(CORE_SRCS) $(CORE_HDRS)
	$(CC) $(CPPFLAGS) -O3 -DNDEBUG $(STRICT) bench_sieve.c $(CORE_SRCS) $(LDFLAGS) -o "$@"

check: $(BUILD)/check_zipper
	"$(BUILD)/check_zipper"

bench: bench_sieve zipper-sieve
	./bench_sieve 1000000
	./bench_sieve 2000000
	./bench_sieve 8000000
	./bench_sieve 16000000
	./bench_sieve 64000000
	./zipper-sieve 250000000 --scaling

ablation: zipper-sieve
	./zipper-sieve --ablation

clean:
	$(RM) -r "$(BUILD)" zipper-sieve bench_sieve
