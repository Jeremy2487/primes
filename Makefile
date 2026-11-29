CC ?= cc
BUILD ?= build
CFLAGS ?= -O3
STRICT = -std=c17 -Wall -Wextra -Wpedantic -Werror
SAN = -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer
LDFLAGS += -pthread

CORE_SRCS = wheel_dag.c wide_dag.c zipper_sieve.c
CORE_HDRS = sieve.h sieve_hooks.h wheel_dag.h wide_dag.h zipper_sieve.h

.PHONY: all audit check bench clean

all: zipper-sieve

$(BUILD):
	mkdir -p "$@"

zipper-sieve: main.c $(CORE_SRCS) $(CORE_HDRS)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) -DNDEBUG main.c $(CORE_SRCS) $(LDFLAGS) -o "$@"

$(BUILD)/check_zipper: check_zipper.c $(CORE_SRCS) $(CORE_HDRS) sieve_inspector.h eager_oracle.h | $(BUILD)
	$(CC) $(CPPFLAGS) $(STRICT) $(SAN) -DSIEVE_ENABLE_HOOKS check_zipper.c $(CORE_SRCS) $(LDFLAGS) -o "$@"

bench_sieve: bench_sieve.c $(CORE_SRCS) $(CORE_HDRS)
	$(CC) $(CPPFLAGS) -O3 -DNDEBUG $(STRICT) bench_sieve.c $(CORE_SRCS) $(LDFLAGS) -o "$@"

audit: $(CORE_SRCS) $(CORE_HDRS) | $(BUILD)
	@set -e; \
	for opt in "-O0" "-O2" "-O3" "-O3 -DNDEBUG"; do \
		$(CC) $(CPPFLAGS) $$opt $(STRICT) -S wheel_dag.c -o "$(BUILD)/wheel_dag.s"; \
		$(CC) $(CPPFLAGS) $$opt $(STRICT) -S wide_dag.c -o "$(BUILD)/wide_dag.s"; \
		$(CC) $(CPPFLAGS) $$opt $(STRICT) -S zipper_sieve.c -o "$(BUILD)/zipper_sieve.s"; \
		if grep -Ein '^[[:space:]]+(sdiv|udiv|idiv|div|[su]?(mul|mull|mulh|maddl?|msubl?|mnegl?)|imul|srem|urem)[bwlq]?[[:space:]]' "$(BUILD)/wheel_dag.s" "$(BUILD)/wide_dag.s" "$(BUILD)/zipper_sieve.s"; then \
			exit 1; \
		fi; \
		echo "PASS zero-mul/madd/div/rem assembly audit ($$opt)"; \
	done

check: audit $(BUILD)/check_zipper
	"$(BUILD)/check_zipper"

bench: bench_sieve zipper-sieve
	./bench_sieve 1000000
	./bench_sieve 2000000
	./bench_sieve 8000000
	./bench_sieve 16000000
	./bench_sieve 64000000
	./zipper-sieve 100000000 --scaling

clean:
	$(RM) -r "$(BUILD)" zipper-sieve bench_sieve
