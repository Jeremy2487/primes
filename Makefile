CC       := cc
STD      := -std=c17
WARN     := -Wall -Wextra -Werror -Wpedantic -Wconversion -Wshadow
OPT_REL  := -O3
OPT_SAN  := -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer

SRCS_CORE := dag.c eager_oracle.c sieve_dag.c

.PHONY: all test sanitize bench clean

all: test_suite bench_telemetry

test_suite: $(SRCS_CORE) test_suite.c dag.h eager_oracle.h sieve_dag.h
	$(CC) $(STD) $(WARN) $(OPT_REL) $(SRCS_CORE) test_suite.c -o test_suite

test_suite_san: $(SRCS_CORE) test_suite.c dag.h eager_oracle.h sieve_dag.h
	$(CC) $(STD) $(WARN) $(OPT_SAN) $(SRCS_CORE) test_suite.c -o test_suite_san

bench_telemetry: $(SRCS_CORE) bench_telemetry.c dag.h eager_oracle.h sieve_dag.h
	$(CC) $(STD) $(WARN) $(OPT_REL) $(SRCS_CORE) bench_telemetry.c -o bench_telemetry

sanitize: test_suite_san
	./test_suite_san

test: test_suite
	./test_suite

bench: bench_telemetry
	./bench_telemetry

clean:
	rm -f test_suite test_suite_san bench_telemetry *.o
	rm -rf *.dSYM
