CC       ?= cc
CFLAGS   ?= -std=c17 -O3 -Wall -Wextra -Wpedantic -Werror
CPPFLAGS ?= -Iinclude
LDFLAGS  ?= -lm

SAN_FLAGS = -std=c17 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -Wall -Wextra -Wpedantic -Werror

.PHONY: all test asan lean-check clean

all: findprime

findprime: src/findprime.c src/main.c include/findprime.h
	$(CC) $(CPPFLAGS) $(CFLAGS) src/findprime.c src/main.c -o findprime $(LDFLAGS)

test_runner: src/findprime.c tests/test_findprime.c include/findprime.h
	$(CC) $(CPPFLAGS) $(CFLAGS) src/findprime.c tests/test_findprime.c -o test_runner $(LDFLAGS)

test: test_runner
	./test_runner

asan: src/findprime.c tests/test_findprime.c include/findprime.h
	$(CC) $(CPPFLAGS) $(SAN_FLAGS) src/findprime.c tests/test_findprime.c -o test_runner_asan $(LDFLAGS)
	./test_runner_asan

lean-check:
	cd lean && lake build

clean:
	rm -f findprime test_runner test_runner_asan
	rm -rf *.dSYM
