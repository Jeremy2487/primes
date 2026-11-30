# `poc5`: Clean-Sheet $\Theta(n / \log\log n)$ Persistent Wheel-DAG + Bengelloun Sieve

`poc5` is a clean-sheet C17 implementation of full ordered prime enumeration $y(n) = \{p \le n : p \text{ prime}\}$ in **$\Theta(n / \log\log n)$ elementary Word-RAM operations** with zero priority queues, zero spine waiter queues, zero duplicate composite strikes (`wasted_hits == 0`), and 100% compatibility with `bench_sieve.c`.

## Architecture

1. **Persistent `WheelDag` + Coalesced Flattening (`wheel_dag.h`, `wheel_dag.c`)**:
   Grows $W_2 = \text{Concat}(\text{Gap}(1), \text{Open})$ to $W_{p_b}$ ($B = p_b\# \le \max(210, \lfloor\sqrt{n}\rfloor)$) via `(node_id, phase)`-memoized `Strike(Repeat(p, W), p, 0)` with automatic boundary `Gap` coalescing, then flattens $W_{p_b}$ into its $\varphi(B)$ `Open` survivor offsets (`0` closed positions visited).
2. **2-Level `Repeat` Directory + Exact 128-Bit Reciprocal Dispatch (`sieve.c`)**:
   Partitions $C = \lfloor n / B \rfloor + 1$ copies into $M_1 \ge \lceil\sqrt{C}\rceil$ macro-blocks of $M_1$ micro-copies, recycling drained micro-pages with zero `memset` and resolving `c = t / B, r = t % B` in $O(1)$ worst-case ops.
3. **Left-to-Right Unique-SPF Multiplier Engine (`sieve.c`)**:
   Adapts [Bengelloun (1986) / Sorenson (2015)](https://arxiv.org/abs/1503.02592) and the [Sieve of Pritchard](https://en.wikipedia.org/wiki/Sieve_of_Pritchard): `PrimeWalk`s spawn only for $p \le \sqrt{n}$ at $p^2$, `CompositeWalk`s spawn for rough composites $m \le n / P_0$ across $P_0 \dots \operatorname{spf}(m)$, and walk spawning halts completely after the first sentinel prime $> n / P_0$.

## Apple Silicon Clang Verification & 1-Thread Benchmarks

```sh
make check   # -std=c17 -Wall -Wextra -Wpedantic -Werror -fsanitize=address,undefined
make bench   # 9-run interleaved 1T bench_sieve (1M..64M) + scaling up to 250M
```

| $N$ | $B$ | $\pi(N)$ | `bench_sieve` `segmented` (`1T`) | `bench_sieve` `poc5` (`1T`) | `wasted_hits` | `elem_ops / N` | `elem_ops * ln(ln(N)) / N` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1,000,000` | `210` | `78,498` | `1.131 ms` | `2.539 ms` | `0` | `4.0360` | `10.5976` |
| `2,000,000` | `210` | `148,933` | `1.739 ms` | `4.021 ms` | `0` | `4.1186` | `11.0162` |
| `8,000,000` | `2,310` | `539,777` | `6.471 ms` | `15.528 ms` | `0` | `3.5302` (`@10M`) | `9.8138` (`@10M`) |
| `16,000,000` | `2,310` | `1,031,130` | `13.057 ms` | `31.771 ms` | `0` | `3.6279` (`@25M`) | `10.2859` (`@25M`) |
| `64,000,000` | `2,310` | `3,785,086` | `53.483 ms` | `131.285 ms` | `0` | `3.7857` (`@100M`) | `11.0296` (`@100M`) |
| `250,000,000` | `2,310` | `13,679,318` | `216.53 ms` | `521.84 ms` | `0` | `3.8577` | `11.4267` |
