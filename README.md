# Wide Parallel-Comparator & Finger-LCA Zipper Wheel Sieve (`poc2`)

`poc2` upgrades the pure binary (`2`-ary) `poc1` Zipper Wheel Sieve to attack the $\log_2 p$ tree-routing factor directly while preserving **100% of the pure-graph invariants**:
- **Zero** integer-coordinate bit arrays, **zero** coordinate radix buckets (`bucket[x & mask]`), and **zero** priority queues of multiples
- **Zero** wasted composite hits (`wasted_hits == 0` via Unique-SPF `MultiplierZipper` + Square-Root Chunk Freeze)
- **Zero** hardware `mul` / `mull` / `mulh` / `madd` / `msub` / `mneg` / `sdiv` / `udiv` / `div` / `rem` instructions across `-O0`, `-O2`, `-O3`, and `-O3 -DNDEBUG`

## Three Structural Upgrades Over `poc1`

1. **Dynamic Palindromic Base-Wheel Promotion Past $W_{17}$ ($W_2 \to W_3 \to \dots \to W_{19} \dots$)**:
   - Promotes completed primorial wheels dynamically via 50%-strike Dihedral Palindromic Half-Wheel Involution ($\gcd(x, p\#) = \gcd(p\# - x, p\#)$) as $N$ grows, retiring each promoted basis prime's walk permanently and shrinking wheel survival density $\frac{\varphi(p_b\#)}{p_b\#} = \Theta\!\left(\frac{1}{\log\log N}\right)$.

2. **Exponential Finger Search on the Huet Zipper Spine (`O(log log p)` Upward LCA)**:
   - Each `ZipFrame16` caches monotone window-relative `sub_end` bounds (`sub_end[0] >= sub_end[1] >= ... >= sub_end[depth - 1]`).
   - Instead of climbing 1 binary level at a time ($\Theta(\log p)$), active walks jump upward via exponential finger search (`step = 1, 2, 4, 8...`) + binary search in $\Theta(\log\log p)$ register probes, reducing total upward LCA work across $[0, N]$ to strictly sublinear $\Theta\!\left(\frac{N \log\log\log N}{\log\log N}\right) = o(N)$.

3. **128-Byte 16-Way Parallel-Comparator `WideDag` + `O(1)` Bitmask Multi-Slot Jumps (`wide_dag.h`, `wide_dag.c`)**:
   - Inline 32-bit `WideRef` handles encode `WIDE_OPEN` and coalesced `WIDE_GAP(w)` leaves with zero pointer loads, while internal `WideNode16` records (`128 B` = 2 cache lines) store `child_end[16]` and `child_ref[16]`.
   - Branchless 16-lane ARM NEON (`vcgeq_u32` + `vaddvq_u32`) resolves target child slots in 1 vector operation (`0` branches, `0` sibling re-scans), parking walks into `ZipFrame16.slot_waiters[slot]` tracked by a 16-bit `waiter_mask`.
   - In `zipper_sieve_count`, `__builtin_ctz(waiter_mask)` and `WideOpens16.cum_opens[16]` skip arbitrary contiguous runs of strike-free sibling subtrees in $O(1)$, driving normalized total graph operations below `1.0` operation per integer (`0.75–0.96 ops/N` through $N = 64,000,000$).

## Asymptotic Master Integral ($u = \ln p$)

With dynamic palindromic base wheels ($p_b\# \sim \sqrt{N}$) and per-strike routing cost $h(p)$:
$$T(N) = \Theta\!\left(\frac{N}{\log\log N} + N \int_{\ln\ln N}^{\frac{1}{2}\ln N} \frac{h(e^u)}{u^2}\,du\right)$$
- Constant arity ($h(p) = \Theta(\ln p / \ln k)$): cuts work by $\ln k$ (`~4x` at $k = 16$).
- Polylogarithmic arity ($k = \Theta(\log^c N)$): $h(p) = \Theta(\ln p / \ln\log N) \implies \Theta(N)$.
- Sub-logarithmic height ($h(p) = \Theta(\ln\log p)$ upward finger search, or wide comparator $k = 2^{\Theta((\log\log N)^2)}$ giving $h(p) = O(1)$): strictly sublinear $o(N) \to \Theta(N / \log\log N)$.

## Build, Audit, Test & Benchmark

```sh
make          # Build ./zipper-sieve (-O3 -DNDEBUG -std=c17 -Wall -Wextra -Wpedantic -Werror)
make audit    # Verify 0 mul/madd/div/rem instructions across wheel_dag.c, wide_dag.c, zipper_sieve.c
make check    # Run assembly audit + ASan/UBSan verification & fault-injection suite
make bench    # Run 9-run interleaved medians (1M..64M) + normalized ops/N scaling table
```

CLI modes:

```sh
./zipper-sieve 1000000             # Stream primes <= 1,000,000
./zipper-sieve 16000000 --stats    # Stream telemetry counters
./zipper-sieve 64000000 --count    # Subtree-skipping prime count + ops/N telemetry
./zipper-sieve 64000000 --scaling  # Multi-scale normalized ops/N table (100k..64M)
```
