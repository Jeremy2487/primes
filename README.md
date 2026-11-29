# Adaptive 256-Way Super-Node, Spoke-DAG & Sublinear Zipper Wheel Sieve (`poc3`)

`poc3` advances the Persistent Wheel-DAG (`[0, 1] -> Repeat(p, W)`) + [Huet Zipper](https://www.cambridge.org/core/journals/journal-of-functional-programming/article/zipper/0C058890B8A9B588F26E6D68CF0CE204) prime sieve to chase **both** the fastest known asymptotic Big-O for enumerating all primes $\le n$ (`y(n)`) **and** head-to-head wall-clock speed against L1-segmented flat bit-array sieves—while preserving every pure-graph constraint:
- **Zero** integer-coordinate bit arrays (`arr[x]`), **zero** coordinate radix buckets (`bucket[x & mask]`), and **zero** priority queues/heaps of multiples
- **Zero** wasted composite hits (`wasted_hits == 0` via Unique-SPF bijection)
- **Zero** hardware `mul` / `mull` / `mulh` / `madd` / `msub` / `mneg` / `sdiv` / `udiv` / `div` / `rem` instructions across `-O0`, `-O2`, `-O3`, and `-O3 -DNDEBUG`

## Asymptotic Big-O Landscape for `y(n)` (All Primes $\le n$)

Across all published algorithms in computer science, the asymptotic hierarchy for finding all primes $\le n$ is:

| Algorithm Class | Time Complexity (Operations) | Space Complexity | Core Mechanism & Reference |
| :--- | :--- | :--- | :--- |
| Classic / Segmented Eratosthenes | $\Theta(n \log\log n)$ | $O(\sqrt{n})$ bits | Sums $n/p$ harmonic strikes via [Mertens' Second Theorem](https://en.wikipedia.org/wiki/Mertens%27_theorems); see [Sorenson (2015)](https://arxiv.org/pdf/1503.02592) |
| Linear Sieves (Mairson / Pritchard / Gries–Misra) | $\Theta(n)$ | $\Theta(n)$–$O(\sqrt{n})$ | Unique-SPF single strike per composite, or fixed-$w$ Word-RAM SWAR wheel tree |
| **Sublinear Record Class** ([Pritchard 1981](https://www.semanticscholar.org/paper/A-sublinear-additive-sieve-for-finding-prime-number-Pritchard/395faecfa4b56dbef3fbc28e37e14b4f6f1fd175); [Atkin & Bernstein 2004](https://www.ams.org/mcom/2004-73-246/S0025-5718-03-01501-1/S0025-5718-03-01501-1.pdf)) | **$\Theta\!\left(\frac{n}{\log\log n}\right)$** | $O(\sqrt{n})$–$O(n)$ | Dynamic wheel $p_b\#$ ([Sieve of Pritchard](https://en.wikipedia.org/wiki/Sieve_of_Pritchard)) or quadratic forms ([Hartman & Sorenson 2024](https://arxiv.org/pdf/2406.09150)) |
| Information-Theoretic Output Bound | $\Omega\!\left(\frac{n}{\log n}\right)$ | $O(1)$ aux | Writing $\pi(n) \sim \frac{n}{\ln n}$ primes ([Rosser & Schoenfeld 1962](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.full)) — **open gap below $\Theta(n / \log\log n)$** |

### Exact Master Integral Theorem for Persistent Wheel-DAG + Zipper Sieves

With self-generating Dihedral Palindromic Base Wheels $B = p_b\#$ ($p_b \sim c \ln n$, built in $O(\varphi(B))$ time via 50%-strike half-wheel involution $\gcd(x, B) = \gcd(B - x, B)$), both initial coalesced wheel spokes and Unique-SPF composite strikes on $[2, n]$ equal:
$$C_B(n) = \frac{\varphi(B)}{B}n + O(\varphi(B)) = \Theta\!\left(\frac{n}{\log\log n}\right), \qquad S(n) = C_B(n) - \pi(n) + O(b) = \Theta\!\left(\frac{n}{\log\log n}\right).$$
When routing a strike of prime $p$ costs $h(p)$ operations, total routing work ($u = \ln p$) is governed by:
$$W_{\text{route}}(n) = \Theta\!\left(n \int_{\ln\ln n}^{\frac{1}{2}\ln n} \frac{h(e^u)}{u^2}\,du\right).$$
- **Bounded-Degree Pointer Machine ($d = O(1)$)**: $d^{h(p)} \ge \Omega(p) \implies h(p) = \Omega(\ln p) \implies \Theta(n \log\log n)$ (`poc1`).
- **$w$-Bit Word-RAM SWAR ($k = \Theta(\log n / \log\log n)$, zero `mul`/`div`, zero coordinate arrays)**: $h(p) = \Theta(\ln p / \ln\log n) \implies \Theta(n)$ (strictly linear; cf. [Fredman & Willard 1993](https://www.sciencedirect.com/science/article/pii/0022000093900404)).
- **Exponential Finger LCA Search on Huet Zipper Spine**: $h_{\text{up}}(p) = \Theta(\ln\log p) \implies \Theta\!\left(\frac{n \log\log\log n}{\log\log n}\right) = o(n)$ (strictly sublinear upward routing).
- **Adaptive Wide Parallel-Comparator Super-Nodes ($K(n) = 2^{\Theta((\log\log n)^2)}$)**: $h(p) = \lceil \frac{\ln p}{\ln K(n)} \rceil = O(1)$ amortized $\implies \mathbf{\Theta(n / \log\log n)}$, matching the fastest known asymptotic Big-O in computer science.

## Four Architectural Breakthroughs in `poc3`

1. **Coalesced-Spoke `WideSuper256` (`16 x 16 = 256` Spokes, Two-Stage `uint16_t` ARM NEON)**:
   - Fuses each survivor `OPEN` cell and its trailing closed `GAP(g - 1)` into a single variable-extent spoke edge, cutting leaf count in half (`0` slots wasted on `GAP`s).
   - Resolves 1 out of 256 spokes (`~1,400` integers of span) in 4 `vcgeq_u16` ARM NEON vector compares (`0` branches, `0` multiplies), with an $O(1)$ intra-`Super256` fast path and 256-bit `waiter_mask[4]` + `__builtin_ctzll` multi-spoke skips (`0.42–0.47 ops/n` through $10^8$).
2. **Self-Generating Palindromic Spoke Half-Wheel Builder (`wide_dag.c`)**:
   - Discovers each successive wheel prime $q = 1 + 2\cdot\text{hgap}_0$ directly from the previous wheel with **zero** hardcoded prime tables, building $W_{13}$ (`12.5 KiB`, L1D-resident) in `~15 µs` and $W_{17}$ (`191 KiB`, L2-resident) in `~100 µs`.
3. **`SpokeChunkBank` 16-ary Persistent COW Multiplier DAG (`256 B` `WalkCold`)**:
   - Replaces binary multiplier pointer-chasing with 64-byte `MLeaf16` + 128-byte `MNode16` copy-on-write 16-ary trees and $P_{\max}(c) = \lfloor n / M_{\text{lo}}(c) \rfloor$ reader-horizon pruning (`93.75%` of strikes step in 4 instructions from L1/L2 cache).
4. **Lock-Free Multi-Core Subtree Slicing (`pthreads`)**:
   - Partitions `WideDag` into balanced `Super256` / Level-1 subtree slices across all hardware cores, positioning each worker's per-prime Unique-SPF multiplier cursor via zero-multiply restoring binary shift-subtract (`divmod_u64_nomul`) + NEON lower-bound search (`wasted_hits == 0` across all thread counts).

## Build, Audit, Verify & Benchmark

```sh
make          # Build ./zipper-sieve (-O3 -DNDEBUG -std=c17 -Wall -Wextra -Wpedantic -Werror -pthread)
make audit    # Verify 0 mul/madd/div/rem instructions across wheel_dag.c, wide_dag.c, zipper_sieve.c
make check    # Run assembly audit + ASan/UBSan verification, oracle & parallel exactness suites
make bench    # Run 9-run interleaved medians vs segmented (1M..64M) + sublinear scaling table
```

Environment controls:
- `ZIPPER_THREADS=1` (or `./zipper-sieve <N> --count 1`): force single-core execution.
- `ZIPPER_SUBLINEAR=1`: enable uncapped self-generating primorial growth ($p_b\# \le n/4$).
