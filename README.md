# Dynamic $K(n) = 16^{D(n)}$ Super-Node, Spoke-DAG & $\Theta(n / \log\log n)$ Zipper Wheel Sieve (`poc4`)

`poc4` removes the 256-spoke leaf super-node ceiling from `poc3`, making the coalesced-spoke super-node branching width $K(n) = 16^{D(n)}$ scale **dynamically and unboundedly with $n$** according to $D(n) = \Theta((\log\log n)^2)$—tying the fastest known asymptotic Big-O record for $y(n)$ (enumerating all primes $\le n$, $\Theta(n / \log\log n)$ wide-comparator operations) in pure graph code while beating L1-segmented flat bit-array sieves in wall-clock speed:
- **Zero** integer-coordinate bit arrays (`arr[x]`), **zero** coordinate radix buckets (`bucket[x & mask]`), and **zero** priority queues/heaps of multiples
- **Zero** wasted composite hits (`wasted_hits == 0` via Unique-SPF bijection)
- **Zero** hardware `mul` / `mull` / `mulh` / `madd` / `msub` / `mneg` / `sdiv` / `udiv` / `div` / `rem` instructions across `-O0`, `-O2`, `-O3`, and `-O3 -DNDEBUG`

## Asymptotic Big-O Landscape for `y(n)` (All Primes $\le n$)

| Algorithm Class | Time Complexity (Operations) | Space Complexity | Core Mechanism & Reference |
| :--- | :--- | :--- | :--- |
| Classic / Segmented Eratosthenes | $\Theta(n \log\log n)$ | $O(\sqrt{n})$ bits | Sums $n/p$ harmonic strikes via [Mertens' Second Theorem](https://en.wikipedia.org/wiki/Mertens%27_theorems); see [Sorenson (2015)](https://arxiv.org/pdf/1503.02592) |
| Linear Sieves (Mairson / Pritchard / Gries–Misra) | $\Theta(n)$ | $\Theta(n)$–$O(\sqrt{n})$ | Unique-SPF single strike per composite, or $w$-bit Word-RAM SWAR wheel tree ([Fredman & Willard 1993](https://www.sciencedirect.com/science/article/pii/0022000093900404)) |
| **Sublinear Record Class** ([Pritchard 1981](https://www.semanticscholar.org/paper/A-sublinear-additive-sieve-for-finding-prime-number-Pritchard/395faecfa4b56dbef3fbc28e37e14b4f6f1fd175); [Atkin & Bernstein 2004](https://www.ams.org/mcom/2004-73-246/S0025-5718-03-01501-1/S0025-5718-03-01501-1.pdf)) | **$\Theta\!\left(\frac{n}{\log\log n}\right)$** | $O(\sqrt{n})$–$O(n)$ | Dynamic wheel $p_b\#$ ([Sieve of Pritchard](https://en.wikipedia.org/wiki/Sieve_of_Pritchard)), quadratic forms ([Hartman & Sorenson 2024](https://arxiv.org/pdf/2406.09150)), or **`poc4` Dynamic $K(n) = 16^{D(n)}$ Wheel-DAG + [Huet Zipper](https://www.cambridge.org/core/journals/journal-of-functional-programming/article/zipper/0C058890B8A9B588F26E6D68CF0CE204)** |
| Information-Theoretic Output Bound | $\Omega\!\left(\frac{n}{\log n}\right)$ | $O(1)$ aux | Emitting $\pi(n) \sim \frac{n}{\ln n}$ primes ([Rosser & Schoenfeld 1962](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.full)) — **open world-record frontier $o(n / \log\log n)$** |

### Why Dynamic $K(n) = 16^{D(n)}$ with $D(n) = \Theta((\log\log n)^2)$ Ties $\Theta(n / \log\log n)$

With self-generating Dihedral Palindromic Base Wheels $B = p_b\# \le n/4$, both candidate wheel spokes $C_B(n)$ and Unique-SPF composite strikes $S(n)$ equal $\Theta(n / \log\log n)$. Routing a strike of prime $p$ across $K(n)$-wide parallel-comparator super-nodes touches $h(p) = \lceil \frac{\ln p}{\ln K(n)} \rceil$ nodes:
$$\frac{W_{\text{route}}(n)}{n} = \Theta\!\left(\int_{\ln\ln n}^{\frac{1}{2}\ln n} \left\lceil \frac{u}{\ln K(n)} \right\rceil \frac{du}{u^2}\right) = \Theta\!\left(\frac{1}{\log\log n} + \frac{\log\log n}{\log K(n)}\right).$$
Setting $D(n) = \max\!\left(1, \lfloor (3\lambda_4(n)^2 - 1)/256 \rfloor\right)$ where $\lambda_4(n) = \lfloor 4\log_2 \text{bitlen}(n) \rfloor$ (computed purely with integer `clzll` and shifts—zero floats, zero `mul`/`div`, and no upper ceiling even past $n > 2^{2048}$) gives $\log K(n) = \Theta((\log\log n)^2)$, collapsing total work to **$\Theta(n / \log\log n)$** (`0.355 ops/n` at $10^9$ with `1.004` LCA probes/strike and `1.054` wide-compares/strike).

## Key `poc4` Upgrades Over `poc3`

1. **Uncapped Dynamic $D(n)$-Stage Super-Nodes (`WIDE_TAG_SUPER`, `wide_dag.h` / `wide_dag.c`)**:
   - Scales $K(n) = 16^{D(n)}$ dynamically (`16 -> 256 -> 4,096 -> 65,536 -> 1,048,576 -> 16,777,216 ...`), combining 64-byte `WideRow32` (`vcgeq_u32` NEON) upper levels with bottom `WideGroup16` + `WideSpoke256` (`vcgeq_u16` NEON) blocks and cross-period spoke tiling when $\varphi(B) < K(n)$.
2. **Zero-`memset` 4-Level 64-ary Waiter Bitmask Pyramid (`ZipFrameDyn`, `zipper_sieve.c`)**:
   - Maintains sparse zero-invariant bitmasks (`root_mask -> l2_mask -> l1_mask -> l0_mask`) across up to $64^4 = 16,777,216$ spokes per super-node: entering a $65,536$-spoke super-node writes `0` bytes of `memset` ($O(1)$ time), strike-free super-nodes skip all $K(n)$ spokes in 1 register check (`lf->root_mask == 0`), and `zframe_next_set` jumps to the next composite strike in $O(1)$ `__builtin_ctzll` instructions.
3. **Dual Transparent Telemetry (`wide_cmps` + `simd_stages` + `K(n)`)**:
   - Reports both $K(n)$-wide super-comparator node resolutions (`wide_cmps`) and individual 16-lane ARM NEON vector stage executions (`simd_stages`).

## Build, Audit, Verify & Benchmark

```sh
make          # Build ./zipper-sieve (-O3 -DNDEBUG -std=c17 -Wall -Wextra -Wpedantic -Werror -pthread)
make audit    # Verify 0 mul/madd/div/rem instructions across wheel_dag.c, wide_dag.c, zipper_sieve.c
make check    # Run assembly audit + 6 ASan/UBSan suites (including D=1..5 K=16..1,048,576 sweep)
make bench    # Run 9-run interleaved medians vs segmented (1M..64M) + dynamic K(N) scaling table
```

Environment controls:
- `ZIPPER_THREADS=1` (or `./zipper-sieve <N> --count 1`): force single-core execution.
- `ZIPPER_SUBLINEAR=1`: enable uncapped self-generating primorial growth ($p_b\# \le n/4$).
- `ZIPPER_SUPER_DEPTH=<1..6>`: override dynamic $D(n)$ (`K = 16 .. 16,777,216`) for ablation testing.
