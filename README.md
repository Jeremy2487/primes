# Pure Persistent Zipper Wheel Sieve (`zipper-sieve`)

A strict C17 implementation of a **Persistent Binary (`2`-ary) Wheel-DAG Prime Sieve** driven by a single foreground [Huet Zipper](https://www.cambridge.org/core/journals/journal-of-functional-programming/article/zipper/0C058890B8A9B588F26E6D68CF0CE204) cursor and intrusive Lowest-Common-Ancestor (LCA) `MultiplierZipper` walks—with **zero integer-coordinate bit arrays**, **zero priority queues of multiples**, **zero wasted composite hits**, and **zero hardware `mul`/`div`/`rem` instructions**.

## Architecture

1. **Canonical Hash-Consed Persistent Binary Wheel DAG (`wheel_dag.h`, `wheel_dag.c`)**:
   - Represents wheel intervals via 32-byte power-of-2 `WheelNode` records (`WHEEL_OPEN`, coalesced `WHEEL_GAP(w)`, and `WHEEL_CONCAT(L, R)`), starting from seed $W_2 = [0, 1] = \text{Concat}(\text{GAP}(1), \text{OPEN}(1))$ and wrapping $\text{Repeat}(p, W_{<p})$ via $O(\log p)$ binary doubling.
   - **Confluent Seam Coalescing**: Adjacent closed leaves across any `Concat` seam merge bottom-up into a single maximal `WHEEL_GAP(a + b)` leaf, guaranteeing identical canonical hash-consed `NodeRef` handles between eager full-period wheels and lazy single-cursor wheels.
   - **1-Bit Dihedral Palindromic Involution (`EDGE_MIRROR`)**: Exploits $\gcd(x, p\#) = \gcd(p\# - x, p\#)$ on $[1, p\# - 1]$ so completed primorial wheels $W_p$ build only the lower half $H_p$ on $[0, p\#/2)$ (`50%` strikes) and close $[p\#/2, p\#)$ in $O(\log p)$ time with `+0` interior upper-half nodes.

2. **L1-Hot LCA-Climbing Huet Zipper & Unique-SPF Multiplier-Zipper (`zipper_sieve.h`, `zipper_sieve.c`)**:
   - **Pure Relative Span Routing**: Active prime walks split into 16-byte L1-resident routing cells (`WalkHot`: relative `ordinary`, `next_walk`, `cold_id`) and 512-byte cold `MultiplierZipper` state (`WalkCold`), navigating solely via subtree `extent`s and parking on ancestor `ZipFrame.right_waiters` lists by climbing only to the LCA.
   - **Zero Wasted Hits (`Square-Root Chunk Freeze Lemma`)**: Each active prime $p$ steps its `MultiplierZipper` across persistent $W_{<p}$ DAG chunks (`30,030`-wide $W_{13}$ slices where primes $q \le \sqrt{R}$ produce persistent versions and a single frozen DAG root serves all primes $p > \sqrt{R}$), striking every composite $n \le N$ with $\operatorname{spf}(n) = p > 17$ **at most once** (`wasted_hits == 0`).
   - **Zero Hardware Multiply / Divide / Modulo**: All indexed structs have power-of-2 sizes (`8B`, `16B`, `32B`, `512B`), hashing uses shift-XOR bijections, multiplier gaps scale via additive `2*k*p` tables, and inline register barriers prevent compiler scalar-evolution `mul`/`madd` synthesis across `-O0`, `-O2`, `-O3`, and `-O3 -DNDEBUG`.

3. **Zero-Cost Hook-Separated Verification (`sieve_hooks.h`, `sieve_inspector.h`, `eager_oracle.h`)**:
   - Debugging callbacks (`SIEVE_ENABLE_HOOKS`) and prefix-to-cursor spine reconstruction (`materialize_prefix_to_cursor`) live cleanly outside the release data path (`0` bytes and `0` instructions in `-DNDEBUG` builds).

## Asymptotic Complexity (Binary `2`-ary Tree)

- **Composite Strikes**: $\Theta(N / \log\log N)$ under growing base wheels ($p_b\# \sim \sqrt{N}$), or $\Theta(N)$ with fixed $W_{17}$ (`0` duplicate composite hits).
- **Binary Tree Routing (`splits` + `lca_climb`)**: Each strike of prime $p$ climbs and splits across $\Theta(\log_2 p)$ binary levels, yielding
  $$\sum_{p_b < p \le \sqrt{N}} \frac{N}{p \ln p} \log_2 p = \Theta(N \log\log N)$$
  by Mertens' Second Theorem.

## Build, Verify & Benchmark

```sh
make          # Build ./zipper-sieve (-O3 -DNDEBUG -std=c17 -Wall -Wextra -Wpedantic -Werror)
make audit    # Verify 0 mul/madd/div/rem instructions across -O0, -O2, -O3, -O3 -DNDEBUG
make check    # Run assembly audit + ASan/UBSan verification & fault-injection suite
make bench    # Run 9-run interleaved benchmarks across N = 1M, 2M, 8M, 16M
```

CLI usage:

```sh
./zipper-sieve 1000000           # Stream primes <= 1,000,000
./zipper-sieve 16000000 --stats  # Print structural telemetry counters
```
