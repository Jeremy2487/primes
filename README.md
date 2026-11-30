# `poc7`: Persistent Wheel-DAG + Word-Aligned Copy-Paste + Hierarchical Optimal Gap Purging

`poc7` keeps **optimal gap purging** active across the entire $[0, n]$ domain via a 3-level 64-ary coalescing summary graph (`L0` 64-spoke leaves $\to$ `L1` 4,096-spoke internal nodes $\to$ `L2` 262,144-spoke super-blocks), preserving 100% streaming compatibility with untouched `bench_sieve.c` (`sieve_create` / `sieve_next` / `sieve_destroy`).

## Architecture & Exact Word-RAM Big-O

1. **Persistent `WheelDag` ($W_2 \to \dots \to W_{p_b}$, $B = p_b\# \le \lfloor\sqrt{n}\rfloor$)**:
   Grows dynamically with $\sqrt{n}$ (`wheel_dag.c`), merging every adjacent `Gap` across seams so closed wheel positions collapse before `L0` is instantiated ($O(\sqrt{n})$ ops).
2. **Word-Aligned Periodic Template Copy-Paste (`q_1 .. q_r` above $p_b$)**:
   Aligning $k_{\text{align}}$ copies of $W_{p_b}$ to a 64-spoke multiple ($W_{\text{unit}}$ `uint64_t` words) makes every prime $q > p_b$ word-periodic with exact length $W_{\text{unit}} \cdot q$ words (`0` bit-shifts). Cache-sliced `32 KiB` L1 passes copy-paste those templates across `L0` and build initial `L1`/`L2` gap summaries in one pass.
3. **Global Optimal Gap Purging (`p > p_tpl_max` up to $\lfloor\sqrt{n}\rfloor$, `wasted_hits == 0`)**:
   Each prime $p$ walks **only** unpurged `Open` multipliers $m \in [p, \lfloor n / p \rfloor]$ high-to-low (`MSB -> LSB`) through `L2 -> L1 -> L0`, skipping every purged `0` run (`clzll`) and every collapsed `L0`/`L1` subtree in $O(1)$. Clearing `p * m` immediately propagates `l0[wt] == 0` to `l1` and `l1[gt] == 0` to `l2`, permanently purging dead composites before later primes or prime readout run.
4. **Zero-Dead-Visit Prime Readout ($\Theta(\pi(n)) = \Theta(n / \log n)$)**:
   `sieve_next` / `sieve_next_slab` jumps directly between surviving `1` bits via `L2 -> L1 -> L0` `ctzll` (`0` dead slots visited, `0` dead words visited).

### Textbook Word-RAM ($w = \Theta(\log n)$-bit words) Complexity
* **Time**: **$\Theta(n / \log\log n)$** elementary Word-RAM operations (with word scans and final prime emission reduced to $\Theta(n / \log n) = o(n / \log\log n)$ and `elem_ops / N` down to **`0.69–0.78`**).
* **Space**: **$\Theta\!\left(\frac{n}{\log n \log\log n} + \sqrt{n}\right)$ words** ($\Theta(n / \log\log n)$ bits — a **$\Theta(\log n)\times$ Space Big-O reduction** vs. `poc5`/`poc6` multiplier walk heaps; `1.63 MiB` at `64M`).

## Native Apple Silicon Clang 1-Thread Full $y(n)$ Benchmarks

```sh
make check      # -std=c17 -Wall -Wextra -Wpedantic -Werror -fsanitize=address,undefined
make bench      # 9-run interleaved 1T bench_sieve (1M..64M) + scaling up to 250M
make ablation   # Gap-purging & template copy-paste ablation at 64M
```

### `bench_sieve` (`1T` `sieve_next` Item-by-Item, Median of 9 Interleaved Runs)

| $N$ | $\pi(N)$ | Ordered Hash | `segmented` (`1T`) | `poc7` (`1T`) | Speedup (`1T`) | `elem_ops / N` | `ops * ln(ln(N)) / N` | Graph RAM |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1,000,000` | `78,498` | `15806165577332988745` | `1.236 ms` | **`0.562 ms`** | **`2.20x`** | `0.6912` | `1.8150` | `0.03 MiB` |
| `2,000,000` | `148,933` | `13020770466069684446` | `2.001 ms` | **`0.855 ms`** | **`2.34x`** | `0.6930` | `1.8536` | `0.06 MiB` |
| `8,000,000` | `539,777` | `7063438964393814760` | `6.475 ms` | **`2.677 ms`** | **`2.42x`** | `0.7259` | `2.0078` | `0.22 MiB` |
| `16,000,000` | `1031,130` | `17283945856134212873` | `13.101 ms` | **`5.172 ms`** | **`2.53x`** | `0.7246` | `2.0351` | `0.43 MiB` |
| `64,000,000` | `3,785,086` | `11697560737818207959` | `53.664 ms` | **`20.074 ms`** | **`2.67x`** | `0.7396` | `2.1367` | `1.63 MiB` |

### `./zipper-sieve` 1-Thread Slab Scaling (`100K` to `1,000,000,000`)

| $N$ | $B$ | Templates (`p_max`) | Individual Purges | Graph RAM | `ops / N` | `ops * ll / N` | `segmented` (`1T`) | `poc7` (`1T`) | Speedup (`1T`) |
| ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1,000,000` | `210` | `35 (167)` | `28,968` | `0.03 MiB` | `0.6912` | `1.8150` | `1.50 ms` | **`0.37 ms`** | **`4.05x`** |
| `8,000,000` | `2,310` | `38 (191)` | `308,434` | `0.22 MiB` | `0.7259` | `2.0078` | `10.37 ms` | **`2.27 ms`** | **`4.57x`** |
| `64,000,000` | `2,310` | `43 (223)` | `2,812,697` | `1.63 MiB` | `0.7396` | `2.1367` | `53.92 ms` | **`11.82 ms`** | **`4.56x`** |
| `250,000,000` | `2,310` | `44 (227)` | `11,937,155` | `6.31 MiB` | `0.7613` | `2.2549` | `219.10 ms` | **`47.15 ms`** | **`4.65x`** |
| `1,000,000,000` | `30,030` | `36 (181)` | `55,174,604` | `23.50 MiB` | `0.7813` | `2.3682` | `931.54 ms` | **`229.37 ms`** | **`4.06x`** |
