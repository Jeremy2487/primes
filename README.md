# Sub-Sqrt-Log Word-RAM Prime Sieve (`findprime`)

Portable **C17** implementation (`include/findprime.h`, `src/findprime.c`) and **zero-`sorry` Lean 4 formal proofs** (`lean/SubsqrtSieve/`) for deterministic prime enumeration below the classical $`\Theta(n / \log\log n)`$ composite-marking barrier in the $`w`$-bit Word-RAM model ($`w = \Theta(\log n)`$).

## Scope & Honest Model Boundaries

Before reading the complexity table below, keep three distinctions clear:

1. **What `src/findprime.c` implements:** The 4-stage unconditional deterministic Word-RAM architecture (**Algorithm 1a**, $`\Theta(n / \sqrt{\log n})`$ Word-RAM operations in $`\Theta(n)`$ bits) and its squaring-band streaming variant (**Algorithm 3a**, $`\Theta(n / \sqrt{\log n})`$ operations in $`\Theta(n / 2^{\sqrt{\log_2 n}})`$ bits), written in portable C17 over `uint64_t` words. It does **not** implement the 512-dimensional XOR network-coding circuit of [Li, Li, & Liu (2026)](https://arxiv.org/html/2610.20079v4), whose constant factors only pay off at astronomically large $`n`$.
2. **Word-RAM vs. Turing Machine vs. 64-bit hardware:** The $`\Theta(n / \sqrt{\log n})`$ bound holds in the standard $`w`$-bit Word-RAM ($`w = \Theta(\log n)`$)—the same model as [Pritchard (1981)](https://www.semanticscholar.org/paper/A-sublinear-additive-sieve-for-finding-prime-number-Pritchard/395faecfa4b56dbef3fbc28e37e14b4f6f1fd175) and [Atkin & Bernstein (2004)](https://cr.yp.to/papers/primesieves.pdf). On a strict Multitape Turing Machine (no random access), [Harvey (2026)](https://arxiv.org/abs/2606.22851) remains faster; in wall-clock time on real 64-bit CPUs, L1-tuned segmented SIMD sieves (such as `primesieve`) remain faster than asymptotic Word-RAM prototypes.
3. **What `lean/SubsqrtSieve/` proves:** The Lean 4 modules formally prove the **universal unbounded mathematical correctness** of the 4-stage sieve for all $`x \ge 2`$ and all stage cutoffs $`W_0 \le Y`$, the exactness and two-sided involutivity of the 3-XOR subword transpose, carry-free subword scalar multiplication and lane unpacking, Stage 4 Mairson uniqueness, and the algebraic stage-balancing/squaring-band inequalities. They do **not** verify the C17 compiler/AST or formalize analytic number theory (Prime Number Theorem / Mertens' theorem).

| Algorithm Family for `findprime(n)` | Regime | Word-RAM Ops ($`w = \Theta(\log n)`$) | Multitape Turing Bit Ops | Working Space (Bits) |
| :--- | :--- | :--- | :--- | :--- |
| Sieve of Eratosthenes | Deterministic | $`\Theta(n \log\log n)`$ | $`\Omega(n \log n \log\log n)`$ | $`\Theta(n)`$ |
| Linear Sieves ([Mairson 1977](https://www.semanticscholar.org/paper/Some-new-upper-bounds-on-the-generation-of-prime-Mairson/c8cfbab907b64300bca8a26f398f19018478f8c8); [Pritchard 1987](https://www.semanticscholar.org/paper/Linear-Prime-Number-Sieves%3A-A-Family-Tree-Pritchard/00b18bc55c2495aa9ebaf71a99ec70d7fb45c6a0)) | Deterministic | $`\Theta(n)`$ | $`\Theta(n \log n)`$ ([Sergeev 2016](https://arxiv.org/abs/1604.01154)) | $`\Theta(n)`$ to $`\Theta(n \log n)`$ |
| Dynamic Wheel & Quadratic Sieves ([Pritchard 1981](https://www.semanticscholar.org/paper/A-sublinear-additive-sieve-for-finding-prime-number-Pritchard/395faecfa4b56dbef3fbc28e37e14b4f6f1fd175); [Atkin & Bernstein 2004](https://cr.yp.to/papers/primesieves.pdf)) | Deterministic | $`\Theta(n / \log\log n)`$ | $`\Theta(n \log^2 n / \log\log n)`$ | $`\Theta(n / \log\log n)`$ to $`n^{1/2+o(1)}`$ |
| Algebraic Parity + BCH Syndromes ([Harvey 2026, Thm. 1.2](https://arxiv.org/abs/2606.22851)) | Deterministic | $`O((n / \sqrt{\log n})\log\log n \cdot 2^{\log^* n})`$ | $`\mathbf{O(n \sqrt{\log n}\log\log n \cdot 2^{\log^* n})}`$ | $`\Theta(n \log\log n)`$ |
| **`findprime(n)` — Algorithm 1a** (implemented in `src/findprime.c`) | **Deterministic** | $`\mathbf{\Theta(n / \sqrt{\log n})}`$ | N/A (uses Word-RAM random access) | $`\Theta(n)`$ |
| **`findprime_stream(n)` — Algorithm 3a** (implemented in `src/findprime.c`) | **Deterministic** | $`\mathbf{\Theta(n / \sqrt{\log n})}`$ | N/A (uses Word-RAM random access) | $`\mathbf{\Theta(n / 2^{\sqrt{\log_2 n}})}`$ |
| Paper-Only Extension (Alg. 1b/1c, via [Li, Li, & Liu 2026](https://arxiv.org/html/2610.20079v4); [Tal 2026](https://eccc.weizmann.ac.il/report/2026/331/)) | Deterministic (preprint-dependent) | $`O_\delta(n / (\sqrt{\log n}\,(\log\log n)^{1/4-\delta}))`$ | $`O(n \log n / (\log\log\log n)^{1/2-o(1)})`$ | $`\Theta(n / 2^{\sqrt{\log_2 n}\,(\log\log n)^{1/4-\delta}})`$ |
| Randomized Parity + BCH Syndromes ([Harvey 2026, Thm. 1.3](https://arxiv.org/abs/2606.22851)) | Las Vegas | $`O((n / \log n)(\log\log n)^2 \cdot 4^{\log^* n})`$ | $`O(n (\log\log n)^2 \cdot 4^{\log^* n})`$ | $`\Theta(n \log\log n)`$ |
| Unconditional Bitmap / Prime-List Floor | Lower Bound | $`\Omega(n / \log n)`$ | $`\Omega(n)`$ | $`\Theta(n)`$ |

## 1. How It Works

### What Problem Are We Solving?
Given an integer $`n`$, `findprime(n)` enumerates **every prime number** $`\le n`$.

1. **Duplicate work** — $`\Theta(n \log\log n)`$: Eratosthenes crosses off $`30 = 2 \times 3 \times 5`$ three separate times. Linear sieves ([Mairson 1977](https://www.semanticscholar.org/paper/Some-new-upper-bounds-on-the-generation-of-prime-Mairson/c8cfbab907b64300bca8a26f398f19018478f8c8)) fix duplicates so each composite is crossed off **once**, dropping the work to $`\Theta(n)`$ operations.
2. **The Wheel-Sieve Wall** — $`\Theta(n / \log\log n)`$: Rolling a repeating primorial bitmask ("wheel") and copying it across memory knocks out multiples of small primes ($`2, 3, 5, 7, \dots`$) in bulk. By Mertens' theorem, however, even a wheel up to prime size $`\approx \log n`$ still leaves roughly $`n / \log\log n`$ surviving numbers, almost all of which are still composite. Any sieve that crosses off those remaining composites **one by one** is locked to $`\Omega(n / \log\log n)`$.

### How `findprime(n)` Breaks Through That Wall
To beat $`\Theta(n / \log\log n)`$ deterministically without FFTs, **one $`w`$-bit word operation must generate, route, and clear multiple composites at once** across medium-sized primes. `findprime(n)` partitions primes $`p \le \sqrt{n}`$ into strictly disjoint stages:

```text
Primes p <= sqrt(n):
  [p <= W0]                  [2^j .. 2^(j+1)) up to Y = 2^(sqrt(log n))         [p >= Y]
  +------------------------+ +------------------------------------------------+ +----------------------+
  | STAGE 1: Wheel Tiling  | | STAGES 2 & 3: Subword Pack + XOR Sort + Merge  | | STAGE 4: Y-Rough     |
  | Copy repeating w-bit   | | Pack multiple small segment offsets into ONE   | | Mairson Tail         |
  | primorial bitmasks     | | word, multiply in parallel, 3-XOR transpose    | | Only ~n/sqrt(log n)  |
  | across the array via   | | lanes to group by target word, merge streams,  | | composites remain;   |
  | doubling memcpy.       | | and clear bits in ONE single sweep.            | | clear p*r in O(1).   |
  +------------------------+ +------------------------------------------------+ +----------------------+
```

#### Stage 1: Cheap-Copy Primorial Bitmasks (`fp_tile_wheel_segment`)
For the smallest primes ($`p \le W_0`$), their pattern repeats periodically across $`w`$-bit words. We build one period and tile it across the bitmap by doubling `memcpy` slices, eliminating small-prime multiples at $`w`$ integers per word operation.

#### Stage 2: Subword Lane Packing, Single-Multiply Offsets & 3-XOR Transpose (`fp_sieve_octaves_on_range`)
For medium primes in dyadic octave $`G_j = [2^j, 2^{j+1})`$ ($`2^{j_{\mathrm{start}}} \le p < Y`$):

1. **Shrink composite coordinates into local offsets:** Slice $`[0, n]`$ into segments of width $`S_j = 2^j \cdot w`$ bits (with $`w = 64`$ in C). Inside one segment, every composite offset is $`< 2^j \cdot 64`$, fitting in $`\beta_j = j + 8`$ bits so $`B_j = \lfloor w / \beta_j \rfloor`$ coordinates pack into one machine word.
2. **Compute multiple `p * r` products in ONE multiplication:** Reading an 8-bit chunk `c` from the $`2^j`$-rough bitmap $`R_{2^j}`$, a 256-entry lookup table (`pack_lo[c]`) packs set-bit offsets $`(0..7)`$ into $`\beta_j`$-bit lanes. One multiplication and addition computes all local coordinates simultaneously:
   ```c
   uint64_t coords = (sub_tbl.pack_lo[byte_mask] * p)
                   + base_off * sub_tbl.lane_ones[cnt];
   ```
   Because $`7 \cdot p + \text{base\_off} < 14 \cdot 2^j + 64 \cdot 2^j = 78 \cdot 2^j < 256 \cdot 2^j = 2^{j+8}`$, no lane can overflow into its neighbor (`lean/SubsqrtSieve/SubwordScalarMul.lean`).
3. **Group scattered hits by target word via 3-XOR Subword Transpose (`fp_xor_transpose_block`):** We reuse a single preallocated packed buffer per octave (zero per-segment `malloc`/`free` churn), apply a 4-step tile-level Columnsort pass using masked 3-XOR subword matrix transposition:
   ```c
   uint64_t t = (a ^ (b >> shift)) & group_mask;
   a ^= t;
   b ^= (t << shift);
   ```
   and merge sorted packed runs so all hits landing in the same 64-bit word collapse into one `(word_idx, mask64)` pair.

#### Stage 3: Cross-Octave Tournament Merge & Single Scatter
Each octave emits its compressed `(word_idx, mask64)` stream $`\mathcal{S}_j`$. A balanced binary tournament merges all octave streams (OR-ing masks on matching `word_idx`) and clears composite bits in the main bitmap in **one** pass.

#### Stage 4: Canonical $`Y`$-Rough Mairson Tail & Squaring-Band Streaming
After Stages 1–3 clear all primes $`< Y = 2^{\lfloor \sqrt{\log_2 n} \rfloor}`$, only $`\Theta(n / \ln Y) = \Theta(n / \sqrt{\log n})`$ $`Y`$-rough composites remain. In `findprime(n)`, the prefix $`[1, n/Y]`$ of the bitmap already gives $`R_Y`$, and walking $`p \ge Y`$ upward with deferred deletion clears every $`Y`$-rough composite uniquely once (`lean/SubsqrtSieve/MairsonUniqueness.lean`). In `findprime_stream(n)`, slicing $`[0, n]`$ into $`Y_0`$ outer blocks while keeping 1-bit rough bitmaps at squaring thresholds $`Y_{k+1} = Y_k^2`$ shrinks working space to $`\Theta(n / 2^{\sqrt{\log_2 n}})`$ bits.

## 2. Formal Complexity Analysis

In the unit-cost $`w`$-bit Word-RAM ($`w = \Theta(\log n) \ge \lceil \log_2 n \rceil`$, precomputed Four-Russians tables $`\le O(n^{1/2})`$ words):

1. **Octave Index Cancellation:** For octave $`G_j = [2^j, 2^{j+1}) \cap P`$, PNT and Mertens' theorem give $`|G_j| = \Theta(2^j / j)`$ and $`M_j = \sum_{p \in G_j} |C_p| = \Theta(n / j^2)`$ composites. Inside segments $`I_{j,s}`$ of width $`S_j = 2^j w`$, packing $`B_j = \Theta((\log n)/j)`$ local $`\beta_j`$-bit coordinates per word uses:

   ```math
   W_j = \frac{M_j}{B_j} = \frac{\Theta(n / j^2)}{\Theta((\log n)/j)} = \Theta\left(\frac{n}{j \log n}\right) \text{ words}
   ```

   Visiting all $`(p, s)`$ pairs costs $`|G_j| \cdot \lceil n / S_j \rceil = \Theta(n / (j \log n))`$ ops.
2. **Stage 2 vs. Stage 4 Balance (`ComplexityAlgebra.lean`):** Merging $`|G_j|`$ streams across $`\Theta(j)`$ levels (or packed sorting in $`O(j \cdot W_j)`$ ops) costs $`\Theta(n / \log n)`$ Word-RAM operations per octave ($`j`$ cancels identically). Running $`J_*`$ octaves costs $`\Theta(n J_* / \log n)`$, while Stage 4 clears $`\Phi(n, 2^{J_*}) - \pi(n) = \Theta(n / J_*)`$ composites in $`O(1)`$ random access each. By AM–GM (`stage_balance_am_gm`), balancing $`J_* / \log n = 1 / J_*`$ at $`J_* = \lfloor \sqrt{\log_2 n} \rfloor`$ yields $`\mathbf{\Theta(n / \sqrt{\log n})}`$ deterministic Word-RAM operations.
3. **Zero-Penalty Sublinear Space (`squaring_band_geom_sum`):** Across squaring thresholds $`Y_k = Y_0^{2^k}`$ ($`Y_0 = 2^{\lfloor \sqrt{\log_2 n} \rfloor}`$), total rough-bitmap space is $`\sum_{k \ge 0} \lfloor n / Y_k \rfloor < 2n / Y_0 = \Theta(n / 2^{\sqrt{\log_2 n}})`$ bits, and total Stage 4 hits satisfy:

   ```math
   \sum_{k \ge 0} \sum_{Y_k \le p < Y_{k+1}} |R_{Y_k} \cap [p, n/p]| \ll \sum_{k \ge 0} \frac{n}{\ln Y_k}\ln\frac{\ln Y_{k+1}}{\ln Y_k} = \sum_{k \ge 0} \frac{n \ln 2}{2^k \ln Y_0} = \Theta\left(\frac{n}{\sqrt{\log n}}\right)
   ```

## 3. Repository Layout, Build, Benchmark & Lean 4 Proofs

```text
.
├── include/findprime.h                   # Public C17 API: findprime(), findprime_list(), findprime_stream()
├── src/findprime.c                       # 4-stage C17 implementation (disjoint stages, reusable buffers)
├── src/main.c                            # CLI driver (--count, --list, --stream, --stream-list, --bench)
├── tests/test_findprime.c                # Exhaustive [0..2000], boundary, 10^7 bit-oracle, and 5*10^7 tests
├── lean/                                 # Zero-sorry Lean 4 formal proofs (Core Init only)
│   ├── lakefile.lean & lean-toolchain    # Pinned to leanprover/lean4:v4.14.0
│   ├── SubsqrtSieve.lean                 # Root verification module
│   └── SubsqrtSieve/
│       ├── XorTranspose.lean             # 3-XOR subword butterfly swap, invariance & two-sided involutivity
│       ├── SubwordScalarMul.lean         # Parallel subword multiply, lane unpacking & octave non-overflow
│       ├── MairsonUniqueness.lean        # Universal `∀ x >= 2` 4-stage correctness & Mairson uniqueness
│       ├── ComplexityAlgebra.lean        # Squaring-band geometric sum, AM-GM balance & octave cancellation
│       └── ExecutableSieve.lean          # Executable 4-stage spec certified vs trial division via `decide`
└── .github/workflows/ci.yml              # GitHub Actions CI: C17 (-O3 + ASan/UBSan) & Lean 4 `lake build`
```

### Build, Sanitizer Tests & Honest Benchmark
```sh
make all test
make asan
./findprime 50000000 --bench
```

### Lean 4 Formal Verification
With [`elan` / Lean 4](https://github.com/leanprover/elan) installed (and automatically checked in GitHub Actions via `leanprover/lean-action@v1`):
```sh
make lean-check
```
