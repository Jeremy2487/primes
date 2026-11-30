# Pure Lazy Single-Walk Persistent DAG Prime Sieve

A clean-sheet C17 implementation of a **pure, lazy, single-walk Directed Acyclic Graph (DAG) prime sieve** using Clojure-style persistent structural sharing, upward composite-gap merging, a local zipper cursor, and just-in-time skip-counting promises—with zero flat arrays, bitsets, priority queues, or push-ahead waiter queues.

---

## 1. Big-$O$ and Big-$\Theta$ Complexity

In plain English, **Big-$O$** and **Big-$\Theta$** describe how total work (time) and memory (space) grow as the target limit $n$ gets huge—independent of CPU speed:

* **Big-$O$ ("At Most" / Upper Speed Limit)**: $O(f(n))$ means work grows **no faster than** a constant multiple of $f(n)$.
* **Big-$\Theta$ ("Exact Growth Rate" / Tight Bound)**: $\Theta(f(n))$ means $f(n)$ is **both** the ceiling and the floor—work tracks a constant multiple of $f(n)$ as $n$ scales.

Here are the exact **Word-RAM Big-$O$ and Big-$\Theta$ bounds** for enumerating all primes up to $n$ (`sieve(n)`), comparing the classic array Sieve of Eratosthenes against the two verified DAG branches in this repository:

| Algorithm | Time Big-$O$ & Big-$\Theta$ | Peak Working Space | Finished Graph Size | Plain-English Meaning |
| :--- | :--- | :--- | :--- | :--- |
| **Classic Eratosthenes (Array)** | $O(n \log\log n)$, $\Theta(n \log\log n)$ | $\Theta(n)$ bits | $\Theta(n)$ slots | Re-crosses off small primes' multiples forever; copying blocks in an array costs as much as re-marking them |
| **Stage 1: Pure 2-Way Binary DAG** (`stage1-pure-dag`) | $O(n \log\log n)$, $\Theta(n \log\log n)$ | $O\!\left(\frac{n}{\log\log n}\right)$, $\Theta\!\left(\frac{n}{\log\log n}\right)$ words | $\Theta\!\left(\frac{n}{\log n}\right)$ leaves, $O\!\left(\frac{n}{\log n \log\log n}\right)$ DAG nodes | Copy-pastes finished wheel cycles in $O(1)$ and collapses composite gaps; only upper 2-way branch hops keep time at $\Theta(n \log\log n)$ (`~2.0 n ln ln n` ops empirically) |
| **Stage 2: Word-Scale Upper Jumps ($B = \Theta(\log n)$)** (`stage2-upper-branch`) | $O(n)$, $\Theta(n)$ | $O\!\left(\frac{n}{\log\log n}\right)$, $\Theta\!\left(\frac{n}{\log\log n}\right)$ words | $\Theta\!\left(\frac{n}{\log n}\right)$ leaves, $O\!\left(\frac{n}{\log n \log\log n}\right)$ DAG nodes | Replaces $\log_2 p$ upper binary hops with $O(1)$-indexed $\Theta(\log n)$-way jumps, canceling the $\log\log n$ factor (`~4.3 n` ops empirically) |
| **Stage 2 Theoretical Limit ($B = 2^{(\log\log n)^2}$)** | $O\!\left(\frac{n}{\log\log n}\right)$, $\Theta\!\left(\frac{n}{\log\log n}\right)$ | $O\!\left(\frac{n}{\log\log n}\right)$, $\Theta\!\left(\frac{n}{\log\log n}\right)$ words | $\Theta\!\left(\frac{n}{\log n}\right)$ leaves | Sublinear time when upper fanout grows super-logarithmically |

*(For scale, $\ln(\ln n)$ grows extraordinarily slowly: at $n = 25{,}000{,}000$, $\ln(\ln n) \approx 2.84$.)*

---

## 2. How It Works in Plain English

### The Root Problem: Skip-Counting Repeats in Giant Cycles

Every prime number starts an endless rhythm of crossing off its multiples: `2` crosses off every 2nd number, `3` every 3rd, `5` every 5th. Together, those rhythms form repeating wallpaper patterns ("wheels"):

* Primes `2` and `3` repeat every **$2 \times 3 = 6$** numbers.
* Primes `2, 3, 5` repeat every **$6 \times 5 = 30$** numbers.
* Primes `2, 3, 5, 7` repeat every **$30 \times 7 = 210$** numbers.

In a flat array, "copying and pasting" a 210-slot pattern forward takes 210 steps—no faster asymptotically than crossing those multiples off from scratch.

### Idea 1: $O(1)$ Copy-Paste by Sharing Pointers (Turning a Tree into a DAG)

Instead of a flat array, positions live in a tree of 2-way branches whose leaves are either **`0` (unmarked candidate)** or **`1` (marked composite)**. Every unmarked slot in the entire graph points to the **exact same single `0` node** in memory.

When we want 5 copies of the finished 6-slot pattern $G_6$ (covering `0..29`), we don't duplicate $G_6$ five times. We create a tiny handful of parent branches whose edges all point straight to the **same existing $G_6$ root**:

```text
          [ Period-30 Skeleton (0..29) ]
                 /              \
           (0..11)              (12..29)
           /     \             /        \
       Copy 0   Copy 1     Copy 2      (18..29)
       (0..5)   (6..11)   (12..17)     /      \
          \       |         |      Copy 3   Copy 4
           \      |         |     (18..23) (24..29)
            \     |         |        /        /
             v    v         v       v        v
              +----------------------------+
              |  Shared G_6 Root  [0..5]   |   <-- ONE object in memory!
              |  0:1 | 1:0 | 2..4:1(3) |5:0|
              +----------------------------+
```

Whether $G$ covers 6 numbers or $9{,}699{,}690$ numbers, adding a shared copy is **$O(1)$ per reference** and visits zero children inside $G$.

### Idea 2: Clojure-Style Minimal Cloning + Collapsing Composite Deserts

How do you cross off a number inside Copy 0 without accidentally corrupting Copy 1, Copy 2, Copy 3, and Copy 4, which all share the same $G_6$ node?

We use **persistent structural sharing** (the same idea behind `git` commits and Clojure persistent vectors), paired with **upward `1`-merging**:

1. You clone **only** the single path of branches leading to a genuine `0 -> 1` flip; every untouched sibling branch keeps pointing to the original shared nodes.
2. Whenever two neighboring `1` (composite) leaves meet as you step back up, they **fuse into a single wide `1(width)` leaf**—permanently pruning the interior branches above them.
3. Canonical deduplication (hash-consing) ensures any two edited branches with the same children resolve to the exact same physical DAG node.

Here is what happens when prime `5` crosses off position `5` in **Copy 0 (`0..5`)** and checks **Copy 1 (`6..11`)**:

```text
  BEFORE (inside shared G_6):
        G_6 (0..5)
        /        \
    (0..1)      (2..5)
    /    \      /    \
  1(1)    0   1(3)    0     <-- slots 2,3,4 already fused into ONE leaf `1(3)`!
  [0]    [1] [2..4]  [5]

  IN COPY 0 (0..5): Prime 5 hits slot [5], flipping 0 -> 1(1), which fuses with 1(3) into 1(4)!
      Copy 0' (0..5)        <-- Only Copy 0 gets a new root
        /        \
    (0..1)       1(4)       <-- Entire right branch collapsed into ONE leaf [2..5]!
   (shared!)    [2..5]

  IN COPY 1 (6..11): Prime 5's next multiple is 10 (local offset 4), which lands INSIDE 1(3) [8..10]!
      Copy 1 (6..11)  ===>  0 clones! Keeps pointing to the exact original G_6 root,
                            so 11 (offset 5) stays 0 (Prime!).
```

Whole stretches of consecutive composite numbers ("prime gaps") collapse into single `1(w)` nodes. By the end of `[0..n]`, the finished graph shrinks to strictly alternating `0` prime leaves and `1(gap)` prime-gap leaves ($2\,\pi(n)$ leaves total). At $19\# = 9{,}699{,}690$, nearly 10 million positions compress into just **173,787** canonical DAG nodes (`55.8x` compression).

### Idea 3: One Left-to-Right Zipper Walk + "Just-in-Time" Promises

Starting from the root for every number $1, 2, 3, \dots, n$ would cost $\log_2 n$ hops per number ($n \log n$ work). Instead, we combine two mechanisms:

* **A Local Zipper Cursor**: The cursor lives down at the leaves, stepping sideways to its immediate neighbor in `< 2` vertical steps on average and leaping across an entire collapsed `1(w)` composite desert in a **single step**.
* **Just-in-Time Promises (Restricted to Unmarked `0` Multipliers)**: When the cursor lands on an unmarked `0` at position $p$, it emits $p$ as prime and attaches a lazy promise whose first wake-up is **$p^2$** (since $2p, 3p, \dots, (p-1)p$ already share smaller prime factors). After $p^2$, $p$'s promise uses its own tiny multiplier zipper on the DAG behind the cursor to step **only** to multipliers $p \cdot m$ where $m$ itself is unmarked—so promises never waste descents on numbers already divisible by smaller primes.

```text
  Single Left-to-Right Walk:
  [Already Sealed & Merged Prefix] ---> (Cursor at x) ---> [Unforced Right Branches]
   1(2), 0, 0, 1(1), 0, 1(1), 0...        emits p,           (100% untouched & uncloned
        ^                                 attaches lazy       until cursor reaches them!)
        |                                 promise @ p^2
   Multiplier zippers read `0`s here
   so p only strikes fresh composites!
```

* **Keeping Early Squares Out of Reusable Wheel Templates ($121 < 210$)**: While walking `30..209` to finish the period-210 wheel, prime `11` reaches $11^2 = 121 < 210$ (along with `143`, `169`, `187`, `209`). If `121` were sealed into the reusable 210-slot wheel, copy-pasting it to `210..419` would falsely mark $210 + 121 = 331$ (prime). To prevent this, only the single prime currently completing its wheel cycle seals its flips into the reusable template (and retires permanently at $M_k$); larger primes mark `121, 143, 169...` only on the local Copy-0 sieve view until it becomes their turn to extend the wheel.

### Idea 4: How Stage 2 Drops Time from $\Theta(n \log\log n)$ to $\Theta(n)$

In Stage 1, DAG sharing already lowers total node clones and zipper navigation to sublinear $\Theta(n / \log\log n)$. Stage 1 remains $\Theta(n \log\log n)$ only because near the top of `[0, n]`, each of the $\Theta\!\left(\frac{n}{p \ln p}\right)$ strikes of a large prime $p$ must take $\log_2 p$ binary left/right decisions down a 2-way tree ($\frac{n}{p \ln p} \cdot \log_2 p = \frac{n}{p} \implies \Theta(n \log\log n)$ by Mertens' Second Theorem).

Stage 2 (`stage2-upper-branch`) fixes that bottleneck directly inside the DAG by giving upper branches **$B(n) = 2^{D(n)} = \Theta(\log n)$ outgoing jump edges** (`DagJumpDesc`, e.g., 32-way compressed jumps):

```text
  Stage 1 (2-Way Upper Tree):                  Stage 2 (32-Way Word-Scale Upper Jump):
           [Root]                                              [Root]
           /    \     \                                 /   /   |  ...  \   \
         [ ]    [ ]    5 binary hops                  [0] [1]  [2] ... [30] [31]
         / \    / \    per 32-way span                 |
       ... ... ... ...                               1 arithmetic division: slot = offset / span!
```

Instead of 5 sequential binary hops, a promise selects the target child in **1 hardware division**, cutting upper-level hops per strike from $\log_2 p$ to $\frac{\log_2 p}{\log_2 \log n}$. That $\log\log n$ divisor cancels Mertens' sum, flattening end-to-end work to **linear $\Theta(n)$ time** while reconstructing the exact same canonical binary DAG on branch exit.

---

## 3. Verified Empirical Scaling & Eager-Oracle Proof Suite

Both `stage1-pure-dag` and `stage2-upper-branch` pass all **6 automated verification & fault-injection suites** under strict C17 warnings (`-Wall -Wextra -Werror -Wpedantic -Wconversion -Wshadow`) with **AddressSanitizer & UndefinedBehaviorSanitizer**:

1. **Canonical Wheel Identity vs. Eager Oracle**: Bit-for-bit identical canonical `NodeId`s across all 8 primorial wheels $2\#=2$ through $19\#=9{,}699{,}690$, exact $\varphi(p\#)$ unmarked counts, palindromic symmetry, and `0` adjacent `1` leaves.
2. **Step-by-1 Prefix Equivalence & Unforced Right-Branch Audit**: 2,599 consecutive single-integer prefixes (`x = 2..2,600`) match the cropped Eager Oracle run-for-run with 100% of open right-hand frames verified unforced and uncloned.
3. **Clojure Sharing, Phase Isolation & $121 < 210$ Guard**: Retained $G_6$ stays intact forward and reverse; Copy 1 of $G_6+5$ reuses `G_6` with `0` clones; `121, 143, 169 = 1` in Copy 0 while `331 = 0` in Copy 1.
4. **Just-in-Time Work & Cloning Accounting**: `0` children visited on prime discovery/wheel extension; `0` clones on misses, already-marked runs, and unmodified branch exits.
5. **$> 2^{64}$ Overflow ($53\#$) & Full Stream Parity**: Lazy wheel extended to $53\# = 32{,}589{,}158{,}477{,}190{,}044{,}730 > 2^{64}$ in `106` DAG nodes; exact prime count & ordered 64-bit FNV-1a hash on every limit `0..1,000` and at $n = 10{,}000{,}000$ ($\pi(10^7) = 664{,}579$, `0x12d5c6dc402968d6`).
6. **Deliberate Fault-Injection Negative Controls & OOM Recovery**: Injecting (a) off-by-one phase wrap, (b) disabled seam merging, and (c) `121` template leak causes Checks 1–3 to fail (`9/9` caught); OOM injection budgets `0..40` recover cleanly with `0` leaks.

### Stage 1 vs. Stage 2 Head-to-Head Telemetry (Full Ordered Enumeration)

| Limit $n$ | Upper Fanout $B(n)$ | Stage 1 `PromFrm/n` | Stage 2 `PromFrm/n` | Stage 1 `Ops/n` | Stage 2 `Ops/n` | Op Reduction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $1{,}000$ | $8$-way | $0.884$ | $0.666$ | $3.775$ | $3.548$ | $6.01\%$ |
| $10{,}000$ | $8$-way | $1.270$ | $0.856$ | $4.335$ | $3.822$ | $11.83\%$ |
| $100{,}000$ | $16$-way | $1.615$ | $0.932$ | $5.140$ | $4.448$ | $13.46\%$ |
| $1{,}000{,}000$ | $32$-way | $1.908$ | $1.155$ | $5.452$ | $4.559$ | $16.38\%$ |
| $5{,}000{,}000$ | $32$-way | $2.093$ | $1.081$ | $5.489$ | $4.170$ | $24.02\%$ |
| $10{,}000{,}000$ | $32$-way | $2.181$ | $1.114$ | $5.669$ | $4.335$ | $23.53\%$ |
| $25{,}000{,}000$ | $32$-way | $2.223$ | $1.229$ | $5.469$ | $4.305$ | $21.29\%$ |

---

## 4. Build & Run

```bash
make sanitize   # Strict C17 warnings + AddressSanitizer & UndefinedBehaviorSanitizer
make test       # Release (-O3) run of all 6 Eager-Oracle & fault-injection suites
make bench      # Honest elementary-operation & wall-clock scaling benchmark (up to n = 25,000,000)
```

### Branches
* `stage1-pure-dag` — Clean-sheet Stage 1 pure 2-way binary persistent DAG baseline ($\Theta(n \log\log n)$ time).
* `stage2-upper-branch` — Stage 2 word-scale $B(n) = \Theta(\log n)$ multi-level compressed upper-DAG jumps ($\Theta(n)$ time), verified against the exact same 6-check Eager-Oracle suite.
