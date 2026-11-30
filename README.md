# Pure Lazy Single-Walk Persistent DAG Prime Sieve

Clean-sheet C17 implementation of a Clojure-style persistent hash-consed Directed Acyclic Graph (DAG) prime sieve driven by a single local left-to-right zipper and just-in-time skip-counting promises restricted to unmarked `0` multipliers inside the DAG.

## Branches

- **`stage1-pure-dag`**: Clean-sheet Stage 1 baseline branched directly from root commit `633b095` (`LICENSE` only, zero inherited solver code). Uses pure 2-way `DAG_NODE_BRANCH` + shared `DAG_NODE_ZERO` (`0`) + merged `DAG_NODE_ONE(w)` (`1`) nodes, upward seam `1`-merging (`dag_seam_join`), `(node, prime, phase)` memoization, local binary zipper navigation, and unmarked-multiplier DAG promises (`\Theta(n \log\log n)` time, `\Theta(n / \log\log n)` clones/space).
- **`stage2-upper-branch`**: Stage 2 upper-path traversal shortening built on top of `stage1-pure-dag` and verified against the exact same 6-check Eager-Oracle and fault-injection suite. Compresses upper DAG branches into word-scale `B(n) = 2^{D(n)} = \Theta(\log n)` outgoing jump edges (`DagJumpDesc`) with `O(1)` arithmetic child selection and exit-only canonical binary reconstruction, flattening `Ops/n` to `O(n)`.

## Build & Verification Targets

```bash
make sanitize   # Strict C17 (-Wall -Wextra -Werror -Wpedantic -Wconversion -Wshadow) + ASan & UBSan
make test       # Release (-O3) run of all 6 Eager-Oracle & fault-injection suites
make bench      # Honest elementary-operation & wall-clock scaling benchmark (up to n = 25,000,000)
```
