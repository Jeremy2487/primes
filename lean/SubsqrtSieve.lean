import SubsqrtSieve.XorTranspose
import SubsqrtSieve.SubwordScalarMul
import SubsqrtSieve.MairsonUniqueness
import SubsqrtSieve.ComplexityAlgebra
import SubsqrtSieve.ExecutableSieve

/-!
# Formal Verification of the Sub-Sqrt-Log Word-RAM Prime Sieve (`findprime`)

This Lean 4 package (`SubsqrtSieve`, zero `sorry` axioms, zero external dependencies
beyond Lean 4 Core `Init`) formally verifies the mathematical specification and core
subword/algebraic invariants of `findprime`:

1. `SubsqrtSieve.XorTranspose`: Exact bit-level swap, invariance, and full two-sided
   involutivity (`.1` and `.2`) of the 3-XOR masked subword transpose butterfly
   (`fp_xor_transpose_block`), plus 64-bit 4x4 lane-transpose kernel certificates.
2. `SubsqrtSieve.SubwordScalarMul`: Carry-free parallel subword affine evaluation
   `(pack_lo[c] * p) + base_off * lane_ones[cnt]`, exact lane-unpacking recovery,
   and the octave lane non-overflow bound `dr * p + base < 2^(j + 8)`.
3. `SubsqrtSieve.MairsonUniqueness`: Universal existence of canonical least-prime-factor
   factorization, Stage 4 soundness (no prime is ever cleared), Mairson UFD uniqueness,
   pairwise stage disjointness, and the **universal unbounded correctness theorem**
   `four_stage_sieve_exact` for every `x >= 2` and every stage cutoff `W0 <= Y`.
4. `SubsqrtSieve.ComplexityAlgebra`: Exact algebraic proofs of the squaring-band
   geometric series bound (`< 2 * (n / Y0)` space) and the Stage 2 / Stage 4 AM-GM
   cutoff balance at `J_* = sqrt(log_2 n)`.
5. `SubsqrtSieve.ExecutableSieve`: Executable functional 4-stage sieve certified
   against an independent trial-division oracle inside Lean's kernel.

Note: These proofs formally verify the mathematical algorithm, its unbounded
correctness, and its core subword/algebraic invariants—they do not perform C17
compiler/AST refinement or formalize the analytic Prime Number Theorem / Mertens' theorem.
-/
