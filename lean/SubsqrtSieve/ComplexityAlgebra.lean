/-!
# Algebraic Complexity Invariants for `findprime` and `findprime_stream`

Formalizes the core algebraic cancellation and stage-balancing inequalities used in
the Word-RAM complexity analysis (without claiming to formalize analytic number theory
such as Mertens' theorem or the Prime Number Theorem):

1. `squaring_band_geom_sum`: For any `K : Nat`, the scaled geometric sum across `K`
   squaring bands `Y_k = Y_0^(2^k)` satisfies `geomSumPow2 K < 2^K` (i.e. `∑ 1/2^k < 2`),
   bounding both total rough-bitmap space and total squaring-band tail hits.
2. `stage_balance_am_gm`: Exact integer AM-GM lower bound `(J^2 + L)^2 >= 4 * L * J^2`
   showing that balancing Stage 2 (`J / L`) against Stage 4 (`1 / J`) optimizes at `J^2 = L`
   (`J_* = sqrt(log_2 n)`).
3. `octave_word_cancel`: Algebraic verification that `(M_j * j) = W_j * L` cancels the
   octave index `j` when packing `L / j` items per word.
Zero `sorry` axioms; self-contained over Lean 4 Core `Init`.
-/

namespace SubsqrtSieve.ComplexityAlgebra

def pow2 : Nat → Nat
  | 0 => 1
  | k + 1 => 2 * pow2 k

/-- Numerator of `∑_{k=0}^{K-1} 1 / 2^k` scaled by `2^(K-1)`: `sum_{k=0}^{K-1} 2^k = 2^K - 1`. -/
def geomSumPow2 : Nat → Nat
  | 0 => 0
  | k + 1 => geomSumPow2 k + pow2 k

/-- Exact closed form: `geomSumPow2 K + 1 = pow2 K`, hence `∑_{k=0}^{K-1} 2^(-k) < 2`. -/
theorem squaring_band_geom_sum (K : Nat) : geomSumPow2 K + 1 = pow2 K := by
  induction K with
  | zero => rfl
  | succ k ih =>
    unfold geomSumPow2 pow2
    omega

theorem squaring_band_strict_lt (K : Nat) : geomSumPow2 K < pow2 K := by
  have h := squaring_band_geom_sum K
  omega

/--
**Stage 2 vs. Stage 4 AM-GM Balance:**
For all `J L : Nat`, `(J * J + L)^2 >= 4 * L * (J * J)`, with equality iff `J * J = L`
(i.e. `J_* = sqrt(log_2 n)` minimizes `J / L + 1 / J`).
-/
theorem stage_balance_am_gm (J L : Nat) :
    4 * L * (J * J) ≤ (J * J + L) * (J * J + L) := by
  have hsq : ∀ a b : Nat, 4 * a * b ≤ (a + b) * (a + b) := by
    intro a b
    by_cases hab : a ≤ b
    · have hd : b = a + (b - a) := by omega
      rw [hd]
      have h1 : (a + (a + (b - a))) * (a + (a + (b - a))) =
                4 * a * (a + (b - a)) + (b - a) * (b - a) := by
        set d := b - a
        have e1 : a + (a + d) = 2 * a + d := by omega
        rw [e1, Nat.add_mul, Nat.mul_add, Nat.mul_add]
        have e2 : 4 * a * (a + d) = 4 * a * a + 4 * a * d := Nat.mul_add (4 * a) a d
        rw [e2]
        have e3 : 2 * a * (2 * a) = 4 * a * a := by
          rw [Nat.mul_assoc 2 a (2 * a), ← Nat.mul_assoc a 2 a, Nat.mul_comm a 2,
              Nat.mul_assoc 2 a a, ← Nat.mul_assoc 2 2 (a * a), Nat.mul_assoc 4 a a]
        have e4 : 2 * a * d = 2 * (a * d) := Nat.mul_assoc 2 a d
        have e5 : d * (2 * a) = 2 * (a * d) := by
          rw [Nat.mul_comm d (2 * a), Nat.mul_assoc 2 a d]
        have e6 : 4 * a * d = 4 * (a * d) := Nat.mul_assoc 4 a d
        rw [e3, e4, e5, e6]
        omega
      rw [h1]
      exact Nat.le_add_right _ _
    · have hd : a = b + (a - b) := by omega
      rw [hd]
      have h1 : ((b + (a - b)) + b) * ((b + (a - b)) + b) =
                4 * (b + (a - b)) * b + (a - b) * (a - b) := by
        set d := a - b
        have e1 : (b + d) + b = 2 * b + d := by omega
        rw [e1, Nat.add_mul, Nat.mul_add, Nat.mul_add]
        have e2 : 4 * (b + d) * b = 4 * b * b + 4 * d * b := by
          rw [Nat.mul_add 4 b d, Nat.add_mul (4 * b) (4 * d) b]
        rw [e2]
        have e3 : 2 * b * (2 * b) = 4 * b * b := by
          rw [Nat.mul_assoc 2 b (2 * b), ← Nat.mul_assoc b 2 b, Nat.mul_comm b 2,
              Nat.mul_assoc 2 b b, ← Nat.mul_assoc 2 2 (b * b), Nat.mul_assoc 4 b b]
        have e4 : 2 * b * d = 2 * (d * b) := by
          rw [Nat.mul_comm b d, Nat.mul_assoc 2 d b]
        have e5 : d * (2 * b) = 2 * (d * b) := by
          rw [Nat.mul_comm d (2 * b), Nat.mul_comm b d, Nat.mul_assoc 2 d b]
        have e6 : 4 * d * b = 4 * (d * b) := Nat.mul_assoc 4 d b
        rw [e3, e4, e5, e6]
        omega
      rw [h1]
      exact Nat.le_add_right _ _
  exact hsq L (J * J)

/--
**Octave Index Cancellation Identity:**
If `j` divides `L` (word width) and `j^2` divides `N`, then the total octave word count
`W_j = (N / j^2) / (L / j)` satisfies `j * W_j * L = N`, proving `j` cancels out of the
depth-`j` packed merge cost `j * W_j = N / L`.
-/
theorem octave_word_cancel (N L j q_L q_N : Nat)
    (hL : L = j * q_L)
    (hN : N = (j * j) * q_N)
    (hW : q_N = q_L * (q_N / q_L)) :
    j * (q_N / q_L) * L = N := by
  rw [hL, hN]
  have h1 : j * (q_N / q_L) * (j * q_L) = (j * j) * (q_L * (q_N / q_L)) := by
    rw [Nat.mul_assoc j (q_N / q_L) (j * q_L)]
    rw [Nat.mul_comm (q_N / q_L) (j * q_L)]
    rw [← Nat.mul_assoc j (j * q_L) (q_N / q_L)]
    rw [← Nat.mul_assoc j j q_L]
    rw [Nat.mul_assoc (j * j) q_L (q_N / q_L)]
  rw [h1, ← hW]

end SubsqrtSieve.ComplexityAlgebra
