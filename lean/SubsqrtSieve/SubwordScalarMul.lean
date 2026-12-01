/-!
# Carry-Free Parallel Subword Scalar Multiplication (`fp_subword_table_t`)

Formalizes Step 4(c) of Algorithm 1 in `src/findprime.c`:
  `coords_lo = (sub_tbl.pack_lo[byte_mask] * p) + base_off * sub_tbl.lane_ones[cnt_lo]`
Proves:
1. `subword_scalar_mul_exact`: one word multiplication + addition computes all lanes in parallel.
2. `octave_lane_no_overflow`: every octave coordinate satisfies `dr * p + base < 2^(j + 8)`.
3. `unpack_packLanes_head` & `unpack_packLanes_tail`: radix-`B` lane extraction recovers
   each individual coordinate exactly whenever every lane is `< B` (zero carry corruption).
Zero `sorry` axioms; self-contained over Lean 4 Core `Init`.
-/

namespace SubsqrtSieve.SubwordScalarMul

/-- Positional radix-`B` (`B = 2^beta_j`) packing of a list of lane values into one integer. -/
def packLanes (B : Nat) : List Nat → Nat
  | [] => 0
  | r :: rest => r + B * packLanes B rest

/-- Geometric lane-ones multiplier `sum_{l=0}^{t-1} B^l`. -/
def laneOnes (B : Nat) : Nat → Nat
  | 0 => 0
  | t + 1 => 1 + B * laneOnes B t

/-- Elementwise affine coordinate map `r ↦ r * p + base`. -/
def affineMapLanes (p base : Nat) : List Nat → List Nat
  | [] => []
  | r :: rest => (r * p + base) :: affineMapLanes p base rest

private theorem right_distrib_nat (a b c : Nat) : (a + b) * c = a * c + b * c :=
  Nat.add_mul a b c

private theorem left_distrib_nat (a b c : Nat) : a * (b + c) = a * b + a * c :=
  Nat.mul_add a b c

/-! ## 1. Main Parallel Subword Scalar-Affine Evaluation Theorem -/

theorem subword_scalar_mul_exact (B p base : Nat) (rs : List Nat) :
    packLanes B rs * p + base * laneOnes B rs.length =
    packLanes B (affineMapLanes p base rs) := by
  induction rs with
  | nil =>
    simp [packLanes, laneOnes, affineMapLanes]
  | cons r rest ih =>
    simp only [packLanes, laneOnes, affineMapLanes, List.length]
    rw [right_distrib_nat, left_distrib_nat, Nat.mul_one]
    rw [Nat.mul_assoc B (packLanes B rest) p]
    rw [← Nat.mul_assoc base B (laneOnes B rest.length)]
    rw [Nat.mul_comm base B, Nat.mul_assoc B base (laneOnes B rest.length)]
    have rearrange :
        (r * p + B * (packLanes B rest * p)) + (base + B * (base * laneOnes B rest.length)) =
        (r * p + base) + B * (packLanes B rest * p + base * laneOnes B rest.length) := by
      rw [left_distrib_nat B (packLanes B rest * p) (base * laneOnes B rest.length)]
      omega
    rw [rearrange, ih]

/-! ## 2. Exact Carry-Free Lane Unpacking Recovery -/

theorem unpack_packLanes_head (B r : Nat) (rest : List Nat) (hr : r < B) :
    (packLanes B (r :: rest)) % B = r := by
  unfold packLanes
  rw [Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hr]

theorem unpack_packLanes_tail (B r : Nat) (rest : List Nat) (hr : r < B) :
    (packLanes B (r :: rest)) / B = packLanes B rest := by
  unfold packLanes
  have hB : 0 < B := by omega
  rw [Nat.add_mul_div_left r (packLanes B rest) hB, Nat.div_eq_of_lt hr, Nat.zero_add]

/-! ## 3. Octave Lane Non-Overflow Guarantee (`beta_j = j + 8`) -/

def twoPow : Nat → Nat
  | 0 => 1
  | j + 1 => 2 * twoPow j

/--
In octave `G_j = [2^j, 2^(j+1))` with segment width `S_j = 64 * 2^j` and 8-bit chunk
offsets `dr <= 7`, every coordinate `dr * p + base` is strictly less than `256 * 2^j = 2^(j+8)`,
guaranteeing zero carry across `beta_j = j + 8`-bit subword lanes.
-/
theorem octave_lane_no_overflow (j dr p base : Nat)
    (hdr : dr ≤ 7)
    (hp  : p < 2 * twoPow j)
    (hb  : base < 64 * twoPow j) :
    dr * p + base < 256 * twoPow j := by
  have h1 : dr * p ≤ 7 * p := Nat.mul_le_mul_right p hdr
  have h2 : 7 * p ≤ 7 * (2 * twoPow j) := Nat.mul_le_mul_left 7 (Nat.le_of_lt hp)
  have h3 : dr * p ≤ 14 * twoPow j := by omega
  omega

end SubsqrtSieve.SubwordScalarMul
