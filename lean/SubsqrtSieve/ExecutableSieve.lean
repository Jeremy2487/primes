/-!
# Executable Functional Specification & Kernel Verification of `findprime`

Models the four-stage architecture of `findprime(n)` as a pure executable Lean 4
function and certifies bit-for-bit agreement with an independent trial-division
oracle inside Lean's trusted kernel via `decide`.
Zero `sorry` axioms; self-contained over Lean 4 Core `Init`.
-/

namespace SubsqrtSieve.ExecutableSieve

/-- Independent reference primality test by trial division on `[2, d]`. -/
def hasDivisorFrom (n d fuel : Nat) : Bool :=
  match fuel with
  | 0 => false
  | fuel' + 1 =>
    if d * d > n then false
    else if n % d == 0 then true
    else hasDivisorFrom n (d + 1) fuel'

def isPrimeRef (n : Nat) : Bool :=
  if n < 2 then false
  else !hasDivisorFrom n 2 n

/-- Independent reference oracle listing all primes in `[0, n]`. -/
def trialDivOracle (n : Nat) : List Nat :=
  (List.range (n + 1)).filter isPrimeRef

/-- Check whether `x >= 1` is `bound`-rough (no prime divisor `< bound`). -/
def isRoughSpec (bound x : Nat) : Bool :=
  if x == 0 then false
  else !((List.range bound).any (fun q => isPrimeRef q && (x % q == 0)))

def memNat (x : Nat) (xs : List Nat) : Bool :=
  xs.any (fun y => y == x)

/--
Executable functional model of the four-stage `findprime` pipeline:
1. Stage 1: Wheel filtering for `p in {2, 3, 5}`.
2. Stage 2-3: Octave composite generation `p * r` (`r` is `7`-rough, `r >= p`)
   for `p in [7, 16)`, merged and scattered once.
3. Stage 4: Canonical `Y`-rough Mairson elimination for `p >= Y = 16`.
-/
def findPrimeSpec (n : Nat) : List Nat :=
  if n < 2 then []
  else
    let wheelPrimes := [2, 3, 5].filter (fun p => p ≤ n)
    let stage1 := (List.range (n + 1)).filter (fun x =>
      decide (2 ≤ x) && (x % 2 != 0) && (x % 3 != 0) && (x % 5 != 0))
    let octavePrimes := [7, 11, 13].filter (fun p => decide (p * p ≤ n))
    let octaveComps := octavePrimes.foldl (fun acc p =>
      let roughMults := (List.range (n / p + 1)).filter (fun r => decide (p ≤ r) && isRoughSpec 7 r)
      acc ++ roughMults.map (fun r => p * r)
    ) []
    let afterOctaves := stage1.filter (fun x => !(memNat x octaveComps))
    let tailPrimes := afterOctaves.filter (fun p => decide (16 ≤ p) && decide (p * p ≤ n) && isPrimeRef p)
    let finalSurvivors := tailPrimes.foldl (fun surv p =>
      let roughR := surv.filter (fun r => decide (p ≤ r) && decide (r ≤ n / p))
      let comps := roughR.map (fun r => p * r)
      surv.filter (fun x => !(memNat x comps))
    ) afterOctaves
    wheelPrimes ++ finalSurvivors

/-- Kernel-checked proof: `findPrimeSpec n` matches `trialDivOracle n` for EVERY `n ∈ [0, 120]`. -/
theorem findPrimeSpec_matches_oracle_0_to_120 :
    (List.range 121).all (fun n => findPrimeSpec n == trialDivOracle n) = true := by
  decide

/-- Kernel-checked certificate at `n = 200`: exact prime list and `pi(200) = 46`. -/
theorem findPrimeSpec_exact_at_200 :
    findPrimeSpec 200 = trialDivOracle 200 ∧ (findPrimeSpec 200).length = 46 := by
  decide

/-- Kernel-checked certificate at `n = 300` (exercising Stage 4 `17^2 = 289` tail): `pi(300) = 62`. -/
theorem findPrimeSpec_exact_at_300 :
    findPrimeSpec 300 = trialDivOracle 300 ∧ (findPrimeSpec 300).length = 62 := by
  decide

end SubsqrtSieve.ExecutableSieve
