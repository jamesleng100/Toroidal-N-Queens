import ToroidalQueens.Sharp

/-! # The equivalent form on the exponential scale -/

noncomputable section
open Filter Topology Asymptotics

namespace ToroidalQueens

/-- The polynomial prefactor is n^(9/2), written without real powers. -/
def exponentialScale (n : ℕ) : ℝ :=
  Real.exp (-(3:ℝ)/2) * Real.sqrt (2 * Real.pi)^3 *
    (n:ℝ)^4 * Real.sqrt (n:ℝ) * ((n:ℝ)/Real.exp 3)^n

private theorem stirling_algebra {n : ℕ} (hn : n ≠ 0) :
    Real.exp (-(3:ℝ)/2) * (n:ℝ)^3 *
      (Real.sqrt (2 * (n:ℝ) * Real.pi) * ((n:ℝ)/Real.exp 1)^n)^3 /
        (n:ℝ)^(2*n) = exponentialScale n := by
  have hn' : (n:ℝ) ≠ 0 := by exact_mod_cast hn
  have he : Real.exp 3 = Real.exp 1 ^ 3 := by
    rw [← Real.exp_nat_mul]
    norm_num
  have hs : Real.sqrt (2 * (n:ℝ) * Real.pi) = Real.sqrt (2 * Real.pi) * Real.sqrt n := by
    rw [← Real.sqrt_mul (by positivity)]
    congr 1
    ring
  have hh : (((n:ℝ)/Real.exp 1)^n)^3 / (n:ℝ)^(2*n) = ((n:ℝ)/Real.exp 3)^n := by
    rw [← pow_mul, Nat.mul_comm n, pow_mul, pow_mul, ← div_pow, he]
    congr 1
    field_simp
    ring
  rw [exponentialScale, hs, mul_pow, mul_pow, ← hh, pow_succ (Real.sqrt (n:ℝ)) 2,
    Real.sq_sqrt (Nat.cast_nonneg _)]
  ring

theorem mainTerm_stirling : mainTerm ~[atTop] exponentialScale := by
  let a (n : ℕ) := Real.exp (-(3:ℝ)/2) * (n:ℝ)^3
  let b (n : ℕ) := (n:ℝ)^(2*n)
  have ha : a ~[atTop] a := IsEquivalent.refl
  have hb : b ~[atTop] b := IsEquivalent.refl
  have h := (ha.mul (Stirling.factorial_isEquivalent_stirling.pow 3)).div hb
  apply h.congr_right
  filter_upwards [eventually_ne_atTop 0] with n hn
  exact stirling_algebra hn

theorem exponential_asymptotic : boardCount ~[admissible] exponentialScale :=
  asymptotic_equivalent.trans (mainTerm_stirling.isLittleO.mono inf_le_left)

end ToroidalQueens
