import ToroidalQueens.HeatInitial

/-! # The three regions of the initial comparison -/

noncomputable section
open Finset MvPolynomial

namespace ToroidalQueens.Heat

variable {C γ τ : ℝ} {D : Radius C γ}
variable {n : ℕ} [NeZero n] {S : Finset (Positions n → ℂ)}

theorem compare_power {F t B W x : ℝ} (n : ℕ) (hW : 0 ≤ W)
    (hx : x ≤ W^n) (h : W * Real.exp F ≤ Real.exp t) (hb : t*n ≤ B) :
    x * Real.exp (-B) ≤ Real.exp (-F*n) := by
  have hv : W ≤ Real.exp (t-F) := by
    rw [Real.exp_sub, le_div_iff₀ (Real.exp_pos _)]
    exact h
  calc
    _ ≤ (Real.exp (t-F))^n * Real.exp (-B) :=
      mul_le_mul_of_nonneg_right (hx.trans (pow_le_pow_left₀ hW hv n)) (Real.exp_pos _).le
    _ ≤ _ := by rw [exp_power_nat, ← Real.exp_add, Real.exp_le_exp]; linarith

theorem compare_near {F t B x : ℝ} (n : ℕ)
    (h : x * Real.exp (-(n:ℝ)*t) ≤ Real.exp (-(F+C)*n))
    (hb : n*t - C*n ≤ B) : x * Real.exp (-B) ≤ Real.exp (-F*n) := by
  calc
    _ = x * Real.exp (-(n:ℝ)*t) * Real.exp (n*t-B) := by
      rw [mul_assoc, ← Real.exp_add]
      congr 2
      ring
    _ ≤ Real.exp (-(F+C)*n) * Real.exp (n*t-B) :=
      mul_le_mul_of_nonneg_right h (Real.exp_pos _).le
    _ ≤ _ := by rw [← Real.exp_add, Real.exp_le_exp]; linarith

namespace Smooth
variable (J : Smooth D τ)

theorem guard_bound (hS : 0 ∈ S) (y r : Positions n → ℂ) :
    D.β * (energy y + energy r) * (n:ℝ) ≤ (J.settings n).guard S 0 y r := by
  have hn : (0:ℝ) ≤ n := Nat.cast_nonneg n
  have hb : D.β * n ≤ (n:ℝ) / (1+J.σ) := by
    rw [le_div_iff₀ (by linarith [J.hσ] : 0 < 1+J.σ)]
    have h : D.β * (1+J.σ) ≤ 1 := by
      linarith [D.floor, mul_le_mul_of_nonneg_left J.upper D.hβ.le]
    linarith [mul_le_mul_of_nonneg_right h hn]
  simp only [Params.guard, settings, Params.rate, sub_zero, mul_zero, zero_add]
  linarith [mul_le_mul_of_nonneg_right hb (energy_nn y),
    mul_nonneg J.hA.le (log_nn hS (J.L*n) r)]

theorem guard_net {s : Positions n → ℂ} (hs : s ∈ S) (y r : Positions n → ℂ)
    (h : τ ≤ innerR r s) :
    J.A*J.L*τ*(n:ℝ) ≤ (J.settings n).guard S 0 y r := by
  have hl := log_lower hs (J.L*n) r
  have hh := mul_le_mul_of_nonneg_left h (mul_nonneg J.hL.le (Nat.cast_nonneg n))
  have hle := mul_le_mul_of_nonneg_left (hh.trans hl) J.hA.le
  have hr : 0 ≤ (n:ℝ)/(1+J.σ) :=
    div_nonneg (Nat.cast_nonneg _) (by linarith [J.hσ])
  simp only [Params.guard, settings, Params.rate, sub_zero, mul_zero, zero_add]
  linarith [mul_nonneg hr (energy_nn y),
    mul_nonneg (mul_nonneg D.hβ.le (Nat.cast_nonneg n)) (energy_nn r)]

theorem guard_near (hS : 0 ∈ S) (y r : Positions n → ℂ) (hy : energy y ≤ D.R^2) :
    (n:ℝ)*energy y - C*n ≤ (J.settings n).guard S 0 y r := by
  have hl : J.σ * energy y ≤ C :=
    (mul_le_mul_of_nonneg_left hy J.hσ.le).trans J.accuracy
  have hs : 0 < 1+J.σ := by linarith [J.hσ]
  have hb : (n:ℝ)*(1-J.σ) ≤ (n:ℝ)/(1+J.σ) := by
    rw [le_div_iff₀ hs]
    linarith [mul_nonneg (Nat.cast_nonneg n : (0:ℝ) ≤ n) (sq_nonneg J.σ)]
  simp only [Params.guard, settings, Params.rate, sub_zero, mul_zero, zero_add]
  linarith [mul_nonneg J.hA.le (log_nn hS (J.L*n) r),
    mul_nonneg (mul_nonneg D.hβ.le (Nat.cast_nonneg n)) (energy_nn r),
    mul_le_mul_of_nonneg_right hb (energy_nn y),
    mul_le_mul_of_nonneg_right hl (Nat.cast_nonneg n : (0:ℝ) ≤ n)]

end Smooth
end ToroidalQueens.Heat
