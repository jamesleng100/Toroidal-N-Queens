import ToroidalQueens.PointwiseDefs

/-!
# A quantitative product estimate in one block

The arithmetic mean of the moduli detects the entire squared distance
to the constant modulus when the block has unit energy.
-/

noncomputable section
open Finset

namespace ToroidalQueens.Pointwise

variable {n : ℕ} [NeZero n]

def mass (f : ZMod n → ℂ) : ℝ := (Real.sqrt (n:ℝ))⁻¹ * ∑ x, ‖f x‖

def distFlat (f : ZMod n → ℂ) : ℝ := ∑ x, (‖f x‖ - (Real.sqrt (n:ℝ))⁻¹)^2

theorem distFlat_nonneg (f : ZMod n → ℂ) : 0 ≤ distFlat f :=
  sum_nonneg (fun _ _ => sq_nonneg _)

theorem mass_unit (f : ZMod n → ℂ) (hf : energy f = 1) :
    mass f = 1 - distFlat f / 2 := by
  have hn : (n:ℝ) ≠ 0 := by exact_mod_cast NeZero.ne n
  have ht : (n:ℝ) * (Real.sqrt (n:ℝ))⁻¹ ^ 2 = 1 := by
    rw [inv_pow, Real.sq_sqrt (Nat.cast_nonneg n), mul_inv_cancel₀ hn]
  have he : distFlat f = energy f - 2 * mass f + (n:ℝ) * (Real.sqrt (n:ℝ))⁻¹ ^ 2 := by
    simp only [distFlat, energy, mass, sub_sq, sum_add_distrib, sum_sub_distrib,
      ← sum_mul, ← mul_sum, sum_const, card_univ, ZMod.card, nsmul_eq_mul]
    ring
  linarith only [he, ht, hf]

theorem mass_le {γ : ℝ} (hγ : 0 ≤ γ) {f : ZMod n → ℂ} (hf : energy f ≤ γ^2) :
    mass f ≤ γ := by
  have hn : (n:ℝ) ≠ 0 := by exact_mod_cast NeZero.ne n
  have h : (∑ x, ‖f x‖)^2 ≤ (n:ℝ) * energy f := by
    simpa only [one_mul, one_pow, sum_const, card_univ, ZMod.card,
      nsmul_eq_mul, mul_one, energy] using
      sum_mul_sq_le_sq_mul_sq univ (fun _ => (1:ℝ)) (fun x => ‖f x‖)
  apply (sq_le_sq₀ (a := mass f) (by unfold mass; positivity) hγ).mp
  rw [mass, mul_pow, inv_pow, Real.sq_sqrt (Nat.cast_nonneg n)]
  have he := mul_le_mul_of_nonneg_left h (by positivity : 0 ≤ (n:ℝ)⁻¹)
  rw [← mul_assoc, inv_mul_cancel₀ hn, one_mul] at he
  exact he.trans hf

theorem mass_diff {γ : ℝ} (hγ : 0 ≤ γ) {f g : ZMod n → ℂ}
    (hf : energy (fun x => f x - g x) ≤ γ^2) : mass f ≤ mass g + γ := by
  calc
    _ ≤ mass g + mass (fun x => f x - g x) := by
      simp only [mass, ← mul_add, ← sum_add_distrib]
      apply mul_le_mul_of_nonneg_left _ (by positivity)
      refine sum_le_sum fun x _ => ?_
      simpa only [show g x + (f x - g x) = f x by abel] using
        norm_add_le (g x) (f x - g x)
    _ ≤ _ := add_le_add le_rfl (mass_le hγ hf)

theorem prod_mass_le (f : ZMod n → ℂ) :
    (∏ x, Real.sqrt (n:ℝ) * ‖f x‖) ≤ Real.exp ((mass f - 1) * n) := by
  have hs : 0 < Real.sqrt (n:ℝ) :=
    Real.sqrt_pos.mpr (by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne n))
  have he : (Real.sqrt (n:ℝ))⁻¹ * n = Real.sqrt (n:ℝ) := by
    calc
      _ = (Real.sqrt (n:ℝ))⁻¹ * Real.sqrt (n:ℝ)^2 := by
        rw [Real.sq_sqrt (Nat.cast_nonneg n)]
      _ = _ := by rw [sq, ← mul_assoc, inv_mul_cancel₀ hs.ne', one_mul]
  calc
    _ ≤ ∏ x, Real.exp (Real.sqrt (n:ℝ) * ‖f x‖ - 1) :=
      prod_le_prod (fun _ _ => by positivity) fun x _ =>
        (sub_add_cancel _ (1:ℝ)).symm.le.trans (Real.add_one_le_exp _)
    _ = _ := by
      rw [← Real.exp_sum, sum_sub_distrib, ← mul_sum, sum_const, card_univ,
        ZMod.card, nsmul_eq_mul, mass]
      congr 1
      linear_combination -(∑ x, ‖f x‖) * he

end ToroidalQueens.Pointwise
