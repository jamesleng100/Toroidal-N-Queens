import ToroidalQueens.PointwiseDefs

/-! # Product bound outside the localization region -/

noncomputable section
open Finset

namespace ToroidalQueens

variable {n : ℕ} [NeZero n]

/-- A crude estimate in terms of the total squared norm on all four blocks. -/
theorem prod_sqrt_norm_le (z : Label (ZMod n) → ℂ) :
    (∏ i, Real.sqrt (n:ℝ) * ‖z i‖) ≤ (∑ i, ‖z i‖^2)^(2*n) := by
  let T := ∑ i, ‖z i‖^2
  have hT : 0 ≤ T := by unfold T; positivity
  by_cases hp : 0 < T
  · have hc : Fintype.card (Label (ZMod n)) = 4*n := by
      simp [Label, Fintype.card_prod, ZMod.card]
    let f (i : Label (ZMod n)) := (n:ℝ) * ‖z i‖^2 / T - 1
    have hf (i : Label (ZMod n)) :
        (Real.sqrt (n:ℝ) * ‖z i‖)^2 ≤ Real.exp (f i) * T := by
      rw [mul_pow, Real.sq_sqrt (by positivity), ← div_le_iff₀ hp]
      exact (sub_add_cancel ((n:ℝ) * ‖z i‖^2 / T) 1).symm.le.trans (Real.add_one_le_exp _)
    have he : Real.exp (∑ i, f i) ≤ 1 := by
      rw [Real.exp_le_one_iff]
      unfold f
      rw [sum_sub_distrib, ← sum_div, ← mul_sum, mul_div_cancel_right₀ _ hp.ne',
        sum_const, card_univ, hc, nsmul_eq_mul]
      push_cast
      linarith [Nat.cast_nonneg (α := ℝ) n]
    apply (sq_le_sq₀ (a := ∏ i, Real.sqrt (n:ℝ) * ‖z i‖)
      (b := T^(2*n)) (by positivity) (by positivity)).mp
    rw [← prod_pow]
    calc
      _ ≤ ∏ i, (Real.exp (f i) * T) :=
        prod_le_prod (fun i _ => sq_nonneg _) (fun i _ => hf i)
      _ = Real.exp (∑ i, f i) * T^(4*n) := by
        rw [prod_mul_distrib, ← Real.exp_sum, prod_const, card_univ, hc]
      _ ≤ T^(4*n) := mul_le_of_le_one_left (by positivity) he
      _ = (T^(2*n))^2 := by rw [← pow_mul]; ring_nf
  · have h : T = 0 := le_antisymm (le_of_not_gt hp) hT
    have hi : ‖z (0,0)‖^2 ≤ T :=
      single_le_sum (f := fun i => ‖z i‖^2) (fun i _ => sq_nonneg _) (mem_univ _)
    have hz : ‖z (0,0)‖ = 0 := by nlinarith
    rw [prod_eq_zero (f := fun i => Real.sqrt (n:ℝ) * ‖z i‖)
      (mem_univ (0,0)) (by simp only [hz, mul_zero])]
    positivity

end ToroidalQueens
