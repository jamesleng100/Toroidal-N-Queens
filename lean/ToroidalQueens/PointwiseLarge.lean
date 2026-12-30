import ToroidalQueens.PointwiseOverlap
import ToroidalQueens.PointwiseProduct

/-! # Uniform large-radius estimate for the residual polynomial -/

noncomputable section
open Finset MvPolynomial

namespace ToroidalQueens

variable {n : ℕ} [NeZero n]

namespace Pointwise

theorem phase_sub_le {K C : ℝ} (hK : 0 ≤ K) (hC : 0 ≤ C) {x : ℂ}
    (hx : ‖x‖ * K ≤ C) {s : Finset (Parameters n)} {f : Parameters n → ℂ}
    (hf : ∀ v ∈ s, ‖f v‖ * K ≤ C) :
    ‖x - ∑ v ∈ s, f v‖ * K ≤ (1 + (n:ℝ)^3) * C := by
  have hc : (s.card : ℝ) ≤ (n:ℝ)^3 := by
    have hn : Fintype.card (Parameters n) = n^3 := by
      simp only [Parameters, Fintype.card_prod, ZMod.card]
      ring
    exact_mod_cast s.card_le_univ.trans_eq hn
  calc
    _ ≤ (‖x‖ + ∑ v ∈ s, ‖f v‖) * K :=
      mul_le_mul_of_nonneg_right
        ((norm_sub_le _ _).trans (add_le_add le_rfl (norm_sum_le s f))) hK
    _ = ‖x‖ * K + ∑ v ∈ s, ‖f v‖ * K := by rw [add_mul, sum_mul]
    _ ≤ C + ∑ _v ∈ s, C := add_le_add hx (sum_le_sum hf)
    _ = C + (s.card : ℝ) * C := by rw [sum_const, nsmul_eq_mul]
    _ ≤ C + (n:ℝ)^3 * C := add_le_add le_rfl (mul_le_mul_of_nonneg_right hc hC)
    _ = _ := by ring

theorem energy_prod_le (z : Label (ZMod n) → ℂ) :
    (∏ d : Fin 4, energy (fun x => z (d,x))) ≤ (∑ i, ‖z i‖^2)^4 := by
  have h (d : Fin 4) : energy (fun x => z (d,x)) ≤ ∑ i, ‖z i‖^2 := by
    rw [Fintype.sum_prod_type]
    exact single_le_sum (f := fun j => ∑ x, ‖z (j,x)‖^2)
      (fun j _ => sum_nonneg fun x _ => sq_nonneg _) (mem_univ d)
  calc
    _ ≤ ∏ _ : Fin 4, (∑ i, ‖z i‖^2) :=
      prod_le_prod (fun _ _ => energy_nonneg _) (fun d _ => h d)
    _ = _ := by rw [prod_const, card_univ, Fintype.card_fin]

end Pointwise

open Pointwise

/-- This bound holds for every cutoff and every odd order. -/
theorem residual_le (hc : n.Coprime 2) (m : ℕ) (z : Label (ZMod n) → ℂ) :
    ‖eval z (residual (localPolynomial n m))‖ ≤
      (1 + (n:ℝ)^3) * (3 * (∑ i, ‖z i‖^2)^2)^n := by
  let T := (∑ i, ‖z i‖^2)^2
  have ht : 0 ≤ T := sq_nonneg _
  have aux (x : ℂ) (hx : ‖x‖^2 ≤ ∏ d : Fin 4, energy (fun t => z (d,t))) : ‖x‖ ≤ T := by
    apply (sq_le_sq₀ (norm_nonneg x) ht).mp
    exact (hx.trans (energy_prod_le z)).trans_eq (show _ = T^2 by unfold T; ring)
  have hb := aux _ (B_sq_le hc z)
  have ha (v) := aux _ (A_sq_le z v)
  rw [eval_residual, ← mul_one ‖_‖]
  refine phase_sub_le zero_le_one (by positivity) ?_ ?_
  · rw [mul_one, norm_pow]
    exact pow_le_pow_left₀ (norm_nonneg _) (show ‖B z‖ ≤ 3*T by linarith) _
  · intro v _
    rw [mul_one]
    have h := part_le (A z v) (B z)
      (show initial n m ⊆ range (n+1) from inter_subset_left) 0 0
      (fun _ _ => by simp)
    simp only [Real.exp_zero, one_mul, neg_zero, zero_mul, mul_one] at h
    apply h.trans
    exact pow_le_pow_left₀ (by positivity)
      (show ‖B z-A z v‖ + ‖A z v‖ ≤ 3*T by linarith [norm_sub_le (B z) (A z v), ha v]) _

end ToroidalQueens
