import ToroidalQueens.PointwiseBinomial

/-!
# Compatible parameters for both binomial tails

The choice δ = t⁵ and η = 10t² gives enough room to replace the
logarithmic loss by a simple reciprocal estimate.
-/

noncomputable section
open Finset

namespace ToroidalQueens.Pointwise

structure Window (δ η q : ℝ) : Prop where
  pos : 0 < δ
  small : δ ≤ 1
  near_pos : 0 < η
  near_small : η ≤ 1/10
  neg : q ≤ 0
  tilt : Real.exp q = δ
  cubic : 8 * η^3 ≤ δ/8
  quadratic : -q * δ + 6 * δ ≤ η^2/2

theorem windows : ∃ d : ℝ, 0 < d ∧ ∀ δ : ℝ, 0 < δ → δ ≤ d →
    ∃ η q : ℝ, Window δ η q := by
  refine ⟨(1/100000)^5, by positivity, ?_⟩
  intro δ hδ hs
  let t := Real.exp (Real.log δ / 5)
  have ht : 0 < t := Real.exp_pos _
  have htδ : t^5 = δ := by
    unfold t
    rw [← Real.exp_nat_mul, show (↑(5 : ℕ) : ℝ) * (Real.log δ / 5) = Real.log δ by
      push_cast; ring, Real.exp_log hδ]
  have ht' : t ≤ 1/100000 :=
    le_of_pow_le_pow_left₀ (by decide : (5:ℕ) ≠ 0) (by positivity) (htδ.le.trans hs)
  have hl : δ ≤ 1 := hs.trans (by norm_num)
  refine ⟨10 * t^2, Real.log δ, hδ, hl, by positivity, ?_, Real.log_nonpos hδ.le hl,
    Real.exp_log hδ, ?_, ?_⟩
  · linarith only [pow_le_pow_left₀ ht.le ht' 2]
  · rw [← htδ]
    linarith only [mul_le_mul_of_nonneg_right ht' (pow_nonneg ht.le 5),
      pow_nonneg ht.le 5]
  · have h : -Real.log t ≤ t⁻¹ := by
      rw [← Real.log_inv]
      exact (Real.log_le_sub_one_of_pos (inv_pos.mpr ht)).trans (sub_le_self _ zero_le_one)
    have he : -Real.log t * t^5 ≤ t^4 := by
      exact (mul_le_mul_of_nonneg_right h (pow_nonneg ht.le 5)).trans_eq
        (show t⁻¹ * t^5 = t^4 by field_simp; ring)
    rw [← htδ, Real.log_pow]
    push_cast
    linarith only [he, mul_le_mul_of_nonneg_right ht' (pow_nonneg ht.le 4),
      pow_nonneg ht.le 4]

theorem part_exp_le {n : ℕ} {a x : ℂ} {s : Finset ℕ} (hs : s ⊆ range (n+1))
    {V q δ L : ℝ} (hV : 0 ≤ V) (hq : ∀ j ∈ s, 0 ≤ q * ((j:ℝ) - δ * n))
    (h : Real.exp q * ‖x-a‖ + ‖a‖ ≤ (1 + L + q * δ) * V) :
    ‖part n a x s‖ ≤ V^n * Real.exp (L * n) := by
  have ht : Real.exp q * ‖x-a‖ + ‖a‖ ≤ V * Real.exp (L + q*δ) := by
    rw [mul_comm V]
    exact h.trans (mul_le_mul_of_nonneg_right
      ((show 1 + L + q*δ = L + q*δ + 1 by ring).le.trans (Real.add_one_le_exp _)) hV)
  calc
    _ ≤ _ := part_le a x hs q δ hq
    _ ≤ (V * Real.exp (L + q*δ))^n * Real.exp (-q * δ * n) :=
      mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (by positivity) ht n) (Real.exp_pos _).le
    _ = _ := by
      rw [mul_pow, ← Real.exp_nat_mul, mul_assoc, ← Real.exp_add]
      congr 2
      ring

end ToroidalQueens.Pointwise
