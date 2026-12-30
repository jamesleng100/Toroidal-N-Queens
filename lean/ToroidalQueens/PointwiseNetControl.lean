import ToroidalQueens.PointwiseNetDerivative

/-! # From correlation tests to small multilinear increments -/

noncomputable section
open Finset

namespace ToroidalQueens.PNet

variable {I : Type} [Fintype I] {m : ℕ} {R L α τ : ℝ}

private theorem image_le {f g : I → ℂ} (hf : E f ≤ 1)
    (hα : 0 ≤ α) (hα' : α ≤ 1) (he : E (g-f) ≤ α^2) : E g ≤ 4 := by
  have h := E_add_le (g-f) f
  rw [sub_add_cancel] at h
  linarith only [h,hf,he,pow_le_pow_left₀ hα hα' 2]

private theorem norm_tri_le (D : Design I) {r a b c : I → ℂ}
    (ha : E a ≤ 1) (hb : E b ≤ 1) (hc : E c ≤ 1)
    (hR : 0 ≤ R) (hr : E r ≤ R^2) (hα : 0 ≤ α) (hα' : α ≤ 1)
    (hm : 0 < (m:ℝ)) (hn : (m:ℝ) ≤ Fintype.card I)
    (he : 320 * (66 * (Fintype.card I:ℝ) / m)^2 / m ≤ α^2)
    (ht : ∀ w : Triple I m, E (D.image w) ≤ 4 →
      ‖∑ i, r i * D.image w i‖ ≤ 4*τ) :
    ‖D.form r a b c‖ ≤ 4*τ + R*α := by
  obtain ⟨w,hw⟩ := D.approx ha hb hc hm hn
  have hw' := hw.trans he
  have hv := ht w (image_le (D.tri_unit ha hb hc) hα hα' hw')
  have h : ‖∑ i, r i * (D.image w - D.tri a b c) i‖ ≤ R*α := by
    apply (sq_le_sq₀ (norm_nonneg _) (mul_nonneg hR hα)).mp
    rw [mul_pow]
    exact (eval_le _ _).trans (mul_le_mul hr hw' (E_nn _) (sq_nonneg _))
  simp only [Pi.sub_apply, mul_sub, sum_sub_distrib] at h
  rw [D.form_tri]
  have h' := (norm_sub_le _ _).trans (add_le_add hv h)
  rw [sub_sub_cancel] at h'
  exact h'

private theorem normalized_E {a : I → ℂ} (hL : 0 < L) (ha : E a ≤ L^2) :
    E ((L:ℂ)⁻¹ • a) ≤ 1 := by
  rw [E_scale, norm_inv, Complex.norm_of_nonneg hL.le, inv_pow]
  exact (mul_le_mul_of_nonneg_left ha (by positivity : 0 ≤ (L^2)⁻¹)).trans_eq
    (inv_mul_cancel₀ (pow_ne_zero 2 hL.ne'))

theorem norm_form_le (D : Design I) {r a b c : I → ℂ}
    (hL : 0 < L) (ha : E a ≤ L^2) (hb : E b ≤ L^2) (hc : E c ≤ L^2)
    (hR : 0 ≤ R) (hr : E r ≤ R^2) (hα : 0 ≤ α) (hα' : α ≤ 1)
    (hm : 0 < (m:ℝ)) (hn : (m:ℝ) ≤ Fintype.card I)
    (he : 320 * (66 * (Fintype.card I:ℝ) / m)^2 / m ≤ α^2)
    (ht : ∀ w : Triple I m, E (D.image w) ≤ 4 →
      ‖∑ i, r i * D.image w i‖ ≤ 4*τ) :
    ‖D.form r a b c‖ ≤ (4*τ + R*α) * L^3 := by
  have hz : (L:ℂ) ≠ 0 := by exact_mod_cast hL.ne'
  have h : D.form r a b c =
      D.form r ((L:ℂ)⁻¹ • a) ((L:ℂ)⁻¹ • b) ((L:ℂ)⁻¹ • c) * (L:ℂ)^3 := by
    rw [Design.form, Design.form, sum_mul]
    refine sum_congr rfl fun p _ => ?_
    simp only [Pi.smul_apply, smul_eq_mul]
    calc
      _ = r (D.x p) * a (D.y p) * b (D.z p) * c (D.t p) *
          ((L:ℂ)⁻¹ * (L:ℂ))^3 := by rw [inv_mul_cancel₀ hz, one_pow, mul_one]
      _ = _ := by ring
  rw [h, norm_mul, norm_pow, Complex.norm_of_nonneg hL.le]
  exact mul_le_mul_of_nonneg_right
    (norm_tri_le D (normalized_E hL ha) (normalized_E hL hb) (normalized_E hL hc)
      hR hr hα hα' hm hn he ht) (pow_nonneg hL.le _)

end ToroidalQueens.PNet
