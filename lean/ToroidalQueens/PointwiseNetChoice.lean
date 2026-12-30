import ToroidalQueens.PointwiseNetAtom

/-!
# One deterministic sampling step

A supporting affine functional gives the usual second-moment estimate
without invoking probability spaces. The zero atom handles the unused mass.
-/

noncomputable section
open Finset

namespace ToroidalQueens.PNet

variable {I J : Type} [Fintype I] [Fintype J]

private theorem scalar_step {A t s d C X U : ℝ} (hA : 0 < A) (ht : t * A ≤ 8)
    (hd : t / A ≤ d) (hs : 0 ≤ s) (hs' : s ≤ t) (hC : C ≤ 0) (hU : 0 ≤ U)
    (h : C ≤ A^2 * U + 2 * (A * X)) :
    C * d ≤ 8 * U + 2 * (s * X) := by
  calc
    _ ≤ C * (s / A) := mul_le_mul_of_nonpos_left
      ((div_le_div_of_nonneg_right hs' hA.le).trans hd) hC
    _ ≤ (A^2 * U + 2 * (A * X)) * (s / A) :=
      mul_le_mul_of_nonneg_right h (div_nonneg hs hA.le)
    _ = (s*A) * U + 2 * (s * X) := by field_simp; ring
    _ ≤ _ := add_le_add (mul_le_mul_of_nonneg_right
      ((mul_le_mul_of_nonneg_right hs' hA.le).trans ht) hU) le_rfl

private theorem coordinate_step (M : I → J → ℂ) (a : I → ℂ) (r : J → ℂ)
    (hn : 0 < (Fintype.card I:ℝ)) (ha : E a ≤ 1) {C : ℝ} (hC : C ≤ 0)
    (h : ∀ l : Letter I, C ≤ E (act M (atom l)) + 2 * dot (act M (atom l)) r)
    (i : I) : C * ((‖a i‖^2 + (Fintype.card I:ℝ)⁻¹) / 4) ≤
      16 * E (M i) + 2 * dot (a i • M i) r := by
  have hi : ‖a i‖ ≤ 1 := by nlinarith only [(E_coord a i).trans ha]
  obtain ⟨k,hA,ht,hd⟩ := amp_bounds hn (norm_nonneg _) hi
  let A := amp (Fintype.card I) k.val
  have hb (b : Axis) : C ≤ A^2 * E (M i) + 2 * (A * dot (axis b • M i) r) := by
    have he := h (some (i,k,b))
    rw [act_atom, E_scale, E_scale, axis_norm, one_pow, one_mul,
      Complex.norm_of_nonneg hA.le, dot_scale] at he
    exact he
  obtain ⟨b,c,he⟩ := two_axes (a i) (M i)
  rw [he, dot_add, dot_scale, dot_scale]
  linarith only [scalar_step hA ht hd (abs_nonneg _) (Complex.abs_re_le_norm (a i))
      hC (E_nn _) (hb b),
    scalar_step hA ht hd (abs_nonneg _) (Complex.abs_im_le_norm (a i))
      hC (E_nn _) (hb c)]

/-- At each step one letter raises the squared error by at most sixteen
times the squared Hilbert–Schmidt norm of the matrix. -/
theorem choose_atom (M : I → J → ℂ) (a : I → ℂ) (r : J → ℂ)
    (hn : 0 < (Fintype.card I:ℝ)) (ha : E a ≤ 1) :
    ∃ l : Letter I, E (r - act M a + act M (atom l)) ≤ E r + 16 * HS M := by
  by_contra! h
  let u := act M a
  let b := r - u
  let C := E r + 16 * HS M - E b
  have hC : C < 0 := by
    have h0 := h none
    simp only [atom, act_zero, add_zero] at h0
    exact sub_neg.mpr h0
  have hl (l : Letter I) : C ≤ E (act M (atom l)) + 2 * dot (act M (atom l)) b := by
    have he : E r + 16 * HS M < E (b + act M (atom l)) := h l
    rw [E_add] at he
    unfold C
    linarith only [he]
  have hs := sum_le_sum (s := univ)
    (fun i _ => coordinate_step M a b hn ha hC.le hl i)
  rw [← mul_sum, ← sum_div, sum_add_distrib, sum_const, card_univ, nsmul_eq_mul,
    mul_inv_cancel₀ hn.ne', sum_add_distrib, ← mul_sum, ← mul_sum, ← dot_act] at hs
  change C * ((E a + 1)/4) ≤ 16 * HS M + 2 * dot u b at hs
  have he : E r = E b + E u + 2 * dot u b := by
    rw [← E_add]
    exact congrArg E (sub_add_cancel _ _).symm
  have hc : C < C * ((E a + 1)/4) := by
    have hr : (E a + 1)/4 < 1 := by linarith only [ha]
    simpa only [mul_one] using mul_lt_mul_of_neg_left hr hC
  have hz : C = E r + 16 * HS M - E b := rfl
  linarith only [he, hs, hc, hz, E_nn u]

end ToroidalQueens.PNet
