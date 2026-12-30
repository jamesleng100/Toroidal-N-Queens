import ToroidalQueens.PointwiseNetAverage

/-!
# Simultaneous control of the input and its image

Append a scaled identity matrix with the same Hilbert–Schmidt budget
as the given matrix, then apply the averaging lemma once.
-/

noncomputable section
open Finset
open scoped Classical

namespace ToroidalQueens.PNet

variable {I J : Type} [Fintype I] [Fintype J] {m : ℕ}

private def augment (s : ℝ) (M : I → J → ℂ) (i : I) : I ⊕ J → ℂ :=
  Sum.elim (fun k => if i = k then (s:ℂ) else 0) (M i)

private theorem HS_augment (s : ℝ) (hs : 0 ≤ s) (M : I → J → ℂ) :
    HS (augment s M) = (Fintype.card I:ℝ) * s^2 + HS M := by
  have h (i : I) : E (augment s M i) = s^2 + E (M i) := by
    have he (k : I) : ‖if i = k then (s:ℂ) else 0‖^2 = if i = k then s^2 else 0 := by
      by_cases hk : i = k <;> simp [hk, Complex.norm_of_nonneg hs]
    rw [E, Fintype.sum_sum_type]
    simp [augment, he, E]
  simp only [HS, h, sum_add_distrib, sum_const, card_univ, nsmul_eq_mul]

private theorem err_augment (s : ℝ) (hs : 0 ≤ s) (M : I → J → ℂ) (a b : I → ℂ) :
    E (act (augment s M) a - act (augment s M) b) =
      s^2 * E (a-b) + E (act M a - act M b) := by
  have h (u : I → ℂ) (i : I) : act (augment s M) u (Sum.inl i) = (s:ℂ) * u i := by
    simp [act, augment, mul_ite, ite_mul, mul_comm]
  have h' (u : I → ℂ) (j : J) : act (augment s M) u (Sum.inr j) = act M u j := rfl
  rw [E, Fintype.sum_sum_type]
  simp only [Pi.sub_apply, h, h', ← mul_sub, norm_mul, Complex.norm_of_nonneg hs,
    mul_pow, ← mul_sum, E]

/-- An m-letter approximant for one input to a multilinear contraction. -/
theorem stage (M : I → J → ℂ) (a : I → ℂ) {H : ℝ} (hp : 0 < H)
    (hM : HS M ≤ H) (ha : E a ≤ 1) (hm : 0 < (m:ℝ)) (hn : (m:ℝ) ≤ Fintype.card I) :
    ∃ w : Word I m, E (decode w) ≤ 66 * (Fintype.card I:ℝ) / m ∧
      E (act M (decode w) - act M a) ≤ 32 * H / m := by
  let n := (Fintype.card I:ℝ)
  have hn' : 0 < n := hm.trans_le hn
  let s := Real.sqrt (H / n)
  have hs : 0 ≤ s := Real.sqrt_nonneg _
  have hs' : s^2 = H / n := Real.sq_sqrt (by positivity)
  obtain ⟨w,hw⟩ := sample (augment s M) a hn' ha hm
  rw [err_augment s hs, HS_augment s hs, hs', mul_div_cancel₀ _ hn'.ne'] at hw
  have h : H/n * E (decode w-a) + E (act M (decode w) - act M a) ≤ 32*H / m :=
    hw.trans (div_le_div_of_nonneg_right (by linarith only [hM]) hm.le)
  refine ⟨w, ?_, (le_add_of_nonneg_left
    (mul_nonneg (by positivity) (E_nn _))).trans h⟩
  have h₁ : H/n * E (decode w - a) ≤ 32 * H / m :=
    (le_add_of_nonneg_right (E_nn _)).trans h
  have h₂ : E (decode w-a) ≤ 32 * n / m := by
    apply le_of_mul_le_mul_left _ (by positivity : 0 < H/n)
    exact h₁.trans_eq (by field_simp <;> ring)
  have h₃ := E_add_le (decode w-a) a
  rw [sub_add_cancel] at h₃
  have h₄ : 1 ≤ n / m := (le_div_iff₀ hm).mpr (by rw [one_mul]; exact hn)
  change E (decode w) ≤ 66 * n / m
  rw [mul_div_assoc] at h₂ ⊢
  linarith only [h₂, h₃, h₄, ha]

end ToroidalQueens.PNet
