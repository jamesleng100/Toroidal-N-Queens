import ToroidalQueens.PointwiseNetAtom

/-! # Turning complex evaluations into one-sided real correlation tests -/

noncomputable section
open Finset ComplexConjugate

namespace ToroidalQueens.PNet

variable {I : Type} [Fintype I]

def slot (u : Label I → ℂ) (d : Fin 4) : I → ℂ := fun x => u (d,x)

theorem E_slot_le (u : Label I → ℂ) (d : Fin 4) : E (slot u d) ≤ E u := by
  have h : E u = ∑ j, E (slot u j) := by simp only [E, slot, Fintype.sum_prod_type]
  rw [h]
  exact single_le_sum (f := fun j => E (slot u j)) (fun _ _ => E_nn _) (mem_univ d)

def embed (d : Fin 4) (f : I → ℂ) (i : Label I) : ℂ :=
  if i.1 = d then f i.2 else 0

theorem E_embed (d : Fin 4) (f : I → ℂ) : E (embed d f) = E f := by
  have h (j : Fin 4) : ∑ x, ‖embed d f (j,x)‖^2 = if j = d then E f else 0 := by
    by_cases hj : j = d <;> simp [hj,embed,E]
  rw [E, Fintype.sum_prod_type]
  simp [h]

theorem embed_eval (d : Fin 4) (f : I → ℂ) (u : Label I → ℂ) :
    (∑ i, u i * conj (embed d f i)) = ∑ x, slot u d x * conj (f x) := by
  have h (j : Fin 4) : (∑ x, u (j,x) * conj (embed d f (j,x))) =
      if j = d then ∑ x, slot u d x * conj (f x) else 0 := by
    by_cases hj : j = d <;> simp [hj,embed,slot]
  rw [Fintype.sum_prod_type]
  simp [h]

def clip (f : I → ℂ) : I → ℂ := if E f ≤ 4 then f else 0

def test (d : Fin 4) (b : Axis) (f : I → ℂ) :=
  embed d (fun x => conj (axis b * clip f x / 2))

theorem test_le (d : Fin 4) (b : Axis) (f : I → ℂ) : E (test d b f) ≤ 1 := by
  have h : E (clip f) ≤ 4 := by
    unfold clip
    split
    · assumption
    · rw [E_zero]; norm_num
  have he : E (test d b f) = E (clip f) / 2^2 := by
    rw [test, E_embed]
    simp only [E, Complex.norm_conj, norm_div, norm_mul, axis_norm, one_mul, Complex.norm_two,
      div_pow, ← sum_div]
  linarith only [he, h]

private theorem axis_le (z : ℂ) {τ : ℝ} (h : ∀ b, (axis b * z / 2).re ≤ τ) :
    ‖z‖ ≤ 4 * τ := by
  have ha := h (true,true)
  have hb := h (false,true)
  have hc := h (true,false)
  have hd := h (false,false)
  simp [axis, Complex.div_ofNat_re] at ha hb hc hd
  have hr : |z.re| ≤ 2*τ := abs_le.mpr ⟨by linarith, by linarith⟩
  have hi : |z.im| ≤ 2*τ := abs_le.mpr ⟨by linarith, by linarith⟩
  exact (Complex.norm_le_abs_re_add_abs_im z).trans (by linarith only [hr,hi])

theorem norm_test {τ : ℝ} (u : Label I → ℂ) (d : Fin 4) {f : I → ℂ}
    (hf : E f ≤ 4) (ht : ∀ b, (∑ i, u i * conj (test d b f i)).re ≤ τ) :
    ‖∑ x, slot u d x * f x‖ ≤ 4 * τ := by
  apply axis_le
  intro b
  have h := ht b
  rw [test, embed_eval] at h
  have he : (∑ x, slot u d x * conj (conj (axis b * clip f x / 2))) =
      axis b * (∑ x, slot u d x * f x) / 2 := by
    rw [mul_sum, sum_div]
    refine sum_congr rfl fun x _ => ?_
    simp only [clip, if_pos hf, starRingEnd_self_apply]
    ring
  rw [he] at h
  exact h

end ToroidalQueens.PNet
