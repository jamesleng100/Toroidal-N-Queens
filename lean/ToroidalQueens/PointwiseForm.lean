import ToroidalQueens.PointwiseOverlap

/-!
# Cubic cancellation for the board tensor

With the first two slots centered, the last two slots need only one
additional centered factor. With just one of the first two slots centered,
both remaining slots must be centered. This leaves four error terms.
-/

noncomputable section
open Finset MvPolynomial

namespace ToroidalQueens.Pointwise

variable {n : ℕ} [NeZero n]

def form (f g h k : ZMod n → ℂ) : ℂ :=
  ∑ x, ∑ y, f x * g y * h (x+y) * k (x-y)

theorem form_le (hc : n.Coprime 2) (f g h k : ZMod n → ℂ)
    {a b c d : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc' : 0 ≤ c) (hd : 0 ≤ d)
    (hf : energy f ≤ a^2) (hg : energy g ≤ b^2)
    (hh : energy h ≤ c^2) (hk : energy k ≤ d^2) :
    ‖form f g h k‖ ≤ a*b*c*d := by
  let z (i : Label (ZMod n)) := ![f,g,h,k] i.1 i.2
  have he : B z = form f g h k := by
    simp only [B, boardPolynomial, cellMonomial, map_sum, map_mul, eval_X] <;> rfl
  apply (sq_le_sq₀ (norm_nonneg _) (mul_nonneg (mul_nonneg (mul_nonneg ha hb) hc') hd)).mp
  rw [← he]
  have ht : ‖B z‖^2 ≤ energy f * energy g * (energy h * energy k) := tensor_bound hc z
  calc
    _ ≤ energy f * energy g * (energy h * energy k) := ht
    _ ≤ a^2 * b^2 * (c^2 * d^2) :=
      mul_le_mul (mul_le_mul hf hg (energy_nonneg _) (sq_nonneg _))
        (mul_le_mul hh hk (energy_nonneg _) (sq_nonneg _))
        (mul_nonneg (energy_nonneg _) (energy_nonneg _)) (by positivity)
    _ = _ := by ring

theorem form_block (z : Label (ZMod n) → ℂ) (v : Parameters n) :
    form (block z v 0) (block z v 1) (block z v 2) (block z v 3) = B z := by
  simp only [form, B, boardPolynomial, cellMonomial, map_sum, map_mul, eval_X]
  refine sum_congr rfl fun x _ => sum_congr rfl fun y _ => ?_
  let w := weights (phasesFromParameters v).val
  have he : w (0,x) * w (1,y) * w (2,x+y) * w (3,x-y) = 1 :=
    weights_compatible (phasesFromParameters v).property x y
  calc
    _ = (w (0,x) * w (1,y) * w (2,x+y) * w (3,x-y)) *
        (z (0,x) * z (1,y) * z (2,x+y) * z (3,x-y)) := by unfold block w; ring
    _ = _ := by rw [he, one_mul]

private theorem constant_form (hc : n.Coprime 2) (f g h k : ZMod n → ℂ) :
    form (constantPart f) (constantPart g) h k =
      ((n : ℂ)^2)⁻¹ * ((∑ x, f x) * (∑ x, g x) * (∑ x, h x) * (∑ x, k x)) := by
  have hn : (n : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne n
  calc
    _ = ∑ p : ZMod n × ZMod n,
        avg f * avg g * h (diagonals p).1 * k (diagonals p).2 := by
      simp only [Fintype.sum_prod_type, form, constantPart, diagonals]
    _ = ∑ p : ZMod n × ZMod n, avg f * avg g * h p.1 * k p.2 :=
      (diagonals_bijective hc).sum_comp (fun p => avg f * avg g * h p.1 * k p.2)
    _ = _ := by
      rw [Fintype.sum_prod_type]
      simp only [← mul_sum, ← sum_mul, avg]
      field_simp <;> ring

private theorem form_vanish (f g h k : ZMod n → ℂ) :
    form (centered f) (centered g) (constantPart h) (constantPart k) = 0 ∧
    form (centered f) (constantPart g) (centered h) (constantPart k) = 0 ∧
    form (centered f) (constantPart g) (constantPart h) k = 0 ∧
    form (constantPart f) (centered g) (centered h) (constantPart k) = 0 ∧
    form (constantPart f) (centered g) (constantPart h) k = 0 := by
  have hp (x : ZMod n) : ∑ y, centered h (x+y) = 0 :=
    ((Equiv.addLeft x).bijective.sum_comp (centered h)).trans (centered_sum h)
  have hm (x : ZMod n) : ∑ y, k (x-y) = ∑ t, k t :=
    (Equiv.subLeft x).bijective.sum_comp k
  have hp' (y : ZMod n) : ∑ x, centered h (x+y) = 0 :=
    ((Equiv.addRight y).bijective.sum_comp (centered h)).trans (centered_sum h)
  have hm' (y : ZMod n) : ∑ x, k (x-y) = ∑ t, k t :=
    (Equiv.subRight y).bijective.sum_comp k
  unfold form constantPart
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · simp only [← sum_mul, ← mul_sum, centered_sum, mul_zero, zero_mul, sum_const_zero]
  · simp only [← sum_mul, ← mul_sum, hp, mul_zero, zero_mul, sum_const_zero]
  · simp only [← mul_sum, hm, ← sum_mul, centered_sum, zero_mul]
  · rw [sum_comm]
    simp only [← sum_mul, ← mul_sum, hp', mul_zero, zero_mul, sum_const_zero]
  · rw [sum_comm]
    simp only [← mul_sum, hm', ← sum_mul, centered_sum, mul_zero, zero_mul]

/-- Exact splitting into four terms with at least three centered slots. -/
theorem form_split (f g h k : ZMod n → ℂ) :
    form f g h k - form (constantPart f) (constantPart g) h k =
      form (centered f) (centered g) (centered h) k +
      form (centered f) (centered g) (constantPart h) (centered k) +
      form (centered f) (constantPart g) (centered h) (centered k) +
      form (constantPart f) (centered g) (centered h) (centered k) := by
  obtain ⟨h₀, h₁, h₂, h₃, h₄⟩ := form_vanish f g h k
  have he : form f g h k =
      form (centered f) (centered g) (centered h) k +
      form (centered f) (centered g) (constantPart h) (centered k) +
      form (centered f) (constantPart g) (centered h) (centered k) +
      form (constantPart f) (centered g) (centered h) (centered k) +
      form (centered f) (centered g) (constantPart h) (constantPart k) +
      form (centered f) (constantPart g) (centered h) (constantPart k) +
      form (centered f) (constantPart g) (constantPart h) k +
      form (constantPart f) (centered g) (centered h) (constantPart k) +
      form (constantPart f) (centered g) (constantPart h) k +
      form (constantPart f) (constantPart g) h k := by
    simp only [form, ← sum_add_distrib]
    refine sum_congr rfl fun x _ => sum_congr rfl fun y _ => ?_
    unfold centered constantPart
    ring
  rw [he, h₀, h₁, h₂, h₃, h₄]
  abel

theorem B_sub_A (hc : n.Coprime 2) (z : Label (ZMod n) → ℂ) (v : Parameters n) :
    B z - A z v =
      form (block z v 0) (block z v 1) (block z v 2) (block z v 3) -
      form (constantPart (block z v 0)) (constantPart (block z v 1))
        (block z v 2) (block z v 3) := by
  rw [form_block, constant_form hc]
  simp only [A, twist, flat, map_mul, map_prod, map_sum, bind₁_C_right,
    bind₁_X_right, eval_C, eval_X, Fin.prod_univ_four, block]

end ToroidalQueens.Pointwise
