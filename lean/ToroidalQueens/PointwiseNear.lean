import ToroidalQueens.PointwiseForm

/-! # Bounds at unit inputs in and out of a phase neighborhood -/

noncomputable section
open Finset

namespace ToroidalQueens.Pointwise

variable {n : ℕ} [NeZero n] {z : Label (ZMod n) → ℂ}

theorem B_unit (hc : n.Coprime 2) (hu : UnitBlocks z) : ‖B z‖ ≤ 1 := by
  have h := B_sq_le hc z
  unfold UnitBlocks at hu
  simp only [hu, prod_const_one] at h
  nlinarith

theorem A_unit (hu : UnitBlocks z) (v : Parameters n) : ‖A z v‖ ≤ 1 := by
  have h := A_sq_le z v
  unfold UnitBlocks at hu
  simp only [hu, prod_const_one] at h
  nlinarith

/-- A missed block directly supplies a quadratic loss in the flat term. -/
theorem A_far {η : ℝ} {v : Parameters n} (hu : UnitBlocks z) (hv : ¬ IsNear η v z) :
    ‖A z v‖ ≤ 1 - η^2/2 := by
  unfold IsNear at hv
  push_neg at hv
  obtain ⟨d, hd⟩ := hv
  rw [A_eq, norm_prod, ← prod_erase_mul _ (fun i => ‖overlap v z i‖) (mem_univ d)]
  have he : (∏ i ∈ univ.erase d, ‖overlap v z i‖) ≤ 1 := by
    apply Finset.prod_le_one (fun _ _ => norm_nonneg _)
    intro i _
    have hi := (overlap_le z v i).trans_eq (hu i)
    nlinarith
  exact (mul_le_of_le_one_left (norm_nonneg _) he).trans
    (show ‖overlap v z d‖ ≤ 1 - η^2/2 by nlinarith [sq_nonneg (‖overlap v z d‖ - 1)])

/-- Cubic loss in the difference, uniformly over all phases and all odd orders. -/
theorem B_sub_A_near (hc : n.Coprime 2) {η : ℝ} (hη : 0 ≤ η) {v : Parameters n}
    (hu : UnitBlocks z) (hv : IsNear η v z) :
    ‖B z - A z v‖ ≤ 4 * η^3 := by
  have h₀ (i : Fin 4) : energy (block z v i) ≤ 1^2 := by
    rw [block_energy, hu i, one_pow]
  have h₁ (i : Fin 4) : energy (constantPart (block z v i)) ≤ 1^2 := by
    rw [← overlap_sq, one_pow]
    exact (overlap_le z v i).trans_eq (hu i)
  have h₂ (i : Fin 4) : energy (centered (block z v i)) ≤ η^2 := by
    have he := energy_split (block z v i)
    rw [block_energy, hu i, ← overlap_sq] at he
    linarith only [he, hv i]
  have H₀ := form_le hc _ _ _ _ hη hη hη zero_le_one (h₂ 0) (h₂ 1) (h₂ 2) (h₀ 3)
  have H₁ := form_le hc _ _ _ _ hη hη zero_le_one hη (h₂ 0) (h₂ 1) (h₁ 2) (h₂ 3)
  have H₂ := form_le hc _ _ _ _ hη zero_le_one hη hη (h₂ 0) (h₁ 1) (h₂ 2) (h₂ 3)
  have H₃ := form_le hc _ _ _ _ zero_le_one hη hη hη (h₁ 0) (h₂ 1) (h₂ 2) (h₂ 3)
  have add {x y : ℂ} {a b : ℝ} (hx : ‖x‖ ≤ a) (hy : ‖y‖ ≤ b) :
      ‖x+y‖ ≤ a+b := (norm_add_le _ _).trans (add_le_add hx hy)
  rw [B_sub_A hc, form_split]
  exact (add (add (add H₀ H₁) H₂) H₃).trans_eq (by ring)

end ToroidalQueens.Pointwise
