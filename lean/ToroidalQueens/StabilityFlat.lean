import ToroidalQueens.StabilityBoard

/-! # Replacing normalized blocks by unit phases -/

noncomputable section
open Finset ComplexConjugate MvPolynomial
open ToroidalQueens.Local (Cell)

namespace ToroidalQueens.Stability

variable {n : ℕ} [NeZero n]

/-- On zero coordinates any phase suffices. -/
lemma scale_to_phase {f v : ZMod n → ℂ} (hv : Uni v)
    (h : ∀ x, v x * (‖f x‖ : ℂ) = f x) :
    err (scale f) v = ∑ x, (‖f x‖ - (Real.sqrt (n : ℝ))⁻¹)^2 := by
  let g (x : ZMod n) := v x * (Real.sqrt (n : ℝ) : ℂ)⁻¹
  have hs : scale g = v := by
    funext x
    unfold scale g
    rw [mul_left_comm, mul_inv_cancel₀ root_ne, mul_one]
  rw [← hs, err_scale, energy]
  apply sum_congr rfl
  intro x _
  have he : f x - g x = v x * (↑(‖f x‖ - (Real.sqrt (n : ℝ))⁻¹) : ℂ) := by
    unfold g
    rw [Complex.ofReal_sub, Complex.ofReal_inv, mul_sub, h]
  rw [he, norm_mul, hv x, one_mul, ← Complex.normSq_eq_norm_sq, Complex.normSq_ofReal, sq]

def normalized (z : Label (ZMod n) → ℂ) (d : Fin 4) := scale (fun x => z (d,x))

lemma flat_phases {z : Label (ZMod n) → ℂ} {κ : ℝ} (hf : IsFlat κ z) :
    ∃ V : Inputs n, (∀ i, Uni (V i)) ∧ ∀ i, err (normalized z i) (V i) ≤ κ := by
  choose V hv he using fun (i : Fin 4) (x : ZMod n) =>
    Complex.exists_norm_mul_eq_self (z (i,x))
  refine ⟨V,hv,fun i => ?_⟩
  exact (scale_to_phase (f := fun x => z (i,x)) (hv i) (he i)).trans_le (hf i).le

lemma normalized_unit {z : Label (ZMod n) → ℂ} (hu : UnitBlocks z) (i : Fin 4) :
    av (fun x => ‖normalized z i x‖^2) = 1 := (scale_energy _).trans (hu i)

lemma normalized_mean (z : Label (ZMod n) → ℂ) :
    av (fun p => axes (normalized z) p * diag (normalized z) p) =
      eval z (boardPolynomial ℂ (ZMod n)) := by
  let a (p : Cell n) := z (0,p.1) * z (1,p.2) * z (2,p.1+p.2) * z (3,p.1-p.2)
  have hs : (Real.sqrt (n : ℝ) : ℂ)^4 = (n : ℂ)^2 := by
    rw [show 4 = 2*2 by decide, pow_mul, root_sq]
  have h (p : Cell n) :
      axes (normalized z) p * diag (normalized z) p = (n : ℂ)^2 * a p := by
    rw [← hs]
    simp only [axes, diag, pair, normalized, scale, diagonals, a]
    ring
  have hn := pow_ne_zero 2 (cast_ne (n := n))
  simp only [av, h, ← mul_sum, Local.cell_card, Nat.cast_pow, mul_div_cancel_left₀ _ hn]
  rw [Fintype.sum_prod_type]
  simp only [boardPolynomial, cellMonomial, map_sum, map_mul, eval_X, a]

private lemma transfer_alignment {U V : Inputs n} (hc : n.Coprime 2)
    (hU : ∀ i, av (fun x => ‖U i x‖^2) = 1) (hV : ∀ i, Uni (V i))
    {κ : ℝ} (hnear : 1-κ ≤ ‖av (fun p => axes U p * diag U p)‖)
    (he : ∀ i, err (U i) (V i) ≤ κ) :
    ∃ c : ℂ, ‖c‖ = 1 ∧ err (cell V) (fun _ => c) ≤ 32*κ := by
  have hx : av (fun p => ‖axes U p‖^2) = 1 := by
    rw [axes, pair_energy, hU 0, hU 1, one_mul]
  have hy : av (fun p => ‖diag U p‖^2) = 1 := by
    have h := av_bij (diagonals_bijective hc) (fun p => ‖pair (U 2) (U 3) p‖^2)
    rw [pair_energy, hU 2, hU 3, one_mul] at h
    exact h
  obtain ⟨c,hc',ha⟩ := aligned hx hy
  have h₁ : err (axes V) (axes U) ≤ 4*κ := by
    rw [err_symm]
    unfold axes
    have h := pair_err (f' := V 0) (g := U 1) (hU 0) (hV 1).av_sq
    linarith only [h, he 0, he 1]
  have h₂ : err (diag U) (diag V) ≤ 4*κ := by
    rw [diag_err hc]
    have h := pair_err (f' := V 2) (g := U 3) (hU 2) (hV 3).av_sq
    linarith only [h, he 2, he 3]
  have h₃ : err (axes U) (fun p => c * conj (diag V p)) ≤ 12*κ := by
    apply le_trans (err_tri _ (fun p => c * conj (diag U p)) _)
    rw [err_mul_left (uni_const hc'), err_conj]
    linarith only [ha,hnear,h₂]
  have h₄ : err (axes V) (fun p => c * conj (diag V p)) ≤ 32*κ := by
    apply le_trans (err_tri _ (axes U) _)
    linarith only [h₁,h₃]
  have hmul (p : Cell n) : c * conj (diag V p) * diag V p = c := by
    rw [mul_assoc, cj_mul (diag_uni hV p), mul_one]
  rw [← err_mul_right (diag_uni hV)] at h₄
  simp only [hmul] at h₄
  rw [cell_eq]
  exact ⟨c,hc',h₄⟩

lemma phases_of_near_extremizer (hc : n.Coprime 2) {z : Label (ZMod n) → ℂ}
    (hu : UnitBlocks z) {κ : ℝ}
    (ht : 1-κ ≤ ‖eval z (boardPolynomial ℂ (ZMod n))‖) (hf : IsFlat κ z) :
    ∃ V : Inputs n, (∀ i, Uni (V i)) ∧ (∀ i, err (normalized z i) (V i) ≤ κ) ∧
      ∃ c : ℂ, ‖c‖ = 1 ∧ err (cell V) (fun _ => c) ≤ 32*κ := by
  obtain ⟨V,hV,he⟩ := flat_phases hf
  rw [← normalized_mean] at ht
  exact ⟨V,hV,he,transfer_alignment hc (normalized_unit hu) hV ht he⟩

end ToroidalQueens.Stability
