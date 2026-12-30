import ToroidalQueens.StabilityCompatibility
import ToroidalQueens.StabilityFlat
import ToroidalQueens.StabilityInverse
import ToroidalQueens.StabilitySeparation

/-!
# Uniform stability of flat near-extremizers

All hypotheses are per block and use counting measure. The proof passes
to probability measure for the difference and Fourier arguments. It gives
an explicit estimate, uniform in every odd order.
-/

noncomputable section
open MvPolynomial ComplexConjugate

namespace ToroidalQueens

open Stability

variable {n : ℕ} [NeZero n]

/-- Quantitative rigidity. No lower bound on prime factors beyond oddness
is needed for the analytic estimate. -/
theorem stability_bound (hc : n.Coprime 2) {κ : ℝ} (hk : κ ≤ 1/1000000)
    {z : Label (ZMod n) → ℂ} (hu : UnitBlocks z)
    (ht : 1-κ ≤ ‖eval z (boardPolynomial ℂ (ZMod n))‖) (hf : IsFlat κ z) :
    ∃ v : Parameters n, ∀ i, 1 - 8194*κ ≤ ‖overlap v z i‖^2 := by
  obtain ⟨V,hV,he,u,hu',he'⟩ := phases_of_near_extremizer hc hu ht hf
  have hs : 64*(32*κ) < 1/20 := by linarith only [hk]
  choose q r c hcu herr using fun i =>
    quadratic_inverse hc (hV i) hs (third_differences hc hV hu' he' i)
  have hh : ∀ i, err (V i) (model q r c i) ≤ 2*(64*(32*κ)) := herr
  have hcell := cell_err hc hV (model_uni q r hcu) hh
  have hclose : err (cell (model q r c)) (fun _ => u) < 1/2 := by
    apply lt_of_le_of_lt (err_tri _ (cell V) _)
    rw [err_symm _ (cell V)]
    linarith only [hcell,he',hk]
  obtain ⟨v,hv⟩ := compatible_model hc q r (total_zero q r hcu hu' hclose)
  refine ⟨v, fun i => ?_⟩
  let w (x : ZMod n) := weights (phasesFromParameters v).val (i,x)
  have hw : Uni w := by
    intro x
    simp only [w, weights, ZMod.stdAddChar_apply, Circle.norm_coe]
  have hh' : err (normalized z i) (fun x => c i * conj (w x)) ≤ 8194*κ := by
    unfold w
    simp only [hv]
    apply le_trans (err_tri _ (V i) _)
    linarith only [he i, herr i]
  exact (sub_le_sub_left hh' 1).trans (weighted_lower hw (hu i) (hcu i))

/-- Qualitative version with a common threshold for the two hypotheses. -/
theorem stable (η : ℝ) (hη : 0 < η) :
    ∃ κ : ℝ, 0 < κ ∧ ∀ (n : ℕ) [NeZero n], n.Coprime 6 →
      ∀ z : Label (ZMod n) → ℂ, UnitBlocks z →
        1-κ ≤ ‖eval z (boardPolynomial ℂ (ZMod n))‖ → IsFlat κ z →
        ∃ v, IsNear η v z := by
  let κ := min (1/1000000 : ℝ) (η^2/10000)
  have hκ : 0 < κ := by unfold κ; positivity
  refine ⟨κ,hκ,?_⟩
  intro n _ hc z hu ht hf
  have hk : κ ≤ 1/1000000 := min_le_left _ _
  have hη' : κ ≤ η^2/10000 := min_le_right _ _
  obtain ⟨v,hv⟩ := stability_bound (coprime_two hc) hk hu ht hf
  exact ⟨v, fun i => by linarith only [hv i, hκ, hη']⟩

end ToroidalQueens
