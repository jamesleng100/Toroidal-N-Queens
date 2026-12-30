import ToroidalQueens.Reduction
import ToroidalQueens.Tensor

/-!
# Pointwise localization

The error terms are measured before taking the nth power. The two inputs z
and W can vary independently about y subject to the bounds below.
-/

noncomputable section
open Finset MvPolynomial

namespace ToroidalQueens

/-- Exponential savings with a common cutoff for all points of the contour. -/
def PointwiseEstimate : Prop :=
  ∃ d : ℝ, 0 < d ∧ ∀ δ : ℝ, 0 < δ → δ ≤ d →
    ∃ b : ℝ, 0 < b ∧ ∃ γ : ℝ, 0 < γ ∧ ∃ N : ℕ, ∀ (n : ℕ) [NeZero n],
      N ≤ n → n.Coprime 6 → ∀ z W y : Label (ZMod n) → ℂ,
      (∀ i, energy (fun x => W (i,x) - y (i,x)) ≤ γ^2) →
      ‖eval z (boardPolynomial ℂ (ZMod n)) - eval y (boardPolynomial ℂ (ZMod n))‖ ≤ γ^5 →
      (∀ v : Parameters n,
        ‖eval z (twist (weights (phasesFromParameters v).val) (flat n)) -
         eval y (twist (weights (phasesFromParameters v).val) (flat n))‖ ≤ γ^5) →
      ‖eval z (residual (localPolynomial n ⌊δ * (n:ℝ)⌋₊))‖ *
        (∏ i, Real.sqrt (n:ℝ) * ‖W i‖) * Real.exp (-(n:ℝ) * (∑ i, ‖y i‖^2)) ≤
        Real.exp (-(4+b) * (n:ℝ))

end ToroidalQueens
