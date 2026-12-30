import ToroidalQueens.PointwiseDefs

/-! # A subexponential family of tests for the trilinear contractions -/

noncomputable section
open Finset MvPolynomial ComplexConjugate

namespace ToroidalQueens

/-- All correlations are one-sided real inequalities.  The same net
controls the board tensor and every twisted constant term. -/
def PointwiseNet : Prop :=
  ∀ R ε : ℝ, 0 < R → 0 < ε → ∃ τ : ℝ, 0 < τ ∧
    ∀ rate : ℝ, 0 < rate → ∃ N : ℕ, ∀ (n : ℕ) [NeZero n], N ≤ n → n.Coprime 6 →
      ∃ S : Finset (Label (ZMod n) → ℂ), 0 ∈ S ∧
        (∀ s ∈ S, (∑ i, ‖s i‖^2) ≤ 1) ∧ (S.card : ℝ) ≤ Real.exp (rate * n) ∧
        ∀ y r : Label (ZMod n) → ℂ, (∑ i, ‖y i‖^2) ≤ R^2 → (∑ i, ‖r i‖^2) ≤ R^2 →
        (∀ s ∈ S, (∑ i, r i * conj (s i)).re ≤ τ) →
        ‖eval (y+r) (boardPolynomial ℂ (ZMod n)) - eval y (boardPolynomial ℂ (ZMod n))‖ ≤ ε ∧
        ∀ v : Parameters n,
          ‖eval (y+r) (twist (weights (phasesFromParameters v).val) (flat n)) -
           eval y (twist (weights (phasesFromParameters v).val) (flat n))‖ ≤ ε

end ToroidalQueens
