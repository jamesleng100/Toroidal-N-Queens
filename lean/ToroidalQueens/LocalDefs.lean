import ToroidalQueens.Reduction

/-!
# The local contribution

The cutoff is fixed as a small positive multiple of the order.  Only
relative convergence is required for the sharp asymptotic formula.
-/

noncomputable section

namespace ToroidalQueens

def LocalLimit : Prop :=
  ∃ d : ℝ, 0 < d ∧ ∀ δ : ℝ, 0 < δ → δ ≤ d → ∀ ε : ℝ, 0 < ε →
    ∃ N : ℕ, ∀ (n : ℕ) [NeZero n], N ≤ n → n.Coprime 6 →
      ‖functional (localPolynomial n ⌊δ * (n : ℝ)⌋₊) / (localScale n : ℂ) - 1‖ < ε

end ToroidalQueens
