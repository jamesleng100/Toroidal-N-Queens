import ToroidalQueens.LocalGeometry

/-! # The common coarse envelope before binomial normalization -/

noncomputable section

namespace ToroidalQueens.Local

def base : ℝ := 4^4 * 220

def cap (m : ℕ) : ℝ := (base * m)^m

theorem cap_nonneg (m : ℕ) : 0 ≤ cap m := by unfold cap base; positivity

end ToroidalQueens.Local
