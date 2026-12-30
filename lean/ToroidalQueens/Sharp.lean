import ToroidalQueens.Admissible
import ToroidalQueens.HeatLocalization
import ToroidalQueens.LocalLimit
import ToroidalQueens.Pointwise
import ToroidalQueens.PointwiseNet

/-! # The sharp relative asymptotic for labelled toroidal boards -/

noncomputable section
open Filter Topology Asymptotics
namespace ToroidalQueens

theorem localization : Localization :=
  localization_of_pointwise pointwise pointwise_net

/-- The same threshold works for primes and all admissible composites. -/
theorem sharp_asymptotic : RelativeAsymptotic :=
  relative_of_limits localization local_limit

theorem ratio_tendsto :
    Tendsto (fun n => boardCount n / mainTerm n) admissible (𝓝 1) :=
  ratio_tendsto_of_relative sharp_asymptotic

theorem asymptotic_equivalent :
    boardCount ~[admissible] mainTerm :=
  equivalent_of_relative sharp_asymptotic

/-- The complete formula with the scale expanded. -/
theorem toroidal_n_queens :
    ∀ ε : ℝ, 0 < ε → ∃ N : ℕ, ∀ (n : ℕ) [NeZero n], N ≤ n → n.Coprime 6 →
      |(T n : ℝ) / (Real.exp (-(3:ℝ)/2) * (n:ℝ)^3 * (n.factorial:ℝ)^3 /
        (n:ℝ)^(2*n)) - 1| < ε :=
  sharp_asymptotic

end ToroidalQueens
