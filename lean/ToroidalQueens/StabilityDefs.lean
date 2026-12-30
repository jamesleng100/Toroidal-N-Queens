import ToroidalQueens.Tensor
import ToroidalQueens.Twist

/-! # Neighborhoods of the quadratic phases

The sign convention for the overlap is the one used by `twist`: after
multiplication by the phase, the relevant direction is the constant vector.
-/

noncomputable section

namespace ToroidalQueens

variable {n : ℕ} [NeZero n]

/-- Complex overlap with the conjugate of the normalised phase in block `d`. -/
def overlap (v : Parameters n) (z : Label (ZMod n) → ℂ) (d : Fin 4) : ℂ :=
  (∑ x, weights (phasesFromParameters v).val (d,x) * z (d,x)) / Real.sqrt (n : ℝ)

/-- All four input blocks have Euclidean norm one. -/
def UnitBlocks (z : Label (ZMod n) → ℂ) : Prop :=
  ∀ d, energy (fun x => z (d,x)) = 1

/-- Every block has modulus close to constant in Euclidean norm. -/
def IsFlat (κ : ℝ) (z : Label (ZMod n) → ℂ) : Prop :=
  ∀ d, (∑ x, (‖z (d,x)‖ - (Real.sqrt (n : ℝ))⁻¹)^2) < κ

/-- Each block has a small squared projection error. -/
def IsNear (η : ℝ) (v : Parameters n) (z : Label (ZMod n) → ℂ) : Prop :=
  ∀ d, 1 - η^2 < ‖overlap v z d‖^2

end ToroidalQueens
