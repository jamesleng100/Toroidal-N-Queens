import Mathlib

/-!
# The multilinear identity for four centered inputs

The ten terms of degrees one and two vanish on summing over cells.
The remaining nonconstant terms have one or zero constant factors.
-/

noncomputable section
open Finset

namespace ToroidalQueens.Local

variable {R : Type} [CommRing R]

private theorem four_factors (Y M : Fin 4 → R) :
    (Y 0 + M 0) * (Y 1 + M 1) * (Y 2 + M 2) * (Y 3 + M 3) =
      (∏ d, M d) +
      (∑ t : Option (Fin 4), ∏ d, if t = some d then M d else Y d) +
      Y 0 * (M 1 * M 2 * M 3) + Y 1 * (M 0 * M 2 * M 3) +
      Y 2 * (M 0 * M 1 * M 3) + Y 3 * (M 0 * M 1 * M 2) +
      Y 0 * Y 1 * (M 2 * M 3) + Y 0 * Y 2 * (M 1 * M 3) +
      Y 0 * Y 3 * (M 1 * M 2) + Y 1 * Y 2 * (M 0 * M 3) +
      Y 1 * Y 3 * (M 0 * M 2) + Y 2 * Y 3 * (M 0 * M 1) := by
  simp (config := {decide := true}) only [Fintype.sum_option, Fin.sum_univ_four,
    Fin.prod_univ_four, if_true, if_false]
  ring

theorem centered_product_sum {A : Type} [Fintype A] (Y : A → Fin 4 → R) (M : Fin 4 → R)
    (hs : ∀ d, (∑ p, Y p d) = 0) (hp : ∀ d e, d ≠ e → (∑ p, Y p d * Y p e) = 0) :
    (∑ p, (Y p 0 + M 0) * (Y p 1 + M 1) * (Y p 2 + M 2) * (Y p 3 + M 3)) -
      (Fintype.card A : R) * (∏ d, M d) =
      ∑ p, ∑ t : Option (Fin 4), ∏ d, if t = some d then M d else Y p d := by
  simp only [four_factors, sum_add_distrib, ← sum_mul, hs,
    hp 0 1 (by decide), hp 0 2 (by decide), hp 0 3 (by decide),
    hp 1 2 (by decide), hp 1 3 (by decide), hp 2 3 (by decide),
    sum_const, card_univ, nsmul_eq_mul, zero_mul, add_zero, add_sub_cancel_left]

end ToroidalQueens.Local
