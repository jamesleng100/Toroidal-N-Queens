import ToroidalQueens.PointwiseNetBoard
import ToroidalQueens.PointwiseOverlap

/-! # Exact tests for the linear factors of the flat polynomial -/

noncomputable section
open Finset
open ToroidalQueens.Pointwise

namespace ToroidalQueens.PNet

variable {n : ℕ} [NeZero n]

def flatVector (v : Parameters n) (d : Fin 4) (x : ZMod n) :=
  weights (phasesFromParameters v).val (d,x) / (Real.sqrt (n:ℝ) : ℂ)

theorem E_flat (v : Parameters n) (d : Fin 4) : E (flatVector v d) = 1 := by
  have hn : (n:ℝ) ≠ 0 := by exact_mod_cast NeZero.ne n
  simp only [E, flatVector, weights, norm_div, ZMod.stdAddChar_apply, Circle.norm_coe,
    Complex.norm_of_nonneg (Real.sqrt_nonneg _), div_pow, one_pow,
    Real.sq_sqrt (Nat.cast_nonneg n), sum_const, card_univ, ZMod.card,
    nsmul_eq_mul, mul_div_cancel₀ _ hn]

theorem overlap_slot (v : Parameters n) (u : Label (ZMod n) → ℂ) (d : Fin 4) :
    overlap v u d = ∑ x, slot u d x * flatVector v d x := by
  rw [overlap, sum_div]
  refine sum_congr rfl fun x _ => ?_
  unfold flatVector slot
  ring

private theorem overlap_add (v : Parameters n) (y r : Label (ZMod n) → ℂ) (d : Fin 4) :
    overlap v (y+r) d = overlap v y d + overlap v r d := by
  simp only [overlap, Pi.add_apply, mul_add, sum_add_distrib, add_div]

private theorem A_inc (v : Parameters n) (y r : Label (ZMod n) → ℂ) :
    A (y+r) v - A y v =
      overlap v r 0 * overlap v (y+r) 1 * overlap v (y+r) 2 * overlap v (y+r) 3 +
      overlap v r 1 * overlap v (y+r) 2 * overlap v (y+r) 3 * overlap v y 0 +
      overlap v r 2 * overlap v (y+r) 3 * overlap v y 0 * overlap v y 1 +
      overlap v r 3 * overlap v y 0 * overlap v y 1 * overlap v y 2 := by
  simp only [A_eq, Fin.prod_univ_four, overlap_add]
  ring

private theorem four_factor {a b c d : ℂ} {s L : ℝ}
    (ha : ‖a‖ ≤ s) (hb : ‖b‖ ≤ L) (hc : ‖c‖ ≤ L) (hd : ‖d‖ ≤ L) :
    ‖a * b * c * d‖ ≤ s * L^3 := by
  have hs := (norm_nonneg _).trans ha
  have hL := (norm_nonneg _).trans hb
  rw [norm_mul, norm_mul, norm_mul]
  exact (mul_le_mul (mul_le_mul (mul_le_mul ha hb (norm_nonneg _) hs)
    hc (norm_nonneg _) (mul_nonneg hs hL)) hd (norm_nonneg _) (by positivity)).trans_eq (by ring)

theorem flat_bound {L s : ℝ} (hL : 0 ≤ L) {y r : Label (ZMod n) → ℂ}
    (hy : E y ≤ L^2) (hz : E (y+r) ≤ L^2) (v : Parameters n)
    (h : ∀ d, ‖∑ x, slot r d x * flatVector v d x‖ ≤ s) :
    ‖A (y+r) v - A y v‖ ≤ 4 * (s * L^3) := by
  have hr (d : Fin 4) : ‖overlap v r d‖ ≤ s := by rw [overlap_slot]; exact h d
  have aux (u : Label (ZMod n) → ℂ) (hu : E u ≤ L^2) (d : Fin 4) :
      ‖overlap v u d‖ ≤ L :=
    (sq_le_sq₀ (norm_nonneg _) hL).mp
      ((overlap_le u v d).trans ((E_slot_le u d).trans hu))
  have hy' := aux y hy
  have hz' := aux (y+r) hz
  rw [A_inc]
  exact four_le (four_factor (hr 0) (hz' 1) (hz' 2) (hz' 3))
    (four_factor (hr 1) (hz' 2) (hz' 3) (hy' 0))
    (four_factor (hr 2) (hz' 3) (hy' 0) (hy' 1))
    (four_factor (hr 3) (hy' 0) (hy' 1) (hy' 2))

end ToroidalQueens.PNet
