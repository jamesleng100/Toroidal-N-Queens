import ToroidalQueens.PointwiseBinomial
import ToroidalQueens.StabilityDefs

/-!
# Orthogonal projection onto a phase

We twist each block so that the reference phase becomes constant. Its
constant part has squared norm equal to the squared overlap.
-/

noncomputable section
open Finset MvPolynomial

namespace ToroidalQueens.Pointwise

variable {n : ℕ} [NeZero n]

def block (z : Label (ZMod n) → ℂ) (v : Parameters n) (d : Fin 4) (x : ZMod n) :=
  weights (phasesFromParameters v).val (d,x) * z (d,x)

def avg (f : ZMod n → ℂ) : ℂ := (∑ x, f x) / (n : ℂ)

def constantPart (f : ZMod n → ℂ) (_ : ZMod n) := avg f

def centered (f : ZMod n → ℂ) (x : ZMod n) := f x - avg f

theorem centered_sum (f : ZMod n → ℂ) : ∑ x, centered f x = 0 := by
  have hn : (n : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne n
  simp only [centered, avg, sum_sub_distrib, sum_const, card_univ, ZMod.card,
    nsmul_eq_mul, mul_div_cancel₀ _ hn, sub_self]

theorem energy_nonneg (f : ZMod n → ℂ) : 0 ≤ energy f :=
  sum_nonneg (fun _ _ => sq_nonneg _)

theorem energy_split (f : ZMod n → ℂ) :
    energy (centered f) + energy (constantPart f) = energy f := by
  have h (x : ZMod n) : ‖f x‖^2 = ‖centered f x‖^2 + ‖avg f‖^2 +
      2 * (centered f x * starRingEnd ℂ (avg f)).re := by
    have he : f x = centered f x + avg f := (sub_add_cancel _ _).symm
    simp only [Complex.sq_norm, ← Complex.normSq_add]
    exact congrArg Complex.normSq he
  unfold energy
  simp only [h, sum_add_distrib, ← mul_sum, ← Complex.re_sum, ← sum_mul,
    centered_sum, zero_mul, Complex.zero_re, mul_zero, add_zero, constantPart]

theorem block_energy (z : Label (ZMod n) → ℂ) (v : Parameters n) (d : Fin 4) :
    energy (block z v d) = energy (fun x => z (d,x)) := by
  simp only [energy, block, norm_mul, weights, ZMod.stdAddChar_apply, Circle.norm_coe, one_mul]

theorem overlap_sq (z : Label (ZMod n) → ℂ) (v : Parameters n) (d : Fin 4) :
    ‖overlap v z d‖^2 = energy (constantPart (block z v d)) := by
  have hn : (n : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne n
  change ‖(∑ x, block z v d x) / (Real.sqrt (n:ℝ) : ℂ)‖^2 = _
  simp only [energy, constantPart, avg, norm_div, div_pow, Complex.norm_natCast,
    Complex.norm_of_nonneg (Real.sqrt_nonneg _), Real.sq_sqrt (Nat.cast_nonneg n),
    sum_const, card_univ, ZMod.card, nsmul_eq_mul]
  field_simp
  ring

theorem overlap_le (z : Label (ZMod n) → ℂ) (v : Parameters n) (d : Fin 4) :
    ‖overlap v z d‖^2 ≤ energy (fun x => z (d,x)) := by
  rw [overlap_sq, ← block_energy z v d, ← energy_split (block z v d)]
  exact le_add_of_nonneg_left (energy_nonneg _)

theorem A_eq (z : Label (ZMod n) → ℂ) (v : Parameters n) :
    A z v = ∏ d, overlap v z d := by
  have hs : (Real.sqrt (n : ℝ) : ℂ)^2 = (n : ℂ) := by
    rw [← Complex.ofReal_pow, Real.sq_sqrt (Nat.cast_nonneg n), Complex.ofReal_natCast]
  simp only [A, twist, flat, overlap, map_mul, map_prod, map_sum, bind₁_C_right,
    bind₁_X_right, eval_C, eval_X, prod_div_distrib, prod_const, card_univ, Fintype.card_fin]
  rw [show (Real.sqrt (n : ℝ) : ℂ)^4 = (n : ℂ)^2 by rw [← hs]; ring]
  ring

theorem B_sq_le (hc : n.Coprime 2) (z : Label (ZMod n) → ℂ) :
    ‖B z‖^2 ≤ ∏ d : Fin 4, energy (fun x => z (d,x)) := by
  rw [Fin.prod_univ_four]
  simpa only [mul_assoc] using tensor_bound hc z

theorem A_sq_le (z : Label (ZMod n) → ℂ) (v : Parameters n) :
    ‖A z v‖^2 ≤ ∏ d : Fin 4, energy (fun x => z (d,x)) := by
  rw [A_eq, norm_prod, ← prod_pow]
  exact prod_le_prod (fun _ _ => sq_nonneg _) (fun d _ => overlap_le z v d)

end ToroidalQueens.Pointwise
