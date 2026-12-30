import ToroidalQueens.LocalCenterAlgebra
import ToroidalQueens.LocalExtraction

/-!
# Centering the cell polynomial

The two-label bijections cancel all terms with one or two centered
factors. Exactly five masks remain.
-/

noncomputable section
open Function Finset MvPolynomial
open scoped Classical

namespace ToroidalQueens.Local

variable {n : ℕ} [NeZero n]

def mean (n : ℕ) [NeZero n] (d : Dir) : Poly n := lin d (fun _ => 1)

def centered (d : Dir) (x : ZMod n) : Poly n := lin d (fun y => atom y x)

theorem mean_eq (n : ℕ) [NeZero n] (d : Dir) :
    mean n d = C ((n : ℂ)⁻¹) * ∑ x : ZMod n, X (d,x) := by
  simp only [mean, lin, Complex.ofReal_one, one_div, mul_sum, C_mul_X_eq_monomial]

theorem centered_eq (d : Dir) (x : ZMod n) :
    centered d x = X (d,x) - mean n d := by
  have hn : (n : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne n
  have h (y : ZMod n) :
      (atom y x : ℂ) / n = (if y = x then 1 else 0) - ((1 : ℝ) : ℂ) / (n : ℂ) := by
    by_cases h : y = x <;> simp [atom, h, sub_div, hn, neg_div]
  simp only [centered, mean, lin, h, map_sub, sum_sub_distrib]
  congr 1
  rw [sum_eq_single x]
  · simp [X]
  · exact fun y _ hy => by simp [hy]
  · simp

theorem centered_sum (n : ℕ) [NeZero n] (d : Dir) :
    (∑ x : ZMod n, centered d x) = 0 := by
  have hn : (n : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne n
  simp only [centered_eq, sum_sub_distrib, sum_const, card_univ, ZMod.card, nsmul_eq_mul,
    mean_eq, ← mul_assoc]
  rw [← map_natCast (C : ℂ →+* Poly n), ← map_mul, mul_inv_cancel₀ hn,
    map_one, one_mul, sub_self]

theorem flat_eq (n : ℕ) [NeZero n] :
    flat n = C ((n : ℂ)^2) * ∏ d, mean n d := by
  have hn : (n : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne n
  simp only [flat, mean_eq, prod_mul_distrib, prod_const, card_univ, Dir, Fintype.card_fin,
    ← map_pow, ← mul_assoc, ← map_mul]
  have h : ((n : ℂ)^2)⁻¹ = (n : ℂ)^2 * (n : ℂ)⁻¹^4 := by
    field_simp
    ring
  rw [h]

def activity (u : Pick n) (d : Dir) (y : ZMod n) : ℝ :=
  if u.2 = some d then 1 else atom y (lab d u.1)

def piece (u : Pick n) : Poly n := ∏ d, lin d (activity u d)

private theorem lin_activity (u : Pick n) (d : Dir) :
    lin d (activity u d) =
      if u.2 = some d then mean n d else centered d (lab d u.1) := by
  by_cases h : u.2 = some d
  · rw [if_pos h, mean]
    apply congrArg (lin d)
    funext y
    rw [activity, if_pos h]
  · rw [if_neg h, centered]
    apply congrArg (lin d)
    funext y
    rw [activity, if_neg h]

theorem board_sub_flat (hc : n.Coprime 2) :
    boardPolynomial ℂ (ZMod n) - flat n = ∑ u : Pick n, piece u := by
  let Y (p : Cell n) (d : Dir) := centered d (lab d p)
  have hS (d : Dir) : (∑ p : Cell n, Y p d) = 0 := by
    unfold Y
    rw [lab_sum hc d (centered d), centered_sum, smul_zero]
  have hP (d e : Dir) (hne : d ≠ e) : (∑ p : Cell n, Y p d * Y p e) = 0 := by
    unfold Y
    rw [lab_sum₂ hc hne (centered d) (centered e), centered_sum, zero_mul]
  have hB : boardPolynomial ℂ (ZMod n) = ∑ p : Cell n,
      (Y p 0 + mean n 0) * (Y p 1 + mean n 1) * (Y p 2 + mean n 2) *
        (Y p 3 + mean n 3) := by
    simp only [Y, centered_eq, sub_add_cancel]
    exact (Fintype.sum_prod_type (fun p : Cell n => cellMonomial ℂ p.1 p.2)).symm
  have hcard : (Fintype.card (Cell n) : Poly n) = C ((n : ℂ)^2) := by
    rw [cell_card, ← map_natCast (C : ℂ →+* Poly n), Nat.cast_pow]
  rw [hB, Fintype.sum_prod_type (fun u : Pick n => piece u), flat_eq, ← hcard]
  simp only [piece, lin_activity]
  exact centered_product_sum Y (mean n) hS hP

end ToroidalQueens.Local
