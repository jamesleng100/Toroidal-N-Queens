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
    by_cases h : y = x <;> simp [atom, h, sub_div, hn]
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
  have h : ((n : ℂ)^2)⁻¹ = (n : ℂ)^2 * (n : ℂ)⁻¹^4 := by field_simp
  rw [h]

def activity (u : Pick n) (d : Dir) (y : ZMod n) : ℝ :=
  if u.2 = some d then 1 else atom y (lab d u.1)

def piece (u : Pick n) : Poly n := ∏ d, lin d (activity u d)

private theorem lin_activity (u : Pick n) (d : Dir) :
    lin d (activity u d) =
      if u.2 = some d then mean n d else centered d (lab d u.1) := by
  by_cases h : u.2 = some d <;> simp [activity, h, mean, centered]

set_option maxHeartbeats 500000 in
private theorem cell_expansion (p : Cell n) :
    let Y := fun d => centered d (lab d p)
    let M := mean n
    cellMonomial ℂ p.1 p.2 =
      (∏ d, M d) + (∑ t : Mask, piece (p,t)) +
      Y 0 * (M 1 * M 2 * M 3) + Y 1 * (M 0 * M 2 * M 3) +
      Y 2 * (M 0 * M 1 * M 3) + Y 3 * (M 0 * M 1 * M 2) +
      Y 0 * Y 1 * (M 2 * M 3) + Y 0 * Y 2 * (M 1 * M 3) +
      Y 0 * Y 3 * (M 1 * M 2) + Y 1 * Y 2 * (M 0 * M 3) +
      Y 1 * Y 3 * (M 0 * M 2) + Y 2 * Y 3 * (M 0 * M 1) := by
  dsimp only
  have h (d : Dir) : X (d,lab d p) = centered d (lab d p) + mean n d := by
    rw [centered_eq, sub_add_cancel]
  change X ((0 : Dir),lab 0 p) * X (1,lab 1 p) * X (2,lab 2 p) * X (3,lab 3 p) = _
  rw [h, h, h, h]
  simp (config := {decide := true}) only [piece, lin_activity, Fintype.sum_option, Fin.sum_univ_four, Fin.prod_univ_four, if_true, if_false]
  ring

set_option maxHeartbeats 500000 in
theorem board_sub_flat (hc : n.Coprime 2) :
    boardPolynomial ℂ (ZMod n) - flat n = ∑ u : Pick n, piece u := by
  have hS (d : Dir) : (∑ p : Cell n, centered d (lab d p)) = 0 := by
    rw [lab_sum hc d (centered d), centered_sum, smul_zero]
  have hP (d e : Dir) (hne : d ≠ e) :
      (∑ p : Cell n, centered d (lab d p) * centered e (lab e p)) = 0 := by
    rw [lab_sum₂ hc hne (centered d) (centered e), centered_sum, zero_mul]
  have hB : boardPolynomial ℂ (ZMod n) = ∑ p : Cell n, cellMonomial ℂ p.1 p.2 :=
    (Fintype.sum_prod_type _).symm
  rw [hB, Fintype.sum_prod_type (fun u : Pick n => piece u), flat_eq]
  simp only [cell_expansion, sum_add_distrib, ← sum_mul, hS,
    hP 0 1 (by decide), hP 0 2 (by decide), hP 0 3 (by decide),
    hP 1 2 (by decide), hP 1 3 (by decide), hP 2 3 (by decide),
    sum_const, card_univ, cell_card, nsmul_eq_mul, zero_mul, add_zero, map_pow,
    map_natCast, Nat.cast_pow]
  ring

end ToroidalQueens.Local
