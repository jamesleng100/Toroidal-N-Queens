import ToroidalQueens.LocalOrder

/-!
# From average scores to weighted sums

The supporting line to exp bounds a sum over orderings from below.
Using logarithms permits different charges for a repeated label and
a repeated cell.
-/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

private theorem exp_sum_le {I : Type} [Fintype I] (a : I → ℝ) (b : ℝ)
    (h : (Fintype.card I : ℝ)*b ≤ ∑ i, a i) :
    (Fintype.card I : ℝ) * Real.exp b ≤ ∑ i, Real.exp (a i) := by
  calc
    _ ≤ Real.exp b * ∑ i, (a i - b + 1) := by
      rw [sum_add_distrib, sum_sub_distrib, sum_const, sum_const, card_univ, nsmul_eq_mul,
        nsmul_eq_mul, mul_one, mul_comm (Fintype.card I : ℝ)]
      exact mul_le_mul_of_nonneg_left (le_add_of_nonneg_left (sub_nonneg.mpr h))
        (Real.exp_pos _).le
    _ ≤ _ := by
      rw [mul_sum]
      apply sum_le_sum
      intro i _
      refine (mul_le_mul_of_nonneg_left (Real.add_one_le_exp (a i - b))
        (Real.exp_pos b).le).trans_eq ?_
      rw [← Real.exp_add, show b + (a i - b) = a i by ring]

variable {m n : ℕ} [NeZero n]

omit [NeZero n] in
theorem bill_eq (q : ℝ) (u : Sample m n) (p : Order m) :
    q^solos u * bill q u p = q^gains u p * (m : ℝ)^reps u p := by
  simp only [bill, coin, prod_mul_distrib, prod_pow_eq_pow_sum, gains, gain, reps, rep,
    sum_add_distrib, solos, pow_add, mul_assoc]

theorem sum_bill_lower {r q : ℝ} {e k : ℕ}
    (hr : 1 ≤ r) (hq : r^3 ≤ q) (hm : r^e ≤ (m : ℝ))
    (u : Sample m n) (h :
      (6*m+k) * Fintype.card (Order m) ≤
        3 * (∑ p, gains u p) + e * ∑ p, reps u p) :
    (Fintype.card (Order m) : ℝ) * (q^(2*m) * r^k) ≤
      ∑ p, q^solos u * bill q u p := by
  have hr' : 0 < r := by linarith
  have hq' : 0 < q := lt_of_lt_of_le (by positivity) hq
  have hm' : 0 < (m : ℝ) := lt_of_lt_of_le (by positivity) hm
  have hlogq := Real.log_le_log (by positivity) hq
  have hlogm := Real.log_le_log (by positivity) hm
  rw [Real.log_pow, Nat.cast_ofNat] at hlogq
  rw [Real.log_pow] at hlogm
  let a (p : Order m) := (gains u p : ℝ)*Real.log q + (reps u p : ℝ)*Real.log m
  let b := ((2*m : ℕ) : ℝ)*Real.log q + (k : ℝ)*Real.log r
  have hs : (Fintype.card (Order m) : ℝ)*b ≤ ∑ p, a p := by
    have h₁ : 2 * (m : ℝ) * Fintype.card (Order m) ≤ ∑ p, (gains u p : ℝ) := by
      exact_mod_cast gains_sum u
    have h₂ : (6*(m : ℝ)+k) * Fintype.card (Order m) ≤
        3 * (∑ p, (gains u p : ℝ)) + e * ∑ p, (reps u p : ℝ) := by
      exact_mod_cast h
    unfold a b
    rw [sum_add_distrib, ← sum_mul, ← sum_mul, Nat.cast_mul, Nat.cast_ofNat]
    have h₃ : 0 ≤ ∑ p, (reps u p : ℝ) := by positivity
    linarith only [mul_le_mul_of_nonneg_right h₁ (sub_nonneg.mpr hlogq),
      mul_le_mul_of_nonneg_right h₂ (Real.log_nonneg hr), mul_le_mul_of_nonneg_left hlogm h₃]
  simpa only [a, b, Real.exp_add, Real.exp_nat_mul, Real.exp_log hq', Real.exp_log hr',
    Real.exp_log hm', bill_eq] using exp_sum_le a b hs

end ToroidalQueens.Local
