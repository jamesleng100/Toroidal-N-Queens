import ToroidalQueens.LocalBudget
import ToroidalQueens.LocalJensen
import ToroidalQueens.LocalSingleton

/-!
# Uniform bounds for collections of assignments

The normalized moment supplies the singleton saving. Averaging the
remaining charges over all orders avoids an extra factorial for choosing
the order. The estimate applies both to the full sum and to the error
left after removing isolated pairs.
-/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

variable {m n : ℕ} [NeZero n] {q r : ℝ}

omit [NeZero n] in
theorem solos_eq (u : Sample m n) :
    solos u = ∑ d, (singles (active u univ d) (labels u d)).card := by
  simp only [solos, lone, card_filter]
  rw [sum_comm]
  refine sum_congr rfl fun d _ => ?_
  rw [← card_filter]
  simp

theorem value_bound (e : Fin m ↪ ZMod n) (u : Sample m n)
    (hq : 1 ≤ q) (hm : 2 * (m : ℝ) * q^2 ≤ n) :
    |value e u| * q ^ solos u ≤ (4^4 : ℝ)^m := by
  have hq' : 0 ≤ q := by linarith
  have h (d : Dir) : (active u univ d).card ≤ m := by
    simpa using card_le_univ (active u univ d)
  rw [value, abs_prod, solos_eq, ← prod_pow_eq_pow_sum, ← prod_mul_distrib]
  calc
    _ ≤ ∏ _d : Dir, (4 : ℝ)^m := by
      refine prod_le_prod (fun _ _ => by positivity) fun d _ => ?_
      refine (moment_bound e _ _ hq ?_).trans (pow_le_pow_right₀ (by norm_num) (h d))
      refine le_trans ?_ hm
      have hd : ((active u univ d).card : ℝ) ≤ m := by exact_mod_cast h d
      gcongr
    _ = _ := by rw [prod_const, card_univ, ← pow_mul, Nat.mul_comm, pow_mul]; simp [Dir]

theorem aggregate_aux {e k : ℕ} (hc : n.Coprime 2)
    (hr : 1 ≤ r) (hq : r^3 ≤ q) (hm : r^e ≤ (m : ℝ)) (hb : (m : ℝ)*q^2 ≤ n)
    (A : Finset (Sample m n))
    (hA : ∀ u ∈ A, (6*m+k) * Fintype.card (Order m) ≤
      3 * (∑ p, gains u p) + e * ∑ p, reps u p)
    (w : Sample m n → ℝ) {c : ℝ} (hpos : 0 ≤ c)
    (hw : ∀ u ∈ A, |w u| * q ^ solos u ≤ c) :
    q^(2*m) * r^k * (∑ u ∈ A, |w u|) ≤ c * (110*(n : ℝ)^2)^m := by
  have hq₁ : 1 ≤ q := (one_le_pow₀ hr).trans hq
  have hq₀ : 0 ≤ q := by linarith
  have hcard : (0 : ℝ) < Fintype.card (Order m) := by positivity
  apply le_of_mul_le_mul_left _ hcard
  rw [mul_sum, mul_sum]
  calc
    _ ≤ ∑ u ∈ A, ∑ p, c * bill q u p := by
      refine sum_le_sum fun u hu => ?_
      rw [← mul_assoc]
      refine (mul_le_mul_of_nonneg_right
        (sum_bill_lower hr hq hm u (hA u hu)) (abs_nonneg _)).trans ?_
      rw [sum_mul]
      refine sum_le_sum fun p _ => ?_
      rw [mul_comm _ |w u|, ← mul_assoc]
      exact mul_le_mul_of_nonneg_right (hw u hu) (bill_nonneg hq₀ u p)
    _ = c * ∑ p, ∑ u ∈ A, bill q u p := by
      rw [sum_comm]
      simp_rw [mul_sum]
    _ ≤ c * ∑ _p : Order m, (110*(n : ℝ)^2)^m := by
      apply mul_le_mul_of_nonneg_left _ hpos
      refine sum_le_sum fun p _ => le_trans ?_ (sum_bill hq₁ hb hc p)
      exact sum_le_sum_of_subset_of_nonneg (subset_univ _) (fun u _ _ => bill_nonneg hq₀ u p)
    _ = _ := by rw [sum_const, card_univ, nsmul_eq_mul]; ring

theorem aggregate {e k : ℕ} (hc : n.Coprime 2)
    (hr : 1 ≤ r) (hq : r^3 ≤ q) (hm : r^e ≤ (m : ℝ)) (hb : 2*(m : ℝ)*q^2 = n)
    (A : Finset (Sample m n))
    (hA : ∀ u ∈ A, (6*m+k) * Fintype.card (Order m) ≤
      3 * (∑ p, gains u p) + e * ∑ p, reps u p)
    (w : Sample m n → ℝ) {c : ℝ} (hpos : 0 ≤ c)
    (hw : ∀ u ∈ A, |w u| * q ^ solos u ≤ c) :
    r^k * (∑ u ∈ A, |w u|) ≤ c * (220 * (m : ℝ) * n)^m := by
  have hq₁ : 1 ≤ q := (one_le_pow₀ hr).trans hq
  have hq₀ : 0 < q := by linarith
  have hb' : (m : ℝ)*q^2 ≤ n := by linarith [show (0 : ℝ) ≤ n by positivity]
  apply le_of_mul_le_mul_left _ (pow_pos hq₀ (2*m))
  rw [← mul_assoc]
  refine (aggregate_aux hc hr hq hm hb' A hA w hpos hw).trans_eq ?_
  rw [pow_mul, mul_left_comm _ c, ← mul_pow]
  congr 2
  rw [← hb]
  ring

end ToroidalQueens.Local
