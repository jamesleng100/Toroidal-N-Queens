import ToroidalQueens.LocalPairs

/-! # Scalar bounds for the pair recurrence -/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

private theorem obstruction_sum {I : Type} [Fintype I] {x d : I → ℝ} {B M : ℝ}
    (hB : 0 ≤ B) (hD : ∀ i, 0 ≤ d i ∧ d i ≤ B)
    (hX : (∑ i, |x i|) ≤ M) :
    |∑ i, d i * x i| ≤ B*M := by
  refine (abs_sum_le_sum_abs _ _).trans ?_
  refine le_trans ?_ (mul_le_mul_of_nonneg_left hX hB)
  rw [mul_sum]
  refine sum_le_sum fun i _ => ?_
  rw [abs_mul, abs_of_nonneg (hD i).1]
  exact mul_le_mul_of_nonneg_right (hD i).2 (abs_nonneg _)

theorem wick_step {I : Type} [Fintype I] (m n : ℝ) (x d : I → ℝ) (Y M : ℝ)
    (hm : 0 ≤ m) (hn : 0 ≤ n) (hM : 0 ≤ M)
    (hD : ∀ i, 0 ≤ d i ∧ d i ≤ m*4*n)
    (hX : (∑ i, |x i|) ≤ M) (hY : |(∑ i, x i) - Y| * n ≤ M) :
    (∑ i, (n^2 - d i) * (|x i| + 4 * |-x i|)) ≤ (8+12*m)*M*n^2 ∧
    |(∑ i, (n^2 - d i) * (x i + 4 * (-x i))) - (-3)*Y*n^2| * n ≤
      (8+12*m)*M*n^2 := by
  constructor
  · calc
      _ ≤ ∑ i, 5*n^2*|x i| := by
        apply sum_le_sum
        intro i _
        rw [abs_neg]
        linarith [mul_nonneg (hD i).1 (abs_nonneg (x i))]
      _ = 5*n^2*(∑ i, |x i|) := (mul_sum _ _ _).symm
      _ ≤ 5*n^2*M := by gcongr
      _ ≤ _ := by linarith [mul_nonneg hM (sq_nonneg n), show 0 ≤ m*M*n^2 by positivity]
  · have hδ := obstruction_sum (B := m*4*n) (d := d) (by positivity)
      hD hX
    have he :
        (∑ i, (n^2 - d i) * (x i + 4 * (-x i))) - (-3)*Y*n^2 =
          (-3*n^2)*((∑ i, x i)-Y) + 3*∑ i, d i*x i := by
      have h (i : I) : (n^2 - d i) * (x i + 4 * (-x i)) =
          (-3*n^2)*x i + 3*(d i*x i) := by ring
      simp only [h, sum_add_distrib, ← mul_sum]
      ring
    rw [he]
    refine (mul_le_mul_of_nonneg_right (abs_add_le _ _) hn).trans ?_
    rw [abs_mul, abs_mul (3 : ℝ), abs_of_nonpos (show -3*n^2 ≤ 0 by nlinarith),
      abs_of_nonneg (show (0 : ℝ) ≤ 3 by norm_num)]
    linarith [mul_le_mul_of_nonneg_left hY (sq_nonneg n),
      mul_le_mul_of_nonneg_right hδ hn, mul_nonneg hM (sq_nonneg n)]

theorem wick_fold {I : Type} (s : Finset I) (f g : I → ℝ) (n B Y : ℝ) (hn : 0 ≤ n)
    (h : ∀ i ∈ s, f i ≤ B ∧ |g i - Y| *n ≤ B) :
    (∑ i ∈ s, f i) ≤ s.card*B ∧ |(∑ i ∈ s, g i) - s.card*Y| *n ≤ s.card*B := by
  have hc (b : ℝ) : (s.card : ℝ)*b = ∑ _i ∈ s, b := by simp [nsmul_eq_mul]
  rw [hc, hc Y]
  constructor
  · exact sum_le_sum fun i hi => (h i hi).1
  · rw [← sum_sub_distrib]
    refine (mul_le_mul_of_nonneg_right (abs_sum_le_sum_abs _ _) hn).trans ?_
    rw [sum_mul]
    exact sum_le_sum fun i hi => (h i hi).2

/-- A convenient common bound on the two induction constants. -/
def allowance (m : ℕ) : ℕ → ℝ
  | 0 => 1
  | 1 => 1
  | k+2 => ((k : ℝ)+1)*(8+12*(m : ℝ))*allowance m k

theorem allowance_nonneg (m k : ℕ) : 0 ≤ allowance m k := by
  induction k using Nat.twoStepInduction with
  | zero => simp [allowance]
  | one => simp [allowance]
  | more k ih _ => rw [allowance]; positivity

theorem pairMain_step {l : ℕ} (hl : 0 < l) :
    ((l-1 : ℕ) : ℝ)*(-3)*pairMain (l-2) = pairMain l := by
  match l with
  | 0 => omega
  | 1 => norm_num [pairMain_zero, pairMain_one]
  | k+2 =>
    rw [pairMain_add_two k, show k+2-1 = k+1 by omega, show k+2-2 = k by omega]
    push_cast
    ring

theorem allowance_step (m : ℕ) {l : ℕ} (hl : 0 < l) :
    ((l-1 : ℕ) : ℝ)*(8+12*(m : ℝ))*allowance m (l-2) ≤ allowance m l := by
  match l with
  | 0 => omega
  | 1 => norm_num [allowance]
  | k+2 =>
    rw [show k+2-1 = k+1 by omega, show k+2-2 = k by omega, allowance]
    push_cast
    exact le_rfl

end ToroidalQueens.Local
