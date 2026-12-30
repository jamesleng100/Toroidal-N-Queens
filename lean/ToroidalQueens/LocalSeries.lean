import ToroidalQueens.LocalPairs

/-! # Summing the limiting paired contributions -/

noncomputable section
open Function Finset Filter
open scoped Classical Topology

namespace ToroidalQueens.Local

def coefficient (m : ℕ) : ℝ := pairMain m / (m.factorial : ℝ)

theorem coefficient_even (k : ℕ) :
    coefficient (2*k) = (-(3 : ℝ)/2)^k / (k.factorial : ℝ) := by
  induction k with
  | zero => norm_num [coefficient,pairMain_zero]
  | succ k ih =>
    have h (k : ℕ) :
        coefficient (2*k+2) = (-(3 : ℝ)/2) * coefficient (2*k) / ((k : ℝ)+1) := by
      have hf : ((2*k).factorial : ℝ) ≠ 0 := by positivity
      unfold coefficient
      rw [pairMain_add_two (2*k), Nat.factorial_succ (2*k+1), Nat.factorial_succ (2*k)]
      push_cast
      field_simp
      ring
    rw [Nat.mul_succ, h, ih, pow_succ, Nat.factorial_succ]
    push_cast
    field_simp
    ring

theorem coefficient_odd (k : ℕ) : coefficient (2*k+1) = 0 := by
  have h (k : ℕ) : pairMain (2*k+1) = 0 := by
    induction k with
    | zero => rfl
    | succ k ih =>
      rw [show 2*(k+1)+1 = 2*k+1+2 by omega, pairMain_add_two (2*k+1), ih, mul_zero]
  simp [coefficient,h]

theorem coefficient_sum : (∑' m, coefficient m) = Real.exp (-(3 : ℝ) / 2) := by
  have he : HasSum (fun k => coefficient (2*k)) (Real.exp (-(3 : ℝ) / 2)) := by
    simp only [coefficient_even, Real.exp_eq_exp_ℝ]
    exact NormedSpace.expSeries_div_hasSum_exp ℝ _
  have ho : HasSum (fun k => coefficient (2*k+1)) 0 := by
    simp only [coefficient_odd]
    exact hasSum_zero
  simpa only [add_zero] using (HasSum.even_add_odd (f := coefficient) he ho).tsum_eq

end ToroidalQueens.Local
