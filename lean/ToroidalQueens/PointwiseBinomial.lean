import ToroidalQueens.PointwiseDefs

/-!
# Binomial tails on either side of the degree cutoff

A single real exponential tilt gives both estimates.  It is negative on
the low-degree portion, positive on the omitted tail, and zero when only
the full binomial majorant is needed.
-/

noncomputable section
open Finset MvPolynomial

namespace ToroidalQueens.Pointwise

def initial (n m : ℕ) : Finset ℕ := range (n+1) ∩ range (m+1)

def part (n : ℕ) (a x : ℂ) (s : Finset ℕ) : ℂ :=
  ∑ j ∈ s, (x-a)^j * a^(n-j) * (n.choose j : ℂ)

theorem part_compl (n m : ℕ) (a x : ℂ) :
    x^n - part n a x (initial n m) = part n a x (range (n+1) \ initial n m) := by
  have he : part n a x (range (n+1)) = x^n := by
    unfold part
    rw [← add_pow, sub_add_cancel]
  have hs : initial n m ⊆ range (n+1) := inter_subset_left
  rw [← he]
  exact (sum_sdiff_eq_sub hs).symm

theorem part_le {n : ℕ} (a x : ℂ) {s : Finset ℕ} (hs : s ⊆ range (n+1)) (q δ : ℝ)
    (hq : ∀ j ∈ s, 0 ≤ q * ((j:ℝ) - δ * n)) :
    ‖part n a x s‖ ≤ (Real.exp q * ‖x-a‖ + ‖a‖)^n * Real.exp (-q * δ * n) := by
  let g (j : ℕ) := (Real.exp q * ‖x-a‖)^j * ‖a‖^(n-j) * (n.choose j : ℝ)
  calc
    _ ≤ ∑ j ∈ s, ‖(x-a)^j * a^(n-j) * (n.choose j : ℂ)‖ := norm_sum_le _ _
    _ ≤ ∑ j ∈ s, g j * Real.exp (-q * δ * n) := by
      refine sum_le_sum fun j hj => ?_
      simp only [g, norm_mul, norm_pow, Complex.norm_natCast, mul_pow]
      rw [← Real.exp_nat_mul]
      have h : 1 ≤ Real.exp ((j:ℝ) * q) * Real.exp (-q * δ * n) := by
        rw [← Real.exp_add, Real.one_le_exp_iff]
        linarith only [hq j hj]
      calc
        _ ≤ (‖x-a‖^j * ‖a‖^(n-j) * (n.choose j : ℝ)) *
            (Real.exp ((j:ℝ) * q) * Real.exp (-q * δ * n)) :=
          le_mul_of_one_le_right (by positivity) h
        _ = _ := by ring
    _ ≤ ∑ j ∈ range (n+1), g j * Real.exp (-q * δ * n) := by
      apply sum_le_sum_of_subset_of_nonneg hs
      intro j _ _
      unfold g
      positivity
    _ = _ := by rw [← sum_mul, add_pow]; rfl

variable {n : ℕ} [NeZero n]

def A (z : Label (ZMod n) → ℂ) (v : Parameters n) :=
  eval z (twist (weights (phasesFromParameters v).val) (flat n))

def B (z : Label (ZMod n) → ℂ) := eval z (boardPolynomial ℂ (ZMod n))

theorem eval_local (m : ℕ) (z : Label (ZMod n) → ℂ) (v : Parameters n) :
    eval z (twist (weights (phasesFromParameters v).val) (localPolynomial n m)) =
      part n (A z v) (B z) (initial n m) := by
  have ht : ∀ x : ℂ, twist (weights (phasesFromParameters v).val) (C x) = C x :=
    bind₁_C_right _
  simp only [localPolynomial, map_sum, map_mul, map_pow, map_sub, ht, eval_C,
    twist_boardPolynomial (weights_compatible (phasesFromParameters v).property)]
  let g (j : ℕ) := (B z-A z v)^j * A z v^(n-j) * (n.choose j : ℂ)
  calc
    _ = ∑ j ∈ range (m+1), g j := by
      refine sum_congr rfl fun j _ => ?_
      unfold g A B
      ring
    _ = _ := by
      symm
      apply sum_subset (show initial n m ⊆ range (m+1) from inter_subset_right)
      intro j hj h
      have hl : n < j := by
        simp only [initial, mem_inter, hj, and_true, mem_range, not_lt] at h
        omega
      simp only [Nat.choose_eq_zero_of_lt hl, Nat.cast_zero, mul_zero]

theorem eval_residual (m : ℕ) (z : Label (ZMod n) → ℂ) :
    eval z (residual (localPolynomial n m)) =
      B z ^ n - ∑ v : Parameters n, part n (A z v) (B z) (initial n m) := by
  simp only [residual, phaseSum, map_sub, map_pow, map_sum, eval_local, B]

end ToroidalQueens.Pointwise
