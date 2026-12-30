import ToroidalQueens.PointwiseWindow

/-! # Low-degree and high-degree exponential bounds at perturbed inputs -/

noncomputable section
open Finset

namespace ToroidalQueens.Pointwise

variable {n : ℕ} {a x : ℂ} {V γ δ η q : ℝ}

theorem low_bound (w : Window δ η q) (hV : 0 ≤ V) (hγ : γ ≤ δ/128)
    (ha : ‖a‖ ≤ (1 - η^2 / 2 + γ) * V) (hx : ‖x - a‖ ≤ 4 * V) :
    ‖part n a x (initial n ⌊δ * (n:ℝ)⌋₊)‖ ≤ V^n * Real.exp ((-δ/4)*n) := by
  apply part_exp_le (q := q) (δ := δ) inter_subset_left hV
  · intro j hj
    have hj' : j ≤ ⌊δ * (n:ℝ)⌋₊ :=
      Nat.lt_succ_iff.mp (mem_range.mp (mem_inter.mp hj).2)
    exact mul_nonneg_of_nonpos_of_nonpos w.neg
      (sub_nonpos.mpr ((Nat.cast_le.mpr hj').trans
        (Nat.floor_le (mul_nonneg w.pos.le (Nat.cast_nonneg _)))))
  · rw [w.tilt]
    calc
      _ ≤ δ * (4 * V) + (1 - η^2 / 2 + γ) * V :=
        add_le_add (mul_le_mul_of_nonneg_left hx w.pos.le) ha
      _ = (δ * 4 + (1 - η^2 / 2 + γ)) * V := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right
        (by linarith only [w.quadratic, w.pos, hγ]) hV

theorem high_bound (w : Window δ η q) (hV : 0 ≤ V) (hγ : γ ≤ δ/128)
    (ha : ‖a‖ ≤ (1 + γ) * V) (hx : ‖x - a‖ ≤ (4 * η^3 + 2 * γ) * V) :
    ‖x^n - part n a x (initial n ⌊δ * (n:ℝ)⌋₊)‖ ≤ V^n * Real.exp ((-δ/4)*n) := by
  have hlog : 1/2 ≤ Real.log 2 := by
    have h := Real.one_sub_inv_le_log_of_pos (by norm_num : (0:ℝ) < 2)
    norm_num at h
    exact h
  rw [part_compl]
  apply part_exp_le (q := Real.log 2) (δ := δ) sdiff_subset hV
  · intro j hj
    obtain ⟨hj₁,hj₂⟩ := mem_sdiff.mp hj
    have hj' : ⌊δ * (n:ℝ)⌋₊ < j := by
      simp only [initial, mem_inter, hj₁, true_and, mem_range, not_lt] at hj₂
      omega
    exact mul_nonneg (by linarith only [hlog])
      (sub_nonneg.mpr (Nat.lt_of_floor_lt hj').le)
  · rw [Real.exp_log (by norm_num : (0:ℝ) < 2)]
    calc
      _ ≤ 2 * ((4 * η^3 + 2 * γ) * V) + (1 + γ) * V :=
        add_le_add (mul_le_mul_of_nonneg_left hx (by norm_num)) ha
      _ = (2 * (4 * η^3 + 2 * γ) + (1 + γ)) * V := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right (by linarith only
        [mul_le_mul_of_nonneg_right hlog w.pos.le, w.cubic, w.pos, hγ]) hV

/-- The phase count is polynomial, so half of the remaining exponential
gain absorbs it uniformly in the order. -/
theorem absorb {b : ℝ} (hb : 0 < b) :
    ∃ N : ℕ, ∀ n : ℕ, N ≤ n →
      (1 + (n:ℝ)^3) * Real.exp (-(4+2*b)*n) ≤ Real.exp (-(4+b)*n) := by
  obtain ⟨M,hM⟩ := exists_nat_gt (48 / b^4)
  refine ⟨max M 1, ?_⟩
  intro n hn
  have h₁ : (1:ℝ) ≤ n := by exact_mod_cast (le_trans (le_max_right M 1) hn)
  have h₂ : (48:ℝ) ≤ (n:ℝ) * b^4 := by
    exact (div_le_iff₀ (pow_pos hb _)).mp
      (hM.le.trans (by exact_mod_cast (le_trans (le_max_left M 1) hn)))
  have h : 1 + (n:ℝ)^3 ≤ Real.exp (b*n) := by
    apply le_trans _ (Real.pow_div_factorial_le_exp (by positivity : 0 ≤ b * n) 4)
    norm_num [Nat.factorial]
    linarith only [pow_le_pow_left₀ zero_le_one h₁ 3,
      mul_le_mul_of_nonneg_right h₂ (pow_nonneg (Nat.cast_nonneg n : 0 ≤ (n:ℝ)) 3)]
  apply (mul_le_mul_of_nonneg_right h (Real.exp_pos _).le).trans_eq
  rw [← Real.exp_add]
  congr 1
  ring

end ToroidalQueens.Pointwise
