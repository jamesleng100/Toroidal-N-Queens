import ToroidalQueens.LocalDefs

/-!
# Error budget for the sharp asymptotic

For the relative limit we need neither a Stirling approximation nor the first
order correction. A fixed positive exponential saving suffices for every
fixed sufficiently small cutoff.
-/

noncomputable section
namespace ToroidalQueens

def Localization : Prop :=
  ∃ d : ℝ, 0 < d ∧ ∀ δ : ℝ, 0 < δ → δ ≤ d →
    ∃ c : ℝ, 0 < c ∧ ∃ N : ℕ, ∀ (n : ℕ) [NeZero n], N ≤ n → n.Coprime 6 →
      ‖functional (residual (localPolynomial n ⌊δ*(n:ℝ)⌋₊))‖ ≤ Real.exp (-(4+c)*n)

theorem density_lower (n : ℕ) [NeZero n] : Real.exp (-(n:ℝ)) ≤ density n := by
  have hn : 0 < (n:ℝ) := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne n)
  have hf : 0 < (n.factorial:ℝ) := by exact_mod_cast Nat.factorial_pos n
  have h := (div_le_iff₀ hf).mp (Real.pow_div_factorial_le_exp (n:ℝ) hn.le n)
  rw [density, Real.exp_neg, inv_eq_one_div,
    div_le_div_iff₀ (Real.exp_pos _) (by positivity), one_mul, mul_comm (n.factorial:ℝ)]
  exact h

theorem scale_lower (n : ℕ) [NeZero n] :
    Real.exp (-(3:ℝ)/2 - 4*n) ≤ coefficientScale n := by
  have hn : (1:ℝ) ≤ n := by
    exact_mod_cast (show 1 ≤ n from Nat.pos_of_ne_zero (NeZero.ne n))
  have h := pow_le_pow_left₀ (Real.exp_pos _).le (density_lower n) 4
  rw [coefficientScale, sub_eq_add_neg, Real.exp_add]
  refine mul_le_mul (le_mul_of_one_le_right (Real.exp_pos _).le (one_le_pow₀ hn))
    (le_trans (le_of_eq ?_) h) (Real.exp_pos _).le (by positivity)
  rw [← Real.exp_nat_mul]
  push_cast
  ring_nf

theorem relative_residual {n : ℕ} [NeZero n] {m : ℕ} {c ε : ℝ}
    (hε : 0 < ε) (hn : (3:ℝ)/2 - Real.log ε < c*n)
    (h : ‖functional (residual (localPolynomial n m))‖ ≤ Real.exp (-(4+c)*n)) :
    ‖residualError n m‖ < ε := by
  rw [residualError, norm_div, Complex.norm_real, Real.norm_eq_abs,
    abs_of_pos (coefficientScale_pos n), div_lt_iff₀ (coefficientScale_pos n)]
  apply h.trans_lt
  apply lt_of_lt_of_le _ (mul_le_mul_of_nonneg_left (scale_lower n) hε.le)
  conv_rhs => lhs; rw [← Real.exp_log hε]
  rw [← Real.exp_add, Real.exp_lt_exp]
  linarith

theorem relative_of_limits (hr : Localization) (hl : LocalLimit) : RelativeAsymptotic := by
  obtain ⟨d,hd,hr⟩ := hr
  obtain ⟨e,he,hl⟩ := hl
  let δ := min d e
  have hδ : 0 < δ := lt_min hd he
  obtain ⟨c,hc,M,hr⟩ := hr δ hδ (min_le_left ..)
  intro ε hε
  have hp : 0 < ε/2 := by positivity
  obtain ⟨N,hl⟩ := hl δ hδ (min_le_right ..) (ε/2) hp
  obtain ⟨K,hK⟩ := exists_nat_gt (((3:ℝ)/2 - Real.log (ε/2))/c)
  refine ⟨max (max M N) K, ?_⟩
  intro n inst hn ha
  obtain ⟨hMN,hKn⟩ := max_le_iff.mp hn
  obtain ⟨hM,hN⟩ := max_le_iff.mp hMN
  let m := ⌊δ*(n:ℝ)⌋₊
  have hlarge : (3:ℝ)/2 - Real.log (ε/2) < c*n := by
    rw [mul_comm, ← div_lt_iff₀ hc]
    exact hK.trans_le (by exact_mod_cast hKn)
  have h1 := relative_residual hp hlarge (hr n hM ha)
  have h2 := hl n hN ha
  have heq : (((T n : ℝ) / mainTerm n - 1 : ℝ) : ℂ) =
      residualError n m + (functional (localPolynomial n m) / (localScale n : ℂ) - 1) := by
    rw [← normalized_ratio, Complex.ofReal_sub, Complex.ofReal_one,
      split_coefficient ha (localPolynomial n m), add_sub_assoc]
    rfl
  rw [← Real.norm_eq_abs, ← Complex.norm_real, heq]
  exact (norm_add_le _ _).trans_lt ((add_lt_add h1 h2).trans_eq (add_halves ε))

end ToroidalQueens
