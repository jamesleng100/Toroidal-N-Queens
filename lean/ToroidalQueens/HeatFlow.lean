import ToroidalQueens.HeatKernel
import ToroidalQueens.Reduction

/-! # From initial polynomial values to a single squarefree coefficient -/

noncomputable section
open Finset MvPolynomial ComplexConjugate
namespace ToroidalQueens.Heat

variable {I A : Type} [Fintype I] [DecidableEq I] [Fintype A]

def flow (n : ℕ) (P : MvPolynomial I ℂ) : Family I :=
  fun t z w => (n:ℂ)^(2*n) * ∑ m ∈ P.support, coeff m P *
    ∏ i, factor n (m i) t (z i) (w i)

theorem flow_solves (D : Frame I A) (n : ℕ) [NeZero n] (P : MvPolynomial I ℂ)
    (t : ℝ) (z w : I → ℂ) : D.Solves univ n t z w (flow n P) := by
  have hn : (n:ℝ) ≠ 0 := by exact_mod_cast NeZero.ne n
  unfold flow
  apply Frame.Solves.scale
  apply Frame.Solves.sum
  intro m _
  exact (D.product univ (fun i => m i) hn).scale _

omit [DecidableEq I] in
theorem flow_initial (n : ℕ) (P : MvPolynomial I ℂ) (z w : I → ℂ) :
    flow n P 0 z w = (n:ℂ)^(2*n) * (eval z P * ∏ i, w i) := by
  have hv : eval z P = ∑ m ∈ P.support, coeff m P * ∏ i, z i ^ m i := by
    conv_lhs => rw [P.as_sum, map_sum]
    apply sum_congr rfl
    intro m _
    rw [eval_monomial, Finsupp.prod_fintype]
    intro i
    exact pow_zero _
  simp only [flow, factor, Complex.ofReal_zero, zero_div, zero_mul, add_zero,
    prod_mul_distrib, hv, sum_mul, mul_assoc]

abbrev Positions (n : ℕ) := Label (ZMod n)

theorem size (n : ℕ) [NeZero n] : Fintype.card (Positions n) = 4*n := by
  simp only [Positions, Label, Fintype.card_prod, Fintype.card_fin, ZMod.card]

theorem flow_initial_norm (n : ℕ) [NeZero n] (P : Poly n) (z w : Positions n → ℂ) :
    ‖flow n P 0 z (fun i => conj (w i))‖ =
      ‖eval z P‖ * ∏ i, Real.sqrt (n:ℝ) * ‖w i‖ := by
  have he : (Real.sqrt (n:ℝ))^(4*n) = (n:ℝ)^(2*n) := by
    rw [show 4*n = 2*(2*n) by omega, pow_mul, Real.sq_sqrt (Nat.cast_nonneg _)]
  rw [flow_initial, norm_mul, norm_pow, Complex.norm_natCast, norm_mul, norm_prod,
    prod_mul_distrib, prod_const, card_univ, size, he]
  simp only [Complex.norm_conj]
  ring

private theorem factor_vanish (n : ℕ) {m : ℕ} (hm : m ≠ 1) :
    factor n m 1 0 0 = 0 := by
  cases m with
  | zero => simp [factor]
  | succ k =>
    have h : k ≠ 0 := by omega
    simp [factor, zero_pow h]

theorem flow_final (n : ℕ) [NeZero n] (P : Poly n) :
    flow n P 1 0 0 = functional P := by
  have hn : (n:ℂ) ≠ 0 := by exact_mod_cast NeZero.ne n
  let e := squarefree (ZMod n)
  unfold flow
  rw [sum_eq_single e]
  · have hev (i : Positions n) : e i = 1 := rfl
    have hdim : Fintype.card (Label (ZMod n)) = 4*n := size n
    simp only [Pi.zero_apply, hev, factor, pow_one, mul_zero, Complex.ofReal_one,
      Complex.ofReal_natCast, Nat.cast_one, mul_one, Nat.sub_self, pow_zero, zero_add, prod_const, card_univ,
      hdim, functional]
    change _ = coeff e P / _
    rw [show 4*n = 2*n + 2*n by omega, pow_add, one_div, inv_pow]
    field_simp
    ring
  · intro m _ hne
    have he : ∃ i, m i ≠ 1 := by
      classical
      by_contra! hall
      apply hne
      ext i
      exact hall i
    obtain ⟨i,hi⟩ := he
    rw [prod_eq_zero (mem_univ i) (factor_vanish n hi), mul_zero]
  · intro h
    rw [not_mem_support_iff.mp h, zero_mul]

end ToroidalQueens.Heat
