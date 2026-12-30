import ToroidalQueens.HeatBarrier

/-! # Trace bound in the adapted directions -/

noncomputable section
open Finset Set
namespace ToroidalQueens.Heat.Params

variable {ι : Type} [Fintype ι] [DecidableEq ι]
variable {p : Params} {S : Finset (ι → ℂ)} {t : ℝ}

theorem Valid.main_trace (hp : p.Valid (Fintype.card ι)) (ht : t ≤ 1)
    (S : Finset (ι → ℂ)) (y r v : ι → ℂ) :
    (∑ j, p.traceTerm S t y r (pairs (proj v) j) 0) ≤
      4 * (p.n / p.σ) + 4 * p.rate t ^ 2 * energy y := by
  have h := hp.rate_pos ht
  have he : ∑ j, energy (pairs (proj v) j) ≤ 2 := by
    rw [sum_pair_energy]
    linarith [proj_trace v]
  have hu : ∑ j, innerR (pairs (proj v) j) y ^ 2 ≤ energy y := by
    rw [sum_pair_inner]
    exact proj_bound _ _
  simp only [traceTerm, bend, slope, energy_zero, spread_zero, moment, innerR_zero,
    mul_zero, sum_const_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow,
    sub_zero, add_zero, mul_pow, sum_add_distrib, ← mul_sum]
  linarith [mul_le_mul_of_nonneg_left he h.le,
    mul_le_mul_of_nonneg_left hu (sq_nonneg (p.rate t)), hp.rate_ub ht]

theorem Valid.rest_trace (hp : p.Valid (Fintype.card ι)) (hs : S.Nonempty)
    (hu : ∀ s ∈ S, energy s ≤ 1) (t : ℝ) (y r : ι → ℂ) :
    (∑ j, p.traceTerm S t y r 0 (pairs (comp (grad S p.b p.A p.L r)) j)) ≤
      4*p.b*(Fintype.card ι) + p.A*p.L^2 := by
  let v := grad S p.b p.A p.L r
  let R := pairs (comp v)
  have h1 : ∑ j, energy (R j) ≤ 2 * (Fintype.card ι) := by
    unfold R
    rw [sum_pair_energy]
    exact mul_le_mul_of_nonneg_left (comp_trace v) (by norm_num)
  have h2 : ∑ j, spread S p.L r (R j) ≤ 1 := spread_sum hs hu p.L r v
  calc
    _ ≤ ∑ j, (2*p.b * energy (R j) + (p.A*p.L^2) * spread S p.L r (R j)) := by
      apply sum_le_sum
      intro j _
      have h0 : innerR (R j) v = 0 := comp_orthogonal v j
      change p.traceTerm S t y r 0 (R j) ≤ _
      rw [traceTerm, slope, innerR_zero, mul_zero, zero_add, h0, bend, energy_zero]
      linarith [mul_nonneg hp.hA (sq_nonneg (p.L * moment S p.L r (R j)))]
    _ ≤ _ := by
      rw [sum_add_distrib, ← mul_sum, ← mul_sum]
      linarith [mul_le_mul_of_nonneg_left h1 hp.hb.le,
        mul_le_mul_of_nonneg_left h2 (mul_nonneg hp.hA (sq_nonneg p.L))]

theorem Valid.trace (hp : p.Valid (Fintype.card ι)) (hs : S.Nonempty)
    (hu : ∀ s ∈ S, energy s ≤ 1) (ht : t ≤ 1) (y r : ι → ℂ) :
    let v := grad S p.b p.A p.L r
    (∑ j, mass p.ε j * p.traceTerm S t y r (mainDir v j) (restDir v j)) <
      4*p.n * (p.c + p.rate t ^ 2 / p.n * energy y) := by
  intro v
  rw [Fintype.sum_sum_type]
  simp only [mainDir, restDir, mass, Sum.elim_inl, Sum.elim_inr, one_mul, ← mul_sum]
  have h := add_le_add (hp.main_trace ht S y r v)
    (mul_le_mul_of_nonneg_left (hp.rest_trace hs hu t y r) (inv_nonneg.mpr hp.hε.le))
  have he : 4*p.n * (p.c + p.rate t ^ 2 / p.n * energy y) =
      4*p.n*p.c + 4*p.rate t ^ 2 * energy y := by
    have := hp.hn
    field_simp
    ring
  rw [he]
  apply h.trans_lt
  linarith [hp.budget]

theorem Valid.exp_trace (hp : p.Valid (Fintype.card ι)) (hs : S.Nonempty)
    (hu : ∀ s ∈ S, energy s ≤ 1) (ht : t ≤ 1) (y r : ι → ℂ) :
    let v := grad S p.b p.A p.L r
    (∑ j, mass p.ε j * (Real.exp (p.guard S t y r) *
      p.traceTerm S t y r (mainDir v j) (restDir v j))) <
      4*p.n * (Real.exp (p.guard S t y r) * (p.c + p.rate t ^ 2 / p.n * energy y)) := by
  intro v
  simp_rw [mul_left_comm _ (Real.exp _), ← mul_sum]
  exact mul_lt_mul_of_pos_left (hp.trace hs hu ht y r) (Real.exp_pos _)

end ToroidalQueens.Heat.Params
