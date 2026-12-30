import ToroidalQueens.HeatTrace

/-!
# Coefficient comparison theorem

This finite bound works for any multivariate complex polynomial. All terms
arising from its coefficients disappear on the right side except through
the pointwise initial inequality.
-/

noncomputable section
open Finset Set MvPolynomial
namespace ToroidalQueens.Heat

variable {ι : Type} [Fintype ι] [DecidableEq ι]

def evolution (n : ℕ) (P : MvPolynomial ι ℂ) (ε : ℝ) : Family ι :=
  fun t y r => flow n P t (y+r) (argStar ε y r)

variable {p : Params} {S : Finset (ι → ℂ)} {n : ℕ} [NeZero n]

theorem Params.Valid.step (hp : p.Valid (Fintype.card ι)) (hn : p.n = n)
    (hs : S.Nonempty) (hu : ∀ s ∈ S, energy s ≤ 1)
    (P : MvPolynomial ι ℂ) (t : ℝ) (ht : t ≤ 1) (y r : ι → ℂ) :
    Step (Idx ι) (evolution n P p.ε) (p.guard S) t y r := by
  let v := grad S p.b p.A p.L r
  let D := tangent v p.ε hp.hε
  obtain ⟨u,hu',q,w,hj,he,_⟩ := flow_solves D n P t (y+r) (argStar p.ε y r)
  refine ⟨4*p.n, mul_pos (by norm_num) hp.hn, D.μ, D.nonneg, mainDir v, restDir v,
    u, _, hu', (hp.time_deriv ht S y r).exp, q, w,
    fun j => Real.exp (p.guard S t y r) * p.slope S t y r (mainDir v j) (restDir v j),
    fun j => Real.exp (p.guard S t y r) * p.traceTerm S t y r (mainDir v j) (restDir v j),
    ?_, ?_, ?_, hp.exp_trace hs hu ht y r⟩
  · intro j
    simp only [evolution, line_add, line_arg]
    exact hj j
  · intro j
    exact p.spatial_exp hs t y r (mainDir v j) (restDir v j)
  · rw [he, hn, Complex.ofReal_mul, Complex.ofReal_ofNat]

omit [DecidableEq ι] in
theorem continuous_evolution (n : ℕ) (P : MvPolynomial ι ℂ) (ε : ℝ) :
    Continuous (fun x : Space ι => evolution n P ε x.1 x.2.1 x.2.2) := by
  unfold evolution flow
  apply continuous_const.mul
  apply continuous_finset_sum
  intro m _
  apply continuous_const.mul
  apply continuous_finset_prod
  intro i _
  simp only [factor, Pi.add_apply, argStar, arg, div_eq_mul_inv]
  apply Continuous.add
  · apply Continuous.mul
    · fun_prop
    · exact Complex.continuous_conj.comp (show Continuous (fun x : Space ι =>
        x.2.1 i + (ε:ℂ) * x.2.2 i) from by fun_prop)
  · fun_prop

omit [DecidableEq ι] in
theorem continuous_partition (S : Finset (ι → ℂ)) (L : ℝ) :
    Continuous (partition S L) := by
  unfold partition
  apply continuous_finset_sum
  intro s _
  unfold weight innerR dot
  fun_prop

omit [DecidableEq ι] in
theorem Params.Valid.continuous_guard (hp : p.Valid (Fintype.card ι))
    (hs : S.Nonempty) : ContinuousOn (fun x : Space ι => p.guard S x.1 x.2.1 x.2.2) (slab ι) := by
  have hr : ContinuousOn (fun x : Space ι => p.rate x.1) (slab ι) :=
    continuousOn_const.div ((continuous_const.sub continuous_fst).continuousOn)
      (fun x hx => (hp.denom hx.2).ne')
  have he : Continuous (energy (I := ι)) := by unfold energy; fun_prop
  have hl : Continuous (fun x : Space ι => Real.log (partition S p.L x.2.2)) :=
    ((continuous_partition S p.L).comp continuous_snd.snd).log
      (fun x => (partition_pos hs _ _).ne')
  exact (((continuous_const.mul continuous_fst).continuousOn.add
    (hr.mul (he.comp continuous_snd.fst).continuousOn)).add
    (continuous_const.mul (he.comp continuous_snd.snd)).continuousOn).add
    (continuous_const.mul hl).continuousOn

theorem Params.Valid.compare (hp : p.Valid (Fintype.card ι)) (hn : p.n = n)
    (hs : 0 ∈ S) (hu : ∀ s ∈ S, energy s ≤ 1)
    (P : MvPolynomial ι ℂ) {m : ℝ} (hm : 0 ≤ m)
    (h0 : ∀ y r, ‖evolution n P p.ε 0 y r‖ * Real.exp (- p.guard S 0 y r) ≤ m) :
    ‖flow n P 1 0 0‖ ≤ m * Real.exp (p.c + p.A * Real.log S.card) := by
  have hc : ContinuousOn (score (evolution n P p.ε) (p.guard S)) (slab ι) :=
    (continuous_evolution n P p.ε).norm.continuousOn.mul
      ((hp.continuous_guard ⟨_,hs⟩).neg.rexp)
  have h := comparison (flow_grow n P p.ε) (hp.guard_coercive hs) hc
    (fun t ht y r => hp.step hn ⟨_,hs⟩ hu P t ht.2 y r) hm h0
  have ha : argStar p.ε (0 : ι → ℂ) 0 = 0 := by funext i; simp [argStar, arg]
  change ‖flow n P 1 (0+0) (argStar p.ε 0 0)‖ * Real.exp (-p.guard S 1 0 0) ≤ m at h
  rw [add_zero, ha, Real.exp_neg, ← div_eq_mul_inv, div_le_iff₀ (Real.exp_pos _)] at h
  simpa only [guard, energy_zero, mul_one, mul_zero, add_zero, partition_zero] using h

end ToroidalQueens.Heat
