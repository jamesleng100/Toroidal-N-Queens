import ToroidalQueens.HeatGrowth

/-! # Attaining the weighted maximum -/

noncomputable section
open Filter Set Topology
namespace ToroidalQueens.Heat

theorem polynomial_tail (k : ℕ) (a b C u : ℝ) (ha : 0 < a) (hu : 0 < u) :
    ∃ R : ℝ, 0 < R ∧ ∀ x, R ≤ x → C * x^k * Real.exp (b-a*x) ≤ u := by
  have ht : Tendsto (fun x : ℝ => a*x) atTop atTop := tendsto_id.const_mul_atTop ha
  have h := ((Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero k).comp ht).const_mul
    (C * Real.exp b / a^k)
  rw [mul_zero] at h
  obtain ⟨R,hR⟩ := eventually_atTop.1 (h.eventually (Iio_mem_nhds hu))
  refine ⟨max 1 R, lt_of_lt_of_le zero_lt_one (le_max_left ..), fun x hx => ?_⟩
  have hu' : C * Real.exp b / a^k * ((a*x)^k * Real.exp (-(a*x))) < u :=
    hR x ((le_max_right ..).trans hx)
  rw [sub_eq_add_neg, Real.exp_add]
  apply le_trans _ hu'.le
  apply le_of_eq
  rw [mul_pow]
  field_simp
  ring

variable {I : Type} [Fintype I]

abbrev Barrier (I : Type) := ℝ → (I → ℂ) → (I → ℂ) → ℝ
abbrev Space (I : Type) := ℝ × (I → ℂ) × (I → ℂ)
def slab (I : Type) : Set (Space I) := {p | p.1 ∈ Icc 0 1}

def score (f : Family I) (B : Barrier I) (p : Space I) : ℝ :=
  ‖f p.1 p.2.1 p.2.2‖ * Real.exp (- B p.1 p.2.1 p.2.2)

def Coercive (B : Barrier I) : Prop :=
  ∃ a : ℝ, 0 < a ∧ ∃ b : ℝ, ∀ t ∈ Icc (0:ℝ) 1, ∀ y r,
    a * radius y r - b ≤ B t y r

theorem max_score {f : Family I} {B : Barrier I} (hf : Grow f) (hb : Coercive B)
    (hc : ContinuousOn (score f B) (slab I)) (hpos : 0 < score f B (1,0,0)) :
    ∃ p ∈ slab I, IsMaxOn (score f B) (slab I) p := by
  obtain ⟨a,ha,b,hb⟩ := hb
  obtain ⟨C,hC,k,hk⟩ := hf
  obtain ⟨R,hR,hbig⟩ := polynomial_tail k a b C _ ha hpos
  let D := Metric.closedBall (0 : I → ℂ) R
  let S := (Icc 0 1 : Set ℝ) ×ˢ D ×ˢ D
  have hD : IsCompact D := isCompact_closedBall _ _
  have hS : IsCompact S := isCompact_Icc.prod (hD.prod hD)
  have h0 : (1,0,0) ∈ S := by simp [S, D, hR.le]
  have hsub : S ⊆ slab I := fun p hp => hp.1
  obtain ⟨p,hp,hm⟩ := hS.exists_isMaxOn ⟨_,h0⟩ (hc.mono hsub)
  refine ⟨p,hsub hp,?_⟩
  rintro ⟨t,y,r⟩ (ht : t ∈ Icc (0:ℝ) 1)
  by_cases h : R ≤ radius y r
  · change score f B (t,y,r) ≤ score f B p
    have hm0 : score f B (1,0,0) ≤ score f B p := hm h0
    apply le_trans _ (le_trans (hbig _ h) hm0)
    change ‖f t y r‖ * Real.exp (-B t y r) ≤ _
    exact mul_le_mul (hk t ht y r) (Real.exp_le_exp.mpr (by linarith [hb t ht y r]))
      (Real.exp_pos _).le ((norm_nonneg _).trans (hk t ht y r))
  · apply hm
    change (t,y,r) ∈ S
    refine ⟨ht, ?_, ?_⟩ <;> simp only [D, Metric.mem_closedBall, dist_zero_right]
    · unfold radius at h
      linarith [sup_norm y, energy_nn r]
    · unfold radius at h
      linarith [sup_norm r, energy_nn y]

end ToroidalQueens.Heat
