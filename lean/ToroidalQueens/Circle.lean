import ToroidalQueens.Phases

/-!
# Exact phases with values in the full circle

An angle is an element of ℝ/ℤ (UnitAddCircle), in turns. A compatible tuple
is normalized separately at the origin of each slot. Summing over fibers proves
that all its values have order dividing n. Thus no restriction to roots of
unity is needed as an input to the exact classification.
-/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens

variable {n : ℕ} [NeZero n]
variable {A : Type} [AddCommGroup A]

/-- The phase of the full squarefree monomial vanishes. Sum the compatibility
equation over the cells (f x, x) of just one board. -/
theorem total_phase_zero (hc : n.Coprime 6) {p : PhaseTuple n A} (hp : Compatible p) :
    (∑ x, p.row x) + (∑ x, p.col x) + (∑ x, p.plus x) + (∑ x, p.minus x) = 0 := by
  let f (x : ZMod n) := 2*x
  have hf : IsBoard f := double_board hc
  have h : (∑ x, (p.row (f x) + p.col x + p.plus (f x+x) + p.minus (f x-x))) = 0 :=
    sum_eq_zero fun x _ => hp.2.2.2.2 (f x) x
  simpa only [sum_add_distrib, hf.1.sum_comp p.row, hf.2.1.sum_comp p.plus,
    hf.2.2.sum_comp p.minus] using h

private theorem fiber (u v w z : ZMod n → A) (h0 : u 0 = 0)
    (b c : ZMod n → ZMod n → ZMod n)
    (hb : ∀ t, Bijective (b t)) (hc : ∀ t, Bijective (c t))
    (h : ∀ t i, u t + v i + w (b t i) + z (c t i) = 0) :
    ∀ t, n • u t = 0 := by
  have aux (t : ZMod n) : n • u t + (∑ i, v i) + (∑ i, w i) + (∑ i, z i) = 0 := by
    have hs : (∑ i, (u t + v i + w (b t i) + z (c t i))) = 0 :=
      sum_eq_zero (fun i _ => h t i)
    simpa only [sum_add_distrib, sum_const, card_univ, ZMod.card,
      (hb t).sum_comp w, (hc t).sum_comp z] using hs
  intro t
  have he := (aux t).trans (aux 0).symm
  simpa only [h0, smul_zero] using add_right_cancel (add_right_cancel (add_right_cancel he))

theorem phase_torsion (hc : n.Coprime 2) {p : PhaseTuple n A} (hp : Compatible p) :
    (∀ t, n • p.row t = 0) ∧ (∀ t, n • p.col t = 0) ∧
    (∀ t, n • p.plus t = 0) ∧ (∀ t, n • p.minus t = 0) := by
  have eqn := hp.2.2.2.2
  have ht := two_bijective hc
  refine ⟨?_, ?_, ?_, ?_⟩
  · exact fiber p.row p.col p.plus p.minus hp.1 (fun t i => t+i) (fun t i => t-i)
      (fun t => (Equiv.addLeft t).bijective) (fun t => (Equiv.subLeft t).bijective) eqn
  · refine fiber p.col p.row p.plus p.minus hp.2.1 (fun t i => i+t) (fun t i => i-t)
      (fun t => (Equiv.addRight t).bijective) (fun t => (Equiv.subRight t).bijective) ?_
    intro t i
    rw [add_comm (p.col t), eqn]
  · refine fiber p.plus p.col p.row p.minus hp.2.2.1 (fun t i => t-i) (fun t i => t-2*i)
      (fun t => (Equiv.subLeft t).bijective)
      (fun t => (Equiv.subLeft t).bijective.comp ht) ?_
    intro t i
    have h := eqn (t-i) i
    rw [sub_add_cancel, show t-i-i = t-2*i by ring] at h
    exact (by ac_rfl : p.plus t + p.col i + p.row (t-i) + p.minus (t-2*i) =
      p.row (t-i) + p.col i + p.plus t + p.minus (t-2*i)).trans h
  · refine fiber p.minus p.col p.row p.plus hp.2.2.2.1 (fun t i => t+i) (fun t i => t+2*i)
      (fun t => (Equiv.addLeft t).bijective)
      (fun t => (Equiv.addLeft t).bijective.comp ht) ?_
    intro t i
    have h := eqn (t+i) i
    rw [add_sub_cancel_right, show t+i+i = t+2*i by ring] at h
    exact (by ac_rfl : p.minus t + p.col i + p.row (t+i) + p.plus (t+2*i) =
      p.row (t+i) + p.col i + p.plus (t+2*i) + p.minus t).trans h

private theorem lift_angle (a : UnitAddCircle) (ha : n • a = 0) :
    ∃ j : ZMod n, ZMod.toAddCircle j = a := by
  revert ha
  refine QuotientAddGroup.induction_on a ?_
  intro x hx
  change n • (↑(x : ℝ) : UnitAddCircle) = 0 at hx
  rw [← AddCircle.coe_nsmul, AddCircle.coe_eq_zero_iff] at hx
  obtain ⟨k, hk⟩ := hx
  rw [zsmul_eq_mul, mul_one, nsmul_eq_mul] at hk
  have hn : (n : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne n
  have hdiv : (k : ℝ) / n = x := (div_eq_iff hn).mpr (hk.trans (mul_comm _ _))
  refine ⟨(k : ZMod n), ?_⟩
  change ZMod.toAddCircle (k : ZMod n) = (↑x : UnitAddCircle)
  rw [ZMod.toAddCircle_intCast, hdiv]

def angles (p : Phase n) : PhaseTuple n UnitAddCircle where
  row x := ZMod.toAddCircle (p.row x)
  col x := ZMod.toAddCircle (p.col x)
  plus x := ZMod.toAddCircle (p.plus x)
  minus x := ZMod.toAddCircle (p.minus x)

theorem angles_compatible_iff (p : Phase n) : Compatible (angles p) ↔ Compatible p := by
  simp only [Compatible, angles, ← map_add, ZMod.toAddCircle_eq_zero]

def liftPhases (p : {p : Phase n // Compatible p}) :
    {p : PhaseTuple n UnitAddCircle // Compatible p} :=
  ⟨angles p.val, (angles_compatible_iff p.val).mpr p.property⟩

theorem liftPhases_bijective (hc : n.Coprime 2) : Bijective (liftPhases (n := n)) := by
  constructor
  · intro p q h
    have he : angles p.val = angles q.val := congrArg Subtype.val h
    apply Subtype.ext
    apply PhaseTuple.ext
    · exact funext fun t => ZMod.toAddCircle_injective n (congrArg (fun a => a.row t) he)
    · exact funext fun t => ZMod.toAddCircle_injective n (congrArg (fun a => a.col t) he)
    · exact funext fun t => ZMod.toAddCircle_injective n (congrArg (fun a => a.plus t) he)
    · exact funext fun t => ZMod.toAddCircle_injective n (congrArg (fun a => a.minus t) he)
  · rintro ⟨p,hp⟩
    obtain ⟨hr,hc',hu,hv⟩ := phase_torsion hc hp
    choose r er using fun t => lift_angle _ (hr t)
    choose c ec using fun t => lift_angle _ (hc' t)
    choose u eu using fun t => lift_angle _ (hu t)
    choose v ev using fun t => lift_angle _ (hv t)
    let q : Phase n := ⟨r,c,u,v⟩
    have eqn : angles q = p := PhaseTuple.ext (funext er) (funext ec) (funext eu) (funext ev)
    have hq : Compatible q := (angles_compatible_iff q).mp (by rw [eqn]; exact hp)
    exact ⟨⟨q,hq⟩, Subtype.ext eqn⟩

/-- Explicit parametrization by a common quadratic coefficient and two linear ones. -/
def circlePhaseEquiv (hc : n.Coprime 2) :
    (ZMod n × ZMod n × ZMod n) ≃ {p : PhaseTuple n UnitAddCircle // Compatible p} :=
  (Equiv.ofBijective _ (phases_bijective hc)).trans
    (Equiv.ofBijective _ (liftPhases_bijective hc))

theorem circle_phase_count (hc : n.Coprime 2) :
    Nat.card {p : PhaseTuple n UnitAddCircle // Compatible p} = n ^ 3 :=
  (Nat.card_congr (Equiv.ofBijective _ (liftPhases_bijective hc))).symm.trans (phase_count hc)

end ToroidalQueens
