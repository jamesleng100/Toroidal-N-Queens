import ToroidalQueens.Polya

/-!
# Exact compatibility of phase exponents

The four functions take values in ZMod n. Their exponentials would be nth roots
of unity. Constants are fixed by requiring each function to vanish at zero.
The classification below is exact and uses no stability estimate.
-/

noncomputable section
open Function
open scoped Classical

namespace ToroidalQueens

variable {n : ℕ}

@[ext] structure PhaseTuple (n : ℕ) (A : Type) where
  row : ZMod n → A
  col : ZMod n → A
  plus : ZMod n → A
  minus : ZMod n → A

abbrev Phase (n : ℕ) := PhaseTuple n (ZMod n)

def Compatible {A : Type} [AddCommGroup A] (p : PhaseTuple n A) : Prop :=
  p.row 0 = 0 ∧ p.col 0 = 0 ∧ p.plus 0 = 0 ∧ p.minus 0 = 0 ∧
  ∀ x y, p.row x + p.col y + p.plus (x+y) + p.minus (x-y) = 0

def quadratic (q r s : ZMod n) : Phase n where
  row x := -2*q*x^2 + (-r-s)*x
  col x := -2*q*x^2 + (-r+s)*x
  plus x := q*x^2 + r*x
  minus x := q*x^2 + s*x

theorem quadratic_compatible (q r s : ZMod n) : Compatible (quadratic q r s) := by
  simp [Compatible, quadratic]
  intro x y
  ring

private def second (f : ZMod n → ZMod n) (t : ZMod n) :=
  f (t + 1 + 1) - 2 * f (t + 1) + f t

/-- The alternating sum on a unit square eliminates both axis functions. -/
private theorem mixed_square {p : Phase n} (hp : Compatible p) (x y : ZMod n) :
    second p.plus (x+y) = second p.minus (x-y-1) := by
  have h := hp.2.2.2.2
  have h00 := h x y
  have h10 := h (x+1) y
  have h01 := h x (y+1)
  have h11 := h (x+1) (y+1)
  unfold second
  ring_nf at h00 h10 h01 h11 ⊢
  linear_combination h11 - h10 - h01 + h00

variable [NeZero n]

/-- On the cyclic group, two initial values and the constant second difference
determine the entire function, including for composite moduli. -/
private theorem recover_quadratic (f : ZMod n → ZMod n) (q : ZMod n)
    (h0 : f 0 = 0) (hd : ∀ t, second f t = 2*q) :
    ∀ t, f t = q*t^2 + (f 1 - q)*t := by
  let g (t : ZMod n) := q*t^2 + (f 1 - q)*t
  have step (k : ℕ) : f (k : ZMod n) = g k ∧ f (k + 1) = g (k + 1) := by
    induction k with
    | zero => simp [h0, g]
    | succ k ih =>
      rw [Nat.cast_succ]
      refine ⟨ih.2, ?_⟩
      have he := hd k
      unfold second at he
      rw [ih.2, ih.1] at he
      unfold g at he ⊢
      linear_combination he
  intro t
  simpa only [ZMod.natCast_zmod_val] using (step t.val).1

omit [NeZero n] in
theorem two_bijective (hc : n.Coprime 2) : Bijective (fun x : ZMod n => 2*x) := by
  simpa only [Nat.cast_two] using mul_bijective 2 hc.symm

/-- Vary the initial square so the two diagonal coordinates are prescribed
independently. This forces both second differences to be a common constant. -/
theorem classify_phase (hc : n.Coprime 2) {p : Phase n} (hp : Compatible p) :
    ∃ q r s, p = quadratic q r s := by
  have ht := two_bijective hc
  have cross (t u : ZMod n) : second p.plus t = second p.minus u := by
    obtain ⟨y, hy⟩ := ht.2 (t-u-1)
    have he := mixed_square hp (t-y) y
    have hu : t - y - y - 1 = u := by linear_combination -hy
    rwa [sub_add_cancel, hu] at he
  obtain ⟨q, hq⟩ := ht.2 (second p.minus 0)
  have hplus := recover_quadratic p.plus q hp.2.2.1 (fun t => (cross t 0).trans hq.symm)
  have hminus := recover_quadratic p.minus q hp.2.2.2.1
    (fun t => (cross 0 t).symm.trans ((cross 0 0).trans hq.symm))
  refine ⟨q, p.plus 1 - q, p.minus 1 - q, ?_⟩
  apply PhaseTuple.ext
  · funext x
    have he := hp.2.2.2.2 x 0
    rw [hp.2.1, add_zero, add_zero, sub_zero, hplus, hminus] at he
    dsimp [quadratic]
    linear_combination he
  · funext y
    have he := hp.2.2.2.2 0 y
    rw [hp.1, zero_add, zero_add, zero_sub, hplus, hminus] at he
    dsimp [quadratic]
    linear_combination he
  · exact funext hplus
  · exact funext hminus

def phasesFromParameters (v : ZMod n × ZMod n × ZMod n) :
    {p : Phase n // Compatible p} :=
  ⟨quadratic v.1 v.2.1 v.2.2, quadratic_compatible _ _ _⟩

/-- The parameters are unique even at composite odd orders. -/
theorem phases_bijective (hc : n.Coprime 2) :
    Bijective (phasesFromParameters (n := n)) := by
  constructor
  · rintro ⟨q,r,s⟩ ⟨q',r',s'⟩ he
    have h : quadratic q r s = quadratic q' r' s' := congrArg Subtype.val he
    have hu := congrArg (fun p : Phase n => p.plus 1) h
    have hv := congrArg (fun p : Phase n => p.plus (-1)) h
    have hw := congrArg (fun p : Phase n => p.minus 1) h
    dsimp [quadratic] at hu hv hw
    have hq : q = q' := by
      apply (two_bijective hc).1
      linear_combination hu + hv
    subst q'
    simp only [one_pow, mul_one, add_right_inj] at hu hw
    rw [hu, hw]
  · rintro ⟨p, hp⟩
    obtain ⟨q, r, s, he⟩ := classify_phase hc hp
    exact ⟨(q,r,s), Subtype.ext he.symm⟩

theorem phase_count (hc : n.Coprime 2) :
    Nat.card {p : Phase n // Compatible p} = n ^ 3 := by
  let e := Equiv.ofBijective _ (phases_bijective hc)
  rw [← Nat.card_congr e, Nat.card_eq_fintype_card, Fintype.card_prod, Fintype.card_prod,
    ZMod.card]
  ring

end ToroidalQueens
