import ToroidalQueens.StabilityDifference

/-! # Quadratic exponentials and their separation -/

noncomputable section
open ComplexConjugate

namespace ToroidalQueens.Stability

variable {n : ℕ} [NeZero n]

/-- The canonical complex character. -/
abbrev wave (r : ZMod n) : ℂ := ZMod.stdAddChar r

lemma wave_unit (r : ZMod n) : ‖wave r‖ = 1 :=
  Circle.norm_coe (ZMod.toCircle r)

lemma wave_zero : wave (0 : ZMod n) = 1 := AddChar.map_zero_eq_one _

lemma wave_add (a b : ZMod n) : wave (a+b) = wave a * wave b :=
  AddChar.map_add_eq_mul _ _ _

lemma wave_neg (a : ZMod n) : wave (-a) = conj (wave a) := by
  rw [wave, AddChar.map_neg_eq_inv, Complex.inv_eq_conj (wave_unit _)]

lemma wave_sub (a b : ZMod n) : wave (a-b) = wave a * conj (wave b) := by
  rw [sub_eq_add_neg, wave_add, wave_neg]

lemma wave_inj {a b : ZMod n} : wave a = wave b ↔ a = b :=
  ZMod.injective_stdAddChar.eq_iff

/-- The frequency `r`, with positive exponent convention. -/
def lin (r x : ZMod n) : ℂ := wave (r*x)

lemma lin_uni (r : ZMod n) : Uni (lin r) := fun _ => wave_unit _

lemma lin_plus (r a x : ZMod n) : lin r (x+a) = lin r x * lin r a := by
  unfold lin
  rw [mul_add, wave_add]

lemma lin_add (r s x : ZMod n) : lin (r+s) x = lin r x * lin s x := by
  unfold lin
  rw [add_mul, wave_add]

/-- A quadratic exponential with the constant phase removed. -/
def chirp (q r x : ZMod n) : ℂ := wave (q*x^2+r*x)

lemma chirp_uni (q r : ZMod n) : Uni (chirp q r) := fun _ => wave_unit _

lemma chirp_zero (q r : ZMod n) : chirp q r 0 = 1 := by
  simp [chirp, wave_zero]

lemma chirp_dlt (q r a : ZMod n) :
    dlt a (chirp q r) = (fun x => chirp q r a * lin (2*q*a) x) := by
  funext x
  unfold dlt chirp lin
  rw [← wave_sub, ← wave_add]
  congr 1
  ring

section Rigidity

variable {A : Type} [AddCommGroup A] [Fintype A]

lemma wave_rigid (p : A → ZMod n) (h0 : p 0 = 0)
    (hd : ∀ a b : A, ∃ k, ∀ x, p (x+b+a) - p (x+b) - (p (x+a) - p x) = k)
    {c d : ℂ} (hc : ‖c‖ = 1) (hd' : ‖d‖ = 1)
    (he : err (fun x => c * wave (p x)) (fun _ => d) < 1/2) :
    ∀ x, p x = 0 := by
  let f (x : A) := c * wave (p x)
  have hf : Uni f := (uni_const hc).mul (fun _ => wave_unit _)
  have heq (a : A) : dlt a f = (fun x => wave (p (x+a) - p x)) := by
    unfold f
    rw [dlt_mul, dlt_const hc]
    funext x
    rw [one_mul, dlt, wave_sub]
  have hdd (a b : A) : ∃ u, dlt b (dlt a f) = (fun _ => u) := by
    obtain ⟨k,hk⟩ := hd a b
    refine ⟨wave k, ?_⟩
    rw [heq]
    funext x
    rw [dlt, ← wave_sub, hk]
  intro x
  have he' : c * wave (p x) = c * wave (p 0) := quadratic_rigid hf hdd hd' he x
  rw [h0] at he'
  have hc0 : c ≠ 0 := norm_ne_zero_iff.mp (by rw [hc]; exact one_ne_zero)
  exact wave_inj.mp (mul_left_cancel₀ hc0 he')

end Rigidity

lemma chirp_equal {q r q' r' : ZMod n} {c d : ℂ} (hc : ‖c‖ = 1) (hd : ‖d‖ = 1)
    (he : err (fun x => c * chirp q r x) (fun x => d * chirp q' r' x) < 1/2) :
    ∀ x, q*x^2+r*x = q'*x^2+r'*x := by
  let p (x : ZMod n) := q*x^2+r*x - (q'*x^2+r'*x)
  have h0 : p 0 = 0 := by simp [p]
  have hdd (a b : ZMod n) :
      ∃ k, ∀ x, p (x+b+a) - p (x+b) - (p (x+a) - p x) = k := by
    refine ⟨2*(q-q')*a*b, ?_⟩
    intro x
    unfold p
    ring
  have hmul (x : ZMod n) :
      c * chirp q r x * conj (chirp q' r' x) = c * wave (p x) := by
    unfold p chirp
    rw [mul_assoc, wave_sub]
  have hmul' (x : ZMod n) : d * chirp q' r' x * conj (chirp q' r' x) = d := by
    rw [mul_assoc, mul_cj (chirp_uni q' r' x), mul_one]
  rw [← err_mul_right (chirp_uni q' r').cj] at he
  simp only [hmul, hmul'] at he
  exact fun x => sub_eq_zero.mp (wave_rigid p h0 hdd hc hd he x)

end ToroidalQueens.Stability
