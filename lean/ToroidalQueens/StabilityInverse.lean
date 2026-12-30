import ToroidalQueens.StabilityFourier

/-! # A quantitative quadratic inverse lemma on odd cyclic groups -/

noncomputable section
open ComplexConjugate

namespace ToroidalQueens.Stability

variable {n : ℕ} [NeZero n]

lemma lin_equal {r s : ZMod n} {c d : ℂ} (hc : ‖c‖ = 1) (hd : ‖d‖ = 1)
    (he : err (fun x => c * lin r x) (fun x => d * lin s x) < 1/2) : r = s := by
  have he' : err (fun x => c * chirp 0 r x) (fun x => d * chirp 0 s x) < 1/2 := by
    simpa only [chirp, zero_mul, zero_add, lin] using he
  simpa only [zero_mul, zero_add, mul_one] using chirp_equal hc hd he' 1

/-- The frequencies of the linear approximants to the first differences
satisfy the additive equation exactly. -/
lemma frequencies_add {f : ZMod n → ℂ} (hf : Uni f) {t : ℝ} (ht : t < 1/20)
    (w : ZMod n → ZMod n) (c : ZMod n → ℂ) (hc : Uni c)
    (he : ∀ a, err (dlt a f) (fun x => c a * lin (w a) x) ≤ t)
    (a b : ZMod n) : w (a+b) = w a + w b := by
  let g (a x : ZMod n) := c a * lin (w a) x
  have hg (a : ZMod n) : Uni (g a) := (uni_const (hc a)).mul (lin_uni (w a))
  let d := c a * c b * lin (w a) b
  have hd : ‖d‖ = 1 := by
    unfold d
    rw [norm_mul, norm_mul, hc a, hc b, lin_uni (w a) b, one_mul, one_mul]
  have hprod : (fun x => g a (x+b) * g b x) = (fun x => d * lin (w a+w b) x) := by
    funext x
    unfold d g
    rw [lin_plus, lin_add]
    ring
  have hp : err (dlt (a+b) f) (fun x => d * lin (w a+w b) x) ≤ 4*t := by
    rw [dlt_add hf, ← hprod]
    have ha : Uni (fun x => dlt a f (x+b)) := fun x => hf.dlt a (x+b)
    apply le_trans (err_mul ha (hg b))
    rw [err_right]
    change 2 * (err (dlt a f) (fun x => c a * lin (w a) x) +
      err (dlt b f) (fun x => c b * lin (w b) x)) ≤ 4*t
    linarith only [he a, he b]
  apply lin_equal (hc (a+b)) hd
  apply lt_of_le_of_lt (err_tri _ (dlt (a+b) f) _)
  rw [err_symm _ (dlt (a+b) f)]
  linarith only [ht, hp, he (a+b)]

lemma cyclic_slope (hodd : n.Coprime 2) (w : ZMod n → ZMod n)
    (h : ∀ a b, w (a+b) = w a + w b) : ∃ q, ∀ a, w a = 2*q*a := by
  obtain ⟨q,hq⟩ := (two_bijective hodd).2 (w 1)
  change 2*q = w 1 at hq
  have h0 : w 0 = 0 := by
    have he := h 0 0
    rw [zero_add] at he
    exact add_left_cancel (show w 0 + w 0 = w 0 + 0 by rw [← he, add_zero])
  have hk (k : ℕ) : w k = 2*q*(k : ZMod n) := by
    induction k with
    | zero => simp [h0]
    | succ k ih => rw [Nat.cast_succ, h, ih, mul_add, mul_one, hq]
  refine ⟨q, fun a => ?_⟩
  simpa only [ZMod.natCast_zmod_val] using hk a.val

omit [NeZero n] in
lemma dlt_cj (f : ZMod n → ℂ) (a : ZMod n) :
    dlt a (fun x => conj (f x)) = (fun x => conj (dlt a f x)) := by
  funext x
  rw [dlt, dlt, map_mul]

/-- Remove the common quadratic coefficient. A second application of the
fourth moment recovers the linear coefficient. -/
lemma integrate_frequencies {f : ZMod n → ℂ} (hf : Uni f) {t : ℝ}
    (q : ZMod n) (c : ZMod n → ℂ) (hc : Uni c)
    (he : ∀ a, err (dlt a f) (fun x => c a * lin (2*q*a) x) ≤ t) :
    ∃ r : ZMod n, ∃ d : ℂ, ‖d‖ = 1 ∧ err f (fun x => d * chirp q r x) ≤ 2*t := by
  let g (x : ZMod n) := f x * conj (chirp q 0 x)
  have hg : Uni g := hf.mul (chirp_uni q 0).cj
  have hlarge (a : ZMod n) : 1-t ≤ ‖corr g a‖^2 := by
    let u := c a * conj (chirp q 0 a)
    have hu : ‖u‖ = 1 := by
      unfold u
      rw [norm_mul, hc a, Complex.norm_conj, chirp_uni q 0 a, one_mul]
    have hmul (x : ZMod n) :
        c a * lin (2*q*a) x * conj (dlt a (chirp q 0) x) = u := by
      rw [chirp_dlt, map_mul]
      calc
        _ = u * (lin (2*q*a) x * conj (lin (2*q*a) x)) := by unfold u; ring
        _ = u := by rw [mul_cj (lin_uni _ _), mul_one]
    have h' := he a
    rw [← err_mul_right ((chirp_uni q 0).dlt a).cj] at h'
    simp only [hmul] at h'
    have hnear : err (dlt a g) (fun _ => u) ≤ t := by
      unfold g
      rw [dlt_mul, dlt_cj]
      exact h'
    exact (sub_le_sub_left hnear 1).trans (av_sq_lower (hg.dlt a).av_sq hu)
  obtain ⟨r,d,hd,he'⟩ := linear_approx hg hlarge
  refine ⟨r,d,hd,?_⟩
  have hmul (x : ZMod n) : d * chirp q r x * conj (chirp q 0 x) = d * lin r x := by
    unfold chirp lin
    rw [mul_assoc, ← wave_sub]
    rw [show q*x^2+r*x-(q*x^2+0*x) = r*x by ring]
  rw [← err_mul_right (chirp_uni q 0).cj]
  simp only [hmul]
  exact he'

/-- Uniform inverse lemma used by the board. Uniform control of *all*
third differences yields one approximating quadratic phase. -/
lemma quadratic_inverse (hodd : n.Coprime 2) {f : ZMod n → ℂ} (hf : Uni f)
    {t : ℝ} (ht : t < 1/20)
    (h : ∀ a b c, err (dlt c (dlt b (dlt a f))) (fun _ => 1) ≤ t) :
    ∃ q r : ZMod n, ∃ d : ℂ, ‖d‖ = 1 ∧ err f (fun x => d * chirp q r x) ≤ 2*t := by
  choose w c hc he using fun a => linear_inverse (hf.dlt a) (h a)
  obtain ⟨q, hq⟩ := cyclic_slope hodd w (frequencies_add hf ht w c hc he)
  simp only [hq] at he
  exact ⟨q, integrate_frequencies hf q c hc he⟩

end ToroidalQueens.Stability
