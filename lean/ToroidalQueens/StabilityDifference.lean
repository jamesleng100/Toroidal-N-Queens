import ToroidalQueens.StabilityMean

/-!
# Differences and rigidity

A degree two phase sufficiently close to a constant is constant. We can
prove this uniformly over all finite abelian groups without a Gauss sum.
The mean of the phase and the means of all first differences are nonzero.
A constant multiplicative difference of any function with nonzero mean
must be one.
-/

noncomputable section
open ComplexConjugate

namespace ToroidalQueens.Stability

variable {A : Type} [AddCommGroup A]

/-- Multiplicative difference. -/
def dlt (a : A) (f : A → ℂ) (x : A) : ℂ := f (x+a) * conj (f x)

lemma Uni.dlt {f : A → ℂ} (hf : Uni f) (a : A) : Uni (dlt a f) := by
  intro x
  rw [Stability.dlt, norm_mul, Complex.norm_conj, hf _, hf _, one_mul]

lemma dlt_const {c : ℂ} (hc : ‖c‖ = 1) (a : A) :
    dlt a (fun _ => c) = (fun _ => 1) :=
  funext (fun _ => mul_cj hc)

lemma dlt_mul (a : A) (f g : A → ℂ) :
    dlt a (fun x => f x * g x) = (fun x => dlt a f x * dlt a g x) := by
  funext x
  simp only [dlt, map_mul]
  ring

lemma dlt_add {f : A → ℂ} (hf : Uni f) (a b : A) :
    dlt (a+b) f = (fun x => dlt a f (x+b) * dlt b f x) := by
  funext x
  unfold dlt
  rw [show x+(a+b) = x+b+a by abel]
  calc
    _ = f (x+b+a) * (conj (f (x+b)) * f (x+b)) * conj (f x) := by
      rw [cj_mul (hf _), mul_one]
    _ = _ := by ring

lemma dlt_comm (f : A → ℂ) (a b : A) :
    dlt a (dlt b f) = dlt b (dlt a f) := by
  funext x
  simp only [dlt, map_mul, starRingEnd_self_apply]
  rw [show x+a+b = x+b+a by abel]
  ring

variable [Fintype A]

lemma err_right (a : A) (f g : A → ℂ) :
    err (fun x => f (x+a)) (fun x => g (x+a)) = err f g :=
  av_right a (fun x => ‖f x - g x‖^2)

lemma err_dlt {f g : A → ℂ} (hf : Uni f) (hg : Uni g) (a : A) :
    err (dlt a f) (dlt a g) ≤ 4 * err f g := by
  have h := err_mul (f := fun x => f (x+a)) (g := fun x => g (x+a))
    (u := fun x => conj (f x)) (fun x => hf (x+a)) hg.cj
  rw [err_right, err_conj] at h
  unfold dlt
  linarith only [h]

lemma err_dlt_const {f : A → ℂ} (hf : Uni f) {c : ℂ} (hc : ‖c‖ = 1) (a : A) :
    err (dlt a f) (fun _ => 1) ≤ 4 * err f (fun _ => c) := by
  simpa only [dlt_const hc] using err_dlt hf (uni_const hc) a

lemma av_ne_zero_of_err {f : A → ℂ} (hf : Uni f) {c : ℂ} (hc : ‖c‖ = 1)
    (he : err f (fun _ => c) < 2) : av f ≠ 0 := by
  intro hz
  rw [err_const hf.av_sq hc, hz, zero_mul, Complex.zero_re] at he
  linarith

lemma constant_of_av_ne_zero {f : A → ℂ} (hf : Uni f) (hne : av f ≠ 0)
    (hd : ∀ a : A, ∃ c, dlt a f = (fun _ => c)) :
    ∀ x, f x = f 0 := by
  intro a
  obtain ⟨c, hc⟩ := hd a
  have hshift (x : A) : f (x+a) = c * f x := by
    have he : f (x+a) * conj (f x) = c := congrFun hc x
    rw [← he, mul_assoc, cj_mul (hf x), mul_one]
  have ha : av f = c * av f := by
    calc
      _ = av (fun x => f (x+a)) := (av_right a f).symm
      _ = av (fun x => c * f x) := av_congr hshift
      _ = _ := mul_av c f
  have hc1 : c = 1 := mul_right_cancel₀ hne (ha.symm.trans (one_mul _).symm)
  simpa only [zero_add, hc1, one_mul] using hshift 0

/-- Separation from the constants, using second differences only. -/
lemma quadratic_rigid {f : A → ℂ} (hf : Uni f)
    (hd : ∀ a b : A, ∃ c, dlt b (dlt a f) = (fun _ => c))
    {c : ℂ} (hc : ‖c‖ = 1) (he : err f (fun _ => c) < 1/2) :
    ∀ x, f x = f 0 := by
  apply constant_of_av_ne_zero hf (av_ne_zero_of_err hf hc (by linarith only [he]))
  intro a
  have hs : err (dlt a f) (fun _ => 1) < 2 := by
    linarith only [he, err_dlt_const hf hc a]
  have hn := av_ne_zero_of_err (hf.dlt a) (norm_one : ‖(1 : ℂ)‖ = 1) hs
  exact ⟨_, funext (constant_of_av_ne_zero (hf.dlt a) hn (hd a))⟩

end ToroidalQueens.Stability
