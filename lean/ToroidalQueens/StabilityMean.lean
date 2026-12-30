import ToroidalQueens.StabilityDefs

/-! # Normalized finite means and squared errors -/

noncomputable section
open Finset ComplexConjugate

namespace ToroidalQueens.Stability

variable {A B K : Type} [Fintype A] [Fintype B] [Field K]

def av (f : A → K) : K := (∑ x, f x) / (Fintype.card A : K)

lemma av_congr {f g : A → K} (h : ∀ x, f x = g x) : av f = av g :=
  congrArg av (funext h)

lemma av_const [Nonempty A] [CharZero K] (c : K) : av (fun _ : A => c) = c := by
  have hn : (Fintype.card A : K) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  rw [av, sum_const, card_univ, nsmul_eq_mul, mul_comm, mul_div_cancel_right₀ _ hn]

lemma av_add (f g : A → K) :
    av (fun x => f x + g x) = av f + av g := by
  rw [av, av, av, sum_add_distrib, add_div]

lemma av_sub (f g : A → K) :
    av (fun x => f x - g x) = av f - av g := by
  rw [av, av, av, sum_sub_distrib, sub_div]

lemma av_mul (f : A → K) (c : K) :
    av (fun x => f x * c) = av f * c := by
  rw [av, av, ← sum_mul, div_mul_eq_mul_div]

lemma mul_av (c : K) (f : A → K) :
    av (fun x => c * f x) = c * av f := by
  rw [av, av, ← mul_sum, mul_div_assoc]

lemma av_comm (f : A → B → K) :
    av (fun x => av (f x)) = av (fun y => av (fun x => f x y)) := by
  simp only [av, ← sum_div]
  rw [sum_comm, div_div, div_div, mul_comm (Fintype.card B : K)]

lemma av_bij {e : A → B} (he : Function.Bijective e) (f : B → K) :
    av (fun x => f (e x)) = av f := by
  rw [av, av, he.sum_comp f, Fintype.card_congr (Equiv.ofBijective _ he)]

lemma av_right [AddGroup A] (a : A) (f : A → K) :
    av (fun x => f (x+a)) = av f :=
  av_bij (Equiv.addRight a).bijective f

lemma av_left [AddGroup A] (a : A) (f : A → K) :
    av (fun x => f (a+x)) = av f :=
  av_bij (Equiv.addLeft a).bijective f

lemma av_prod (f : A × B → K) :
    av f = av (fun x => av (fun y => f (x,y))) := by
  simp only [av, Fintype.card_prod, Fintype.sum_prod_type, Nat.cast_mul, ← sum_div]
  rw [div_div, mul_comm (Fintype.card B : K)]

lemma av_le {f g : A → ℝ} (h : ∀ x, f x ≤ g x) : av f ≤ av g :=
  div_le_div_of_nonneg_right (sum_le_sum fun x _ => h x) (by positivity)

lemma av_lower [Nonempty A] {c : ℝ} {f : A → ℝ} (h : ∀ x, c ≤ f x) : c ≤ av f := by
  have he := av_le (f := fun _ => c) h
  rwa [av_const] at he

lemma av_re (f : A → ℂ) : av (fun x => (f x).re) = (av f).re := by
  rw [av, av, Complex.div_natCast_re]
  rw [Complex.re_sum]

lemma av_conj (f : A → ℂ) : av (fun x => conj (f x)) = conj (av f) := by
  rw [av, av, map_div₀, map_sum, map_natCast]

/-- Pointwise unit modulus. -/
def Uni {I : Type} (f : I → ℂ) : Prop := ∀ x, ‖f x‖ = 1

section Pointwise

variable {I : Type} {f g : I → ℂ}

lemma Uni.mul (hf : Uni f) (hg : Uni g) : Uni (fun x => f x * g x) := by
  intro x
  rw [norm_mul, hf x, hg x, one_mul]

lemma Uni.cj (hf : Uni f) : Uni (fun x => conj (f x)) := by
  intro x
  rw [Complex.norm_conj, hf x]

lemma uni_const {c : ℂ} (hc : ‖c‖ = 1) : Uni (fun _ : I => c) := fun _ => hc

lemma uni_one : Uni (fun _ : I => (1 : ℂ)) := uni_const (norm_one : ‖(1:ℂ)‖ = 1)

lemma mul_cj {z : ℂ} (hz : ‖z‖ = 1) : z * conj z = 1 := by
  rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, hz, one_pow, Complex.ofReal_one]

lemma cj_mul {z : ℂ} (hz : ‖z‖ = 1) : conj z * z = 1 := by
  rw [mul_comm, mul_cj hz]

end Pointwise

/-- Squared distance for normalized counting measure. -/
def err (f g : A → ℂ) : ℝ := av (fun x => ‖f x - g x‖^2)

lemma err_nonneg (f g : A → ℂ) : 0 ≤ err f g := by
  unfold err av
  positivity

lemma err_symm (f g : A → ℂ) : err f g = err g f := by
  unfold err
  exact av_congr (fun x => by rw [norm_sub_rev])

lemma err_tri (f g h : A → ℂ) : err f h ≤ 2 * (err f g + err g h) := by
  unfold err
  rw [← av_add, ← mul_av]
  apply av_le
  intro x
  have h₁ := norm_add_le (f x - g x) (g x - h x)
  rw [sub_add_sub_cancel] at h₁
  apply (pow_le_pow_left₀ (norm_nonneg _) h₁ 2).trans
  nlinarith only [sq_nonneg (‖f x - g x‖ - ‖g x - h x‖)]

lemma err_mul_left {u : A → ℂ} (hu : Uni u) (f g : A → ℂ) :
    err (fun x => u x * f x) (fun x => u x * g x) = err f g := by
  apply av_congr
  intro x
  rw [← mul_sub, norm_mul, hu x, one_mul]

lemma err_mul_right {u : A → ℂ} (hu : Uni u) (f g : A → ℂ) :
    err (fun x => f x * u x) (fun x => g x * u x) = err f g := by
  apply av_congr
  intro x
  rw [← sub_mul, norm_mul, hu x, mul_one]

lemma err_conj (f g : A → ℂ) :
    err (fun x => conj (f x)) (fun x => conj (g x)) = err f g := by
  apply av_congr
  intro x
  rw [← map_sub, Complex.norm_conj]

lemma err_mul {f g u v : A → ℂ} (hf : Uni f) (hv : Uni v) :
    err (fun x => f x * u x) (fun x => g x * v x) ≤
    2 * (err f g + err u v) := by
  have ht := err_tri (fun x => f x * u x) (fun x => f x * v x) (fun x => g x * v x)
  rw [err_mul_left hf, err_mul_right hv, add_comm] at ht
  exact ht

lemma err_expand (f g : A → ℂ) :
    err f g = av (fun x => ‖f x‖^2) + av (fun x => ‖g x‖^2) -
      2 * (av (fun x => f x * conj (g x))).re := by
  unfold err
  simp only [← Complex.normSq_eq_norm_sq, Complex.normSq_sub]
  rw [av_sub, av_add, mul_av, av_re]

lemma Uni.av_sq [Nonempty A] {f : A → ℂ} (hf : Uni f) :
    av (fun x => ‖f x‖^2) = 1 := by
  simp only [hf _, one_pow, av_const]

variable [Nonempty A]

lemma err_const {f : A → ℂ} (hf : av (fun x => ‖f x‖^2) = 1)
    {c : ℂ} (hc : ‖c‖ = 1) :
    err f (fun _ => c) = 2 - 2 * (av f * conj c).re := by
  rw [err_expand, hf, (uni_const hc).av_sq, av_mul, one_add_one_eq_two]

lemma err_one {f : A → ℂ} (hf : Uni f) :
    err f (fun _ => 1) = 2 - 2 * (av f).re := by
  rw [err_const hf.av_sq (norm_one : ‖(1 : ℂ)‖ = 1), map_one, mul_one]

lemma err_choose_const {f : A → ℂ} (hf : av (fun x => ‖f x‖^2) = 1) :
    ∃ c : ℂ, ‖c‖ = 1 ∧ err f (fun _ => c) = 2 - 2 * ‖av f‖ := by
  obtain ⟨c,hc,h⟩ := Complex.exists_norm_mul_eq_self (av f)
  refine ⟨c,hc,?_⟩
  have hm : av f * conj c = (‖av f‖ : ℂ) := by
    calc
      _ = c * (‖av f‖ : ℂ) * conj c := congrArg (fun z => z * conj c) h.symm
      _ = _ := by rw [mul_comm c, mul_assoc, mul_cj hc, mul_one]
  rw [err_const hf hc, hm, Complex.ofReal_re]

lemma av_sq_lower {f : A → ℂ} (hf : av (fun x => ‖f x‖^2) = 1)
    {c : ℂ} (hc : ‖c‖ = 1) :
    1 - err f (fun _ => c) ≤ ‖av f‖^2 := by
  have h := Complex.re_le_norm (av f * conj c)
  rw [norm_mul, Complex.norm_conj, hc, mul_one] at h
  rw [err_const hf hc]
  nlinarith only [h, sq_nonneg (1 - ‖av f‖)]

lemma err_of_av_sq {f : A → ℂ} (hf : av (fun x => ‖f x‖^2) = 1)
    {t : ℝ} (h : 1 - t ≤ ‖av f‖^2) :
    ∃ c : ℂ, ‖c‖ = 1 ∧ err f (fun _ => c) ≤ 2*t := by
  obtain ⟨c,hc,he⟩ := err_choose_const hf
  have hp : ‖av f‖ ≤ 1 := by linarith [err_nonneg f (fun _ => c)]
  refine ⟨c,hc,?_⟩
  nlinarith only [he,h,hp,norm_nonneg (av f)]

end ToroidalQueens.Stability
