import ToroidalQueens.StabilityCharacter

/-!
# A normalized fourth-moment argument

All estimates use normalized squared errors. Fourier inversion at zero
suffices for Parseval and for the fourth moment.
-/

noncomputable section
open Finset ComplexConjugate

namespace ToroidalQueens.Stability

variable {n : ℕ} [NeZero n]

def ft (f : ZMod n → ℂ) (r : ZMod n) : ℂ :=
  av (fun x => f x * conj (lin r x))

def corr (f : ZMod n → ℂ) (a : ZMod n) : ℂ := av (dlt a f)

lemma sum_lin (x : ZMod n) : (∑ r, lin r x) = if x = 0 then (n : ℂ) else 0 := by
  simp only [lin, wave, mul_comm _ x]
  split_ifs with h
  · simp only [h, zero_mul, AddChar.map_zero_eq_one, sum_const, card_univ, ZMod.card,
      nsmul_eq_mul, mul_one]
  · exact AddChar.sum_eq_zero_of_ne_one (ZMod.isPrimitive_stdAddChar n h)

lemma sum_ft (f : ZMod n → ℂ) : ∑ r, ft f r = f 0 := by
  have hn : (n : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne n
  have h (x : ZMod n) : ∑ r, conj (lin r x) = if x = 0 then (n : ℂ) else 0 := by
    rw [← map_sum, sum_lin]
    split_ifs <;> simp
  simp only [ft, av, ZMod.card, ← sum_div]
  rw [sum_comm]
  simp only [← mul_sum, h, mul_ite, mul_zero, sum_ite_eq', mem_univ, ite_true,
    mul_div_cancel_right₀ _ hn]

lemma av_corr (f : ZMod n → ℂ) : av (corr f) = (↑(‖av f‖^2) : ℂ) := by
  unfold corr dlt
  rw [av_comm (fun a x => f (x+a) * conj (f x))]
  simp only [av_mul, av_left]
  rw [mul_av, av_conj, Complex.mul_conj, Complex.normSq_eq_norm_sq]

lemma ft_corr (f : ZMod n → ℂ) (r : ZMod n) :
    ft (corr f) r = (↑(‖ft f r‖^2) : ℂ) := by
  let g (x : ZMod n) := f x * conj (lin r x)
  have hd (a x : ZMod n) : dlt a f x * conj (lin r a) = dlt a g x := by
    unfold dlt g
    rw [lin_plus, map_mul, map_mul, starRingEnd_self_apply]
    calc
      _ = f (x+a) * conj (f x) * conj (lin r a) * (conj (lin r x) * lin r x) := by
        rw [cj_mul (lin_uni r x), mul_one]
      _ = _ := by ring
  change av (fun a => av (dlt a f) * conj (lin r a)) = (↑(‖av g‖^2) : ℂ)
  rw [← av_corr]
  apply av_congr
  intro a
  rw [← av_mul]
  exact av_congr (hd a)

lemma parseval (f : ZMod n → ℂ) :
    (∑ r, ‖ft f r‖^2) = av (fun x => ‖f x‖^2) := by
  apply Complex.ofReal_injective
  rw [Complex.ofReal_sum]
  simp only [← ft_corr]
  rw [sum_ft]
  simp only [corr, av, dlt, add_zero, Complex.mul_conj, Complex.normSq_eq_norm_sq,
    Complex.ofReal_div, Complex.ofReal_sum, Complex.ofReal_natCast]

lemma fourth (f : ZMod n → ℂ) :
    av (fun a => ‖corr f a‖^2) = ∑ r, ‖ft f r‖^2 * ‖ft f r‖^2 := by
  rw [← parseval]
  simp only [ft_corr, Complex.norm_of_nonneg (sq_nonneg _)]
  exact sum_congr rfl (fun _ _ => sq _)

lemma large_coefficient {f : ZMod n → ℂ} (hf : Uni f) {t : ℝ}
    (h : ∀ a, 1-t ≤ ‖corr f a‖^2) : ∃ r, 1-t ≤ ‖ft f r‖^2 := by
  obtain ⟨r,_,hr⟩ := exists_max_image univ (fun r => ‖ft f r‖^2) univ_nonempty
  refine ⟨r, ?_⟩
  calc
    _ ≤ av (fun a => ‖corr f a‖^2) := av_lower h
    _ = _ := fourth f
    _ ≤ ∑ s, ‖ft f s‖^2 * ‖ft f r‖^2 :=
      sum_le_sum (fun s hs => mul_le_mul_of_nonneg_left (hr s hs) (sq_nonneg _))
    _ = _ := by rw [← sum_mul, parseval, hf.av_sq, one_mul]

lemma linear_approx {f : ZMod n → ℂ} (hf : Uni f) {t : ℝ}
    (h : ∀ a, 1-t ≤ ‖corr f a‖^2) :
    ∃ r : ZMod n, ∃ c : ℂ, ‖c‖ = 1 ∧ err f (fun x => c * lin r x) ≤ 2*t := by
  obtain ⟨r, hr⟩ := large_coefficient hf h
  obtain ⟨c, hc, he⟩ := err_of_av_sq (hf.mul (lin_uni r).cj).av_sq hr
  refine ⟨r, c, hc, ?_⟩
  have heq (x : ZMod n) : c * lin r x * conj (lin r x) = c := by
    rw [mul_assoc, mul_cj (lin_uni r x), mul_one]
  rw [← err_mul_right (lin_uni r).cj]
  simp only [heq]
  exact he

/-- If all second differences lie close to one, one character suffices. -/
lemma linear_inverse {f : ZMod n → ℂ} (hf : Uni f) {t : ℝ}
    (h : ∀ a b, err (dlt b (dlt a f)) (fun _ => 1) ≤ t) :
    ∃ r : ZMod n, ∃ c : ℂ, ‖c‖ = 1 ∧ err f (fun x => c * lin r x) ≤ t := by
  have hl (a : ZMod n) : 1-t/2 ≤ ‖corr f a‖^2 := by
    have hu (b : ZMod n) : 1-t/2 ≤ (corr (dlt a f) b).re := by
      have hd := h a b
      rw [err_one ((hf.dlt a).dlt b)] at hd
      unfold corr
      linarith only [hd]
    have hm := av_lower hu
    rw [av_re, av_corr, Complex.ofReal_re] at hm
    exact hm
  obtain ⟨r,c,hc,he⟩ := linear_approx hf hl
  exact ⟨r,c,hc,by linarith only [he]⟩

end ToroidalQueens.Stability
