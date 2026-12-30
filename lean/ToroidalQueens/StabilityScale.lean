import ToroidalQueens.StabilityMean

/-! # Passage between counting measure and probability measure -/

noncomputable section
open Finset ComplexConjugate

namespace ToroidalQueens.Stability

variable {n : ℕ} [NeZero n]

lemma cast_pos : 0 < (n : ℝ) := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne n)

lemma cast_ne : (n : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne n

lemma root_sq (n : ℕ) : (Real.sqrt (n : ℝ) : ℂ)^2 = (n : ℂ) := by
  rw [← Complex.ofReal_pow, Real.sq_sqrt (Nat.cast_nonneg n), Complex.ofReal_natCast]

lemma root_ne : (Real.sqrt (n : ℝ) : ℂ) ≠ 0 :=
  Complex.ofReal_ne_zero.mpr (Real.sqrt_pos.2 cast_pos).ne'

/-- Normalize a counting-measure vector to an input for the mean. -/
def scale (f : ZMod n → ℂ) (x : ZMod n) : ℂ := (Real.sqrt (n : ℝ) : ℂ) * f x

lemma scale_energy (f : ZMod n → ℂ) :
    av (fun x => ‖scale f x‖^2) = energy f := by
  simp only [av, scale, norm_mul, Complex.norm_of_nonneg (Real.sqrt_nonneg _),
    mul_pow, Real.sq_sqrt (Nat.cast_nonneg n), ← mul_sum, ZMod.card, energy]
  exact mul_div_cancel_left₀ _ cast_pos.ne'

lemma err_scale (f g : ZMod n → ℂ) :
    err (scale f) (scale g) = energy (fun x => f x - g x) := by
  rw [← scale_energy]
  simp only [err, scale, mul_sub]

lemma scale_weighted {w : ZMod n → ℂ} (hw : Uni w)
    {f : ZMod n → ℂ} (hf : energy f = 1) :
    av (fun x => ‖w x * scale f x‖^2) = 1 := by
  simp only [norm_mul, hw _, one_mul, scale_energy, hf]

lemma av_weighted (w f : ZMod n → ℂ) :
    av (fun x => w x * scale f x) = (∑ x, w x * f x) / (Real.sqrt (n : ℝ) : ℂ) := by
  have h (x : ZMod n) : w x * scale f x = (Real.sqrt (n : ℝ) : ℂ) * (w x * f x) := by
    unfold scale
    ring
  simp only [av, h, ← mul_sum, ZMod.card]
  rw [div_eq_div_iff cast_ne root_ne]
  linear_combination (∑ x, w x * f x) * root_sq n

lemma weighted_err {w : ZMod n → ℂ} (hw : Uni w) (f : ZMod n → ℂ) (c : ℂ) :
    err (fun x => w x * scale f x) (fun _ => c) =
      err (scale f) (fun x => c * conj (w x)) := by
  have he (x : ZMod n) : w x * (c * conj (w x)) = c := by
    rw [mul_left_comm, mul_cj (hw x), mul_one]
  rw [← err_mul_left hw (scale f)]
  simp only [he]

lemma weighted_align {w : ZMod n → ℂ} (hw : Uni w)
    {f : ZMod n → ℂ} (hf : energy f = 1)
    {t : ℝ} (h : 1-t ≤ ‖(∑ x, w x * f x) / (Real.sqrt (n : ℝ) : ℂ)‖^2) :
    ∃ c : ℂ, ‖c‖ = 1 ∧ err (scale f) (fun x => c * conj (w x)) ≤ 2*t := by
  rw [← av_weighted] at h
  obtain ⟨c,hc,he⟩ := err_of_av_sq (scale_weighted hw hf) h
  exact ⟨c,hc,(weighted_err hw f c).symm.trans_le he⟩

lemma weighted_lower {w : ZMod n → ℂ} (hw : Uni w)
    {f : ZMod n → ℂ} (hf : energy f = 1) {c : ℂ} (hc : ‖c‖ = 1) :
    1 - err (scale f) (fun x => c * conj (w x)) ≤
      ‖(∑ x, w x * f x) / (Real.sqrt (n : ℝ) : ℂ)‖^2 := by
  rw [← av_weighted, ← weighted_err hw]
  exact av_sq_lower (scale_weighted hw hf) hc

end ToroidalQueens.Stability
