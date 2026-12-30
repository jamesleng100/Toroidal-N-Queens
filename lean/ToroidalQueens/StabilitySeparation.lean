import ToroidalQueens.StabilityCharacter
import ToroidalQueens.StabilityScale

/-! # Disjointness of the phase neighborhoods -/

noncomputable section
open ComplexConjugate

namespace ToroidalQueens

variable {n : ℕ} [NeZero n]

namespace Stability

omit [NeZero n] in
lemma coprime_two (h : n.Coprime 6) : n.Coprime 2 := by
  have hc : n.Coprime (2*3) := h
  exact (Nat.coprime_mul_iff_right.mp hc).1

lemma near_chirp {η : ℝ} (hη : 0 < η) (hsmall : η ≤ 1/10)
    {f : ZMod n → ℂ} (hf : energy f = 1)
    {q r q' r' : ZMod n}
    (hv : 1 - η^2 < ‖(∑ x, chirp q r x * f x) / (Real.sqrt (n : ℝ) : ℂ)‖^2)
    (hw : 1 - η^2 < ‖(∑ x, chirp q' r' x * f x) / (Real.sqrt (n : ℝ) : ℂ)‖^2) :
    ∀ x, q*x^2+r*x = q'*x^2+r'*x := by
  obtain ⟨c,hc,he⟩ := weighted_align (chirp_uni q r) hf hv.le
  obtain ⟨d,hd,he'⟩ := weighted_align (chirp_uni q' r') hf hw.le
  have he'' : err (fun x => c * conj (chirp q r x))
      (fun x => d * conj (chirp q' r' x)) < 1/2 := by
    apply lt_of_le_of_lt (err_tri _ (scale f) _)
    rw [err_symm _ (scale f)]
    linarith only [he, he', pow_le_pow_left₀ hη.le hsmall 2]
  rw [← err_conj] at he''
  simp only [map_mul, starRingEnd_self_apply] at he''
  exact chirp_equal ((Complex.norm_conj _).trans hc) ((Complex.norm_conj _).trans hd) he''

end Stability

open Stability

/-- Two near-optimal quadratic directions for a tuple of unit vectors agree. -/
theorem near_unique (hc : n.Coprime 6) {η : ℝ} (hη : 0 < η) (hsmall : η ≤ 1/10)
    {z : Label (ZMod n) → ℂ} (hu : UnitBlocks z)
    {v w : Parameters n} (hv : IsNear η v z) (hw : IsNear η w z) : v = w := by
  apply (phases_bijective (coprime_two hc)).1
  apply Subtype.ext
  apply PhaseTuple.ext
  · exact funext (near_chirp hη hsmall (hu 0)
      (q := -2*v.1) (r := -v.2.1-v.2.2) (q' := -2*w.1) (r' := -w.2.1-w.2.2)
      (hv 0) (hw 0))
  · exact funext (near_chirp hη hsmall (hu 1)
      (q := -2*v.1) (r := -v.2.1+v.2.2) (q' := -2*w.1) (r' := -w.2.1+w.2.2)
      (hv 1) (hw 1))
  · exact funext (near_chirp hη hsmall (hu 2)
      (q := v.1) (r := v.2.1) (q' := w.1) (r' := w.2.1) (hv 2) (hw 2))
  · exact funext (near_chirp hη hsmall (hu 3)
      (q := v.1) (r := v.2.2) (q' := w.1) (r' := w.2.2) (hv 3) (hw 3))

end ToroidalQueens
