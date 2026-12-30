import ToroidalQueens.HeatDirections

/-! # Differentiation of the quadratic weights -/

noncomputable section
open Finset ComplexConjugate
namespace ToroidalQueens.Heat
variable {ι : Type} [Fintype ι]

def innerR (x y : ι → ℂ) : ℝ := (dot x y).re

theorem dot_line (x d y : ι → ℂ) (h : ℝ) :
    dot (line x d h) y = dot x y + (h:ℂ) * dot d y := by
  simp only [dot, line, add_mul, sum_add_distrib, mul_assoc, mul_sum]

theorem innerR_line (x d y : ι → ℂ) (h : ℝ) :
    innerR (line x d h) y = innerR x y + h * innerR d y := by
  simp [innerR, dot_line, Complex.mul_re]

theorem dot_rot (x y : ι → ℂ) : dot (rot x) y = Complex.I * dot x y := by
  simp only [rot, dot, mul_assoc, mul_sum]

@[simp] theorem dot_zero (y : ι → ℂ) : dot 0 y = 0 := by simp [dot]
@[simp] theorem innerR_zero (y : ι → ℂ) : innerR 0 y = 0 := by simp [innerR]
@[simp] theorem energy_zero : energy (0 : ι → ℂ) = 0 := by simp [energy]
@[simp] theorem energy_rot (x : ι → ℂ) : energy (rot x) = energy x := by
  simp [energy, rot]

theorem innerR_pair (x y : ι → ℂ) :
    innerR x y ^ 2 + innerR (rot x) y ^ 2 = ‖dot x y‖^2 := by
  rw [innerR, innerR, dot_rot, Complex.I_mul_re, neg_sq, ← Complex.normSq_eq_norm_sq]
  simp only [Complex.normSq_apply, sq]

theorem J.conj_of {f : ℝ → ℂ} {u v : ℂ} (h : J f u v) :
    J (fun t => conj (f t)) (conj u) (conj v) := by
  obtain ⟨F,hF,rfl,hd⟩ := h
  exact ⟨fun t => conj (F t), fun t => (hF t).star, rfl, hd.star⟩

theorem J.inner (x d y : ι → ℂ) :
    J (fun h => innerR (line x d h) y) (innerR d y) 0 := by
  simp only [innerR, dot_line]
  exact (J.affine _ _).re

private theorem J.square (x d : ℂ) :
    J (fun h : ℝ => ‖x+(h:ℂ)*d‖^2) (2*(d*conj x).re) (2*‖d‖^2) := by
  have H := ((J.affine x d).mul (J.affine x d).conj_of).re
  have h (z : ℂ) : (z * conj z).re = ‖z‖^2 := by
    rw [Complex.mul_conj, Complex.ofReal_re, Complex.normSq_eq_norm_sq]
  simp only [h, Complex.ofReal_zero, zero_mul, add_zero, mul_zero, mul_assoc,
    Complex.add_re, Complex.mul_re, Complex.conj_re, Complex.conj_im] at H
  apply H.congr
  · simp [Complex.mul_re]; ring
  · simp [Complex.mul_re, Complex.normSq_apply, ← Complex.normSq_eq_norm_sq]
    <;> ring

theorem J.energy_line (x d : ι → ℂ) :
    J (fun h => energy (line x d h)) (2 * innerR d x) (2 * energy d) := by
  simp only [energy, innerR, dot, Complex.re_sum, mul_sum]
  apply J.sum
  exact fun i _ => J.square (x i) (d i)

theorem sum_pair_energy (P : ι → ι → ℂ) :
    ∑ j, energy (pairs P j) = 2 * ∑ j, energy (P j) := by
  simp [Fintype.sum_sum_type, pairs, two_mul]

theorem sum_pair_inner (P : ι → ι → ℂ) (x : ι → ℂ) :
    ∑ j, innerR (pairs P j) x ^ 2 = ∑ j, ‖dot (P j) x‖ ^ 2 := by
  simp only [Fintype.sum_sum_type, pairs, Sum.elim_inl, Sum.elim_inr, ← sum_add_distrib,
    innerR_pair]

variable [DecidableEq ι]

theorem comp_orthogonal (v : ι → ℂ) (j : Pair ι) : innerR (pairs (comp v) j) v = 0 := by
  rcases j with j|j <;> simp [innerR, pairs, dot_rot, dot_comp]

end ToroidalQueens.Heat
