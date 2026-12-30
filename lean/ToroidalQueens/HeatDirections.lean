import ToroidalQueens.HeatProjection

/-! # Tangent directions realizing the required covariance -/

noncomputable section
open Finset ComplexConjugate
namespace ToroidalQueens.Heat

variable {ι : Type}

abbrev Pair (ι : Type) := ι ⊕ ι
abbrev Idx (ι : Type) := Pair ι ⊕ Pair ι

def rot (x : ι → ℂ) (i : ι) : ℂ := Complex.I * x i

def pairs (P : ι → ι → ℂ) : Pair ι → ι → ℂ := Sum.elim P (fun j => rot (P j))

def mass (ε : ℝ) : Idx ι → ℝ := Sum.elim (fun _ => 1) (fun _ => ε⁻¹)

variable [Fintype ι] [DecidableEq ι]

def mainDir (v : ι → ℂ) : Idx ι → ι → ℂ :=
  Sum.elim (pairs (proj v)) (fun _ => 0)

def restDir (v : ι → ℂ) : Idx ι → ι → ℂ :=
  Sum.elim (fun _ => 0) (pairs (comp v))

def xDir (v : ι → ℂ) (a : Idx ι) := mainDir v a + restDir v a
def wDir (v : ι → ℂ) (ε : ℝ) (a : Idx ι) := argStar ε (mainDir v a) (restDir v a)

private theorem cancel (x y : ℂ) : x*y + Complex.I*x*(Complex.I*y) = 0 := by
  calc
    _ = (1 + Complex.I^2) * x*y := by ring
    _ = 0 := by simp

private theorem contract (x y : ℂ) :
    x*conj y + Complex.I*x*conj (Complex.I*y) = 2 * (x*conj y) := by
  simp only [map_mul, Complex.conj_I]
  linear_combination -x * conj y * Complex.I_sq

theorem xx_sum (v : ι → ℂ) (ε : ℝ) (i k : ι) :
    ∑ j, (mass ε j : ℂ) * xDir v j i * xDir v j k = 0 := by
  simp only [Fintype.sum_sum_type, mass, xDir, mainDir, restDir, pairs, rot, Sum.elim_inl,
    Sum.elim_inr, add_zero, zero_add, Complex.ofReal_one, one_mul, ← sum_add_distrib]
  refine sum_eq_zero fun j _ => ?_
  rw [cancel, zero_add, mul_assoc, mul_assoc, ← mul_add, cancel, mul_zero]

theorem ww_sum (v : ι → ℂ) (ε : ℝ) (i k : ι) :
    ∑ j, (mass ε j : ℂ) * wDir v ε j i * wDir v ε j k = 0 := by
  simp only [Fintype.sum_sum_type, mass, wDir, mainDir, restDir, pairs, rot, Sum.elim_inl,
    Sum.elim_inr, argStar, arg, Pi.zero_apply, mul_zero, add_zero, zero_add,
    Complex.ofReal_one, one_mul, ← sum_add_distrib]
  refine sum_eq_zero fun j _ => ?_
  have h (x y : ℂ) :
      conj x * conj y + conj (Complex.I * x) * conj (Complex.I * y) = 0 := by
    rw [← map_mul, ← map_mul, ← map_add, cancel, map_zero]
  rw [h, zero_add, mul_assoc, mul_assoc, ← mul_add]
  rw [mul_left_comm (ε:ℂ) Complex.I, mul_left_comm (ε:ℂ) Complex.I, h, mul_zero]

theorem xw_sum (v : ι → ℂ) (ε : ℝ) (hε : 0 < ε) (i k : ι) :
    ∑ j, (mass ε j : ℂ) * xDir v j i * wDir v ε j k = if i=k then 2 else 0 := by
  simp only [Fintype.sum_sum_type, mass, wDir, xDir, mainDir, restDir, pairs, rot,
    Sum.elim_inl, Sum.elim_inr, add_zero, zero_add, argStar, arg, Pi.zero_apply, mul_zero,
    Complex.ofReal_one, one_mul, ← sum_add_distrib]
  have hc := Complex.ofReal_ne_zero.mpr hε.ne'
  have h (x y : ℂ) : ((ε⁻¹ : ℝ):ℂ) * x * conj ((ε:ℂ)*y) = x * conj y := by
    rw [map_mul, Complex.conj_ofReal, Complex.ofReal_inv]
    field_simp
    ring
  simp_rw [h, contract, ← mul_add, ← mul_sum, sum_add_distrib, covariance]
  split <;> norm_num

def tangent (v : ι → ℂ) (ε : ℝ) (hε : 0 < ε) : Frame ι (Idx ι) where
  μ := mass ε
  nonneg := by rintro (a|a) <;> simp [mass, hε.le]
  x := xDir v
  w := wDir v ε
  xx := xx_sum v ε
  ww := ww_sum v ε
  xw := xw_sum v ε hε

omit [Fintype ι] [DecidableEq ι] in
theorem line_add (y r Y R : ι → ℂ) (t : ℝ) :
    line y Y t + line r R t = line (y+r) (Y+R) t := by
  funext i
  simp only [line, Pi.add_apply]
  ring

omit [Fintype ι] [DecidableEq ι] in
theorem line_arg (ε : ℝ) (y r Y R : ι → ℂ) (t : ℝ) :
    argStar ε (line y Y t) (line r R t) = line (argStar ε y r) (argStar ε Y R) t := by
  funext i
  simp only [line, argStar, arg, map_add, map_mul, Complex.conj_ofReal]
  ring

end ToroidalQueens.Heat
