import ToroidalQueens.PointwiseNetDefs

/-! # Euclidean algebra for the finite sampling argument -/

noncomputable section
open Finset ComplexConjugate

namespace ToroidalQueens.PNet

variable {I J : Type} [Fintype I] [Fintype J]

def E (u : I → ℂ) : ℝ := ∑ i, ‖u i‖^2

def dot (u v : I → ℂ) : ℝ := ∑ i, (u i * conj (v i)).re

theorem E_nn (u : I → ℂ) : 0 ≤ E u := sum_nonneg fun _ _ => sq_nonneg _

theorem E_coord (u : I → ℂ) (i : I) : ‖u i‖^2 ≤ E u :=
  single_le_sum (f := fun j => ‖u j‖^2) (fun _ _ => sq_nonneg _) (mem_univ i)

@[simp] theorem E_zero : E (0 : I → ℂ) = 0 := by simp [E]

theorem E_scale (u : I → ℂ) (a : ℂ) : E (a • u) = ‖a‖^2 * E u := by
  simp only [E, Pi.smul_apply, smul_eq_mul, norm_mul, mul_pow, mul_sum]

theorem E_add (u v : I → ℂ) : E (u+v) = E u + E v + 2 * dot v u := by
  rw [add_comm u v]
  simp only [E, dot, Pi.add_apply, Complex.sq_norm, Complex.normSq_add,
    sum_add_distrib, ← mul_sum]
  ring

theorem E_neg (u : I → ℂ) : E (-u) = E u := by simp only [E, Pi.neg_apply, norm_neg]

theorem E_add_le (u v : I → ℂ) : E (u+v) ≤ 2 * E u + 2 * E v := by
  simp only [E, mul_sum, ← sum_add_distrib, Pi.add_apply]
  refine sum_le_sum fun i _ => ?_
  exact (pow_le_pow_left₀ (norm_nonneg _) (norm_add_le _ _) 2).trans
    (by nlinarith only [sq_nonneg (‖u i‖ - ‖v i‖)])

theorem E_sub_le (u v : I → ℂ) : E (u-v) ≤ 2 * E u + 2 * E v := by
  rw [sub_eq_add_neg, ← E_neg v]
  exact E_add_le u (-v)

theorem dot_add (u v w : I → ℂ) : dot (u+v) w = dot u w + dot v w := by
  simp only [dot, Pi.add_apply, add_mul, Complex.add_re, sum_add_distrib]

theorem dot_scale (u v : I → ℂ) (r : ℝ) : dot ((r:ℂ) • u) v = r * dot u v := by
  simp only [dot, Pi.smul_apply, smul_eq_mul, mul_assoc, Complex.re_ofReal_mul, mul_sum]

theorem eval_le (u v : I → ℂ) :
    ‖∑ i, u i * v i‖^2 ≤ E u * E v := by
  apply le_trans _ (sum_mul_sq_le_sq_mul_sq univ (fun i => ‖u i‖) (fun i => ‖v i‖))
  apply pow_le_pow_left₀ (norm_nonneg _)
  simpa only [norm_mul] using norm_sum_le univ (fun i => u i * v i)

/-- A matrix specified by columns indexed by the input coordinates. -/
def act (M : I → J → ℂ) (a : I → ℂ) : J → ℂ := fun j => ∑ i, a i * M i j

def HS (M : I → J → ℂ) : ℝ := ∑ i, E (M i)

theorem dot_act (M : I → J → ℂ) (a : I → ℂ) (v : J → ℂ) :
    dot (act M a) v = ∑ i, dot (a i • M i) v := by
  simp only [act, dot, sum_mul, Complex.re_sum, Pi.smul_apply, smul_eq_mul]
  rw [sum_comm]

omit [Fintype J] in
theorem act_add (M : I → J → ℂ) (a b : I → ℂ) :
    act M (a+b) = act M a + act M b := by
  funext j
  simp only [act, Pi.add_apply, add_mul, sum_add_distrib]

omit [Fintype J] in
theorem act_scale (M : I → J → ℂ) (a : I → ℂ) (t : ℂ) :
    act M (t • a) = t • act M a := by
  funext j
  simp only [act, Pi.smul_apply, smul_eq_mul, mul_assoc, mul_sum]

omit [Fintype J] in
theorem act_zero (M : I → J → ℂ) : act M 0 = 0 := by
  funext j
  simp [act]

omit [Fintype J] in
theorem act_sum {K : Type} [Fintype K] (M : I → J → ℂ) (a : K → I → ℂ) :
    act M (∑ k, a k) = ∑ k, act M (a k) := by
  funext j
  simp only [act, sum_apply, sum_mul]
  rw [sum_comm]

end ToroidalQueens.PNet
