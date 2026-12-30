import ToroidalQueens.HeatPartition
import ToroidalQueens.HeatPrinciple

/-!
# A strict supersolution

The Gaussian on the first variable solves the gradient term exactly. The
second variable is penalized by a quadratic and a smooth maximum of linear
functionals. The diffusion in that variable is tangent to the penalty.
-/

noncomputable section
open Finset Set

namespace ToroidalQueens.Heat

structure Params where
  n : ℝ
  c : ℝ
  b : ℝ
  A : ℝ
  L : ℝ
  σ : ℝ
  ε : ℝ

namespace Params
variable (p : Params) {ι : Type} [Fintype ι]

def rate (t : ℝ) := p.n / (1 + p.σ - t)

def guard (S : Finset (ι → ℂ)) : Barrier ι :=
  fun t y r => p.c*t + p.rate t * energy y + p.b * energy r +
    p.A * Real.log (partition S p.L r)

structure Valid (d : ℕ) : Prop where
  hn : 0 < p.n
  hc : 0 ≤ p.c
  hb : 0 < p.b
  hA : 0 ≤ p.A
  hσ : 0 < p.σ
  hε : 0 < p.ε
  budget : 4 * (p.n / p.σ) + p.ε⁻¹ * (4*p.b*d + p.A*p.L^2) < 4*p.n*p.c

variable {p} {S : Finset (ι → ℂ)} {t : ℝ} {d : ℕ}

theorem Valid.denom (h : p.Valid d) (ht : t ≤ 1) : 0 < 1 + p.σ - t := by
  linarith [h.hσ]

theorem Valid.rate_pos (h : p.Valid d) (ht : t ≤ 1) : 0 < p.rate t :=
  div_pos h.hn (h.denom ht)

theorem Valid.rate_ub (h : p.Valid d) (ht : t ≤ 1) : p.rate t ≤ p.n / p.σ :=
  div_le_div_of_nonneg_left h.hn.le h.hσ (by linarith)

theorem Valid.rate_lb (h : p.Valid d) (ht : t ∈ Icc (0:ℝ) 1) :
    p.n / (1+p.σ) ≤ p.rate t :=
  div_le_div_of_nonneg_left h.hn.le (h.denom ht.2) (by linarith [ht.1])

theorem Valid.guard_coercive (h : p.Valid d) (hs : 0 ∈ S) : Coercive (p.guard S) := by
  let a := min (p.n / (1+p.σ)) p.b
  have ha : 0 < a := lt_min (div_pos h.hn (by linarith [h.hσ])) h.hb
  refine ⟨a,ha,2*a,fun t ht y r => ?_⟩
  have h1 : a ≤ p.rate t := (min_le_left ..).trans (h.rate_lb ht)
  have h2 : a ≤ p.b := min_le_right ..
  unfold radius guard
  linarith [mul_le_mul_of_nonneg_right h1 (energy_nn y),
    mul_le_mul_of_nonneg_right h2 (energy_nn r), mul_nonneg h.hc ht.1,
    mul_nonneg h.hA (log_nn hs p.L r)]

theorem Valid.time_deriv (h : p.Valid d) (ht : t ≤ 1) (S : Finset (ι → ℂ)) (y r : ι → ℂ) :
    HasDerivAt (fun s => p.guard S s y r) (p.c + p.rate t ^ 2 / p.n * energy y) t := by
  have hD := h.denom ht
  have hN := h.hn
  have hx : HasDerivAt p.rate (p.rate t ^ 2 / p.n) t := by
    refine ((hasDerivAt_const t p.n).div ((hasDerivAt_id' t).const_sub (1+p.σ))
      hD.ne').congr_deriv ?_
    unfold rate
    field_simp
    ring
  refine (((((hasDerivAt_id' t).const_mul p.c).add (hx.mul_const (energy y))).add_const
    (p.b * energy r)).add_const (p.A * Real.log (partition S p.L r))).congr_deriv ?_
  ring

def slope (p : Params) (S : Finset (ι → ℂ)) (t : ℝ) (y r Y R : ι → ℂ) :=
  2 * p.rate t * innerR Y y + innerR R (grad S p.b p.A p.L r)

def bend (p : Params) (S : Finset (ι → ℂ)) (t : ℝ) (r Y R : ι → ℂ) :=
  2 * p.rate t * energy Y + 2 * p.b * energy R +
    p.A * (p.L^2 * spread S p.L r R - (p.L * moment S p.L r R)^2)

theorem spatial (p : Params) (hs : S.Nonempty) (t : ℝ) (y r Y R : ι → ℂ) :
    J (fun h => p.guard S t (line y Y h) (line r R h))
      (p.slope S t y r Y R) (p.bend S t r Y R) := by
  apply ((((J.const (p.c*t)).add ((J.energy_line y Y).scale (p.rate t))).add
    ((J.energy_line r R).scale p.b)).add ((J.partition_log hs p.L r R).scale p.A)).congr
  · rw [slope, grad_inner]
    ring
  · unfold bend
    ring

def traceTerm (p : Params) (S : Finset (ι → ℂ)) (t : ℝ) (y r Y R : ι → ℂ) :=
  p.bend S t r Y R + (p.slope S t y r Y R)^2

theorem spatial_exp (p : Params) (hs : S.Nonempty) (t : ℝ) (y r Y R : ι → ℂ) :
    J (fun h => Real.exp (p.guard S t (line y Y h) (line r R h)))
      (Real.exp (p.guard S t y r) * p.slope S t y r Y R)
      (Real.exp (p.guard S t y r) * p.traceTerm S t y r Y R) := by
  simpa only [line_zero, traceTerm] using (p.spatial hs t y r Y R).exp

end Params
end ToroidalQueens.Heat
