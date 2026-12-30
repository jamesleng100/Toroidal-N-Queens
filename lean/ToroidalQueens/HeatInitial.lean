import ToroidalQueens.HeatCompare
import ToroidalQueens.HeatUniform
import ToroidalQueens.PointwiseLarge

/-! # Initial data for the heat comparison -/

noncomputable section
open Finset MvPolynomial
namespace ToroidalQueens.Heat

variable {n : ℕ} [NeZero n] {ι : Type} [Fintype ι]

theorem energy_arg {ε : ℝ} (h : 0 ≤ ε) (h' : ε ≤ 1) (y r : ι → ℂ) :
    energy (arg ε y r) ≤ 2 * (energy y + energy r) := by
  simp only [energy, ← sum_add_distrib, mul_sum]
  refine sum_le_sum fun i _ => ?_
  have he : ‖(ε:ℂ)*r i‖ ≤ ‖r i‖ := by
    rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg h]
    exact mul_le_of_le_one_left (norm_nonneg _) h'
  unfold arg
  have hb := (norm_add_le (y i) _).trans (add_le_add le_rfl he)
  exact (pow_le_pow_left₀ (norm_nonneg _) hb 2).trans (by nlinarith [sq_nonneg (‖y i‖ - ‖r i‖)])

theorem energy_arg_diff (ε : ℝ) (y r : Positions n → ℂ) (d : Fin 4) :
    ToroidalQueens.energy (fun x => arg ε y r (d,x) - y (d,x)) ≤ ε^2 * energy r := by
  simp only [arg, add_sub_cancel_left, ToroidalQueens.energy, norm_mul, Complex.norm_real,
    Real.norm_eq_abs, mul_pow, sq_abs, ← mul_sum]
  unfold energy
  rw [Fintype.sum_prod_type]
  exact mul_le_mul_of_nonneg_left (single_le_sum (f := fun j => ∑ x, ‖r (j,x)‖^2)
    (fun _ _ => sum_nonneg fun _ _ => sq_nonneg _) (mem_univ d)) (sq_nonneg _)

theorem coarse_bound (hc : n.Coprime 6) (m : ℕ) {ε : ℝ} (hε : 0 < ε) (hε' : ε ≤ 1)
    (y r : Positions n → ℂ) :
    ‖evolution n (residual (localPolynomial n m)) ε 0 y r‖ ≤
      (384 * (energy y + energy r)^4)^n := by
  have hc2 : n.Coprime 2 := hc.of_dvd_right (by decide)
  let D := energy y + energy r
  have hz : energy (y+r) ≤ 2*D := by
    have h : arg 1 y r = y + r := by funext i; simp [arg]
    rw [← h]
    exact energy_arg zero_le_one le_rfl y r
  have hw : energy (arg ε y r) ≤ 2*D := energy_arg hε.le hε' y r
  have hD : 0 ≤ D := add_nonneg (energy_nn y) (energy_nn r)
  have ht := mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ (energy_nn _) hz 2) (by norm_num : (0:ℝ) ≤ 3)
  have h1 := (residual_le hc2 m (y+r)).trans
    (mul_le_mul (count_power n) (pow_le_pow_left₀ (by positivity) ht n)
      (by positivity) (by positivity))
  have h2 := (prod_sqrt_norm_le (arg ε y r)).trans
    (pow_le_pow_left₀ (energy_nn _) hw (2*n))
  unfold evolution argStar
  rw [flow_initial_norm]
  refine (mul_le_mul h1 h2 (prod_nonneg fun _ _ => by positivity)
    ((norm_nonneg _).trans h1)).trans_eq ?_
  rw [← mul_pow, pow_mul, ← mul_pow]
  congr 1
  unfold D
  ring

variable {C γ τ : ℝ} {D : Radius C γ}

def Smooth.settings (J : Smooth D τ) (n : ℕ) : Params :=
  ⟨n,C*n,D.β*n,J.A,J.L*n,J.σ,D.ε⟩

theorem Smooth.valid (J : Smooth D τ) (hC : 0 < C) (hn : 4 / (J.σ*C) < n) :
    (J.settings n).Valid (Fintype.card (Positions n)) := by
  rw [size]
  have hn' : 0 < (n:ℝ) := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne n)
  exact ⟨hn', mul_nonneg hC.le hn'.le, mul_pos D.hβ hn', J.hA.le, J.hσ, D.hε,
    J.valid_budget hC hn⟩

theorem Smooth.spread_le (J : Smooth D τ) {y r : Positions n → ℂ}
    (hy : energy y ≤ D.R^2) (hr : energy r ≤ D.R^2) :
    384 * (energy y + energy r)^4 * Real.exp (4+4*C) ≤ Real.exp (J.A*J.L*τ) := by
  apply le_trans _ J.penalty
  exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ (add_nonneg (energy_nn _) (energy_nn _)) (by linarith) 4)
    (by norm_num)) (Real.exp_pos _).le

end ToroidalQueens.Heat
