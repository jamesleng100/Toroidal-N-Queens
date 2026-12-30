import ToroidalQueens.PointwisePolar
import ToroidalQueens.PointwiseNear
import ToroidalQueens.PointwiseTails

/-!
# Lifting the unit-input bounds to perturbed arguments

The product of the radii enlarged by γ absorbs all absolute errors, even
if some input radii vanish.
-/

noncomputable section
open Finset

namespace ToroidalQueens.Pointwise.Polar

variable {n : ℕ} [NeZero n] {z y : Label (ZMod n) → ℂ} (p : Polar y)
variable {γ δ η q : ℝ}

private theorem perturb {x y' t : ℂ} {α ε : ℝ} (hγ : 0 ≤ γ)
    (he : ‖y'‖ = (∏ d, p.r d) * ‖t‖) (ht : ‖t‖ ≤ α) (hx : ‖x - y'‖ ≤ ε * p.V γ) :
    ‖x‖ ≤ (α + ε) * p.V γ := by
  have h : ‖x‖ ≤ ‖y'‖ + ‖x - y'‖ := by
    simpa only [show y' + (x-y') = x by abel] using norm_add_le y' (x-y')
  rw [he, mul_comm] at h
  rw [add_mul]
  exact h.trans (add_le_add
    (mul_le_mul ht (p.prod_le_V hγ) (prod_nonneg fun d _ => p.nn d)
      ((norm_nonneg t).trans ht)) hx)

theorem B_perturb (hγ : 0 ≤ γ) (hb : ‖B z - B y‖ ≤ γ^5) :
    ‖B z‖ ≤ (‖B p.u‖ + γ) * p.V γ :=
  p.perturb hγ p.norm_B le_rfl (hb.trans (p.error_le hγ))

theorem A_perturb (hγ : 0 ≤ γ) {v : Parameters n} (ha : ‖A z v - A y v‖ ≤ γ^5) :
    ‖A z v‖ ≤ (1 + γ) * p.V γ :=
  p.perturb hγ (p.norm_A v) (A_unit p.unit v) (ha.trans (p.error_le hγ))

theorem B_power (hγ : 0 ≤ γ) (hb : ‖B z - B y‖ ≤ γ^5) :
    ‖B z ^ n‖ ≤ p.V γ ^ n * Real.exp ((‖B p.u‖ - 1 + γ) * n) := by
  rw [norm_pow, mul_comm _ (n:ℝ), Real.exp_nat_mul, ← mul_pow]
  apply pow_le_pow_left₀ (norm_nonneg _)
  rw [mul_comm (p.V γ)]
  exact (p.B_perturb hγ hb).trans (mul_le_mul_of_nonneg_right
    ((show ‖B p.u‖ + γ = ‖B p.u‖ - 1 + γ + 1 by ring).le.trans
      (Real.add_one_le_exp _)) (p.V_nonneg hγ))

theorem far_bound (hc : n.Coprime 2) (w : Window δ η q)
    (hγ : 0 ≤ γ) (hs : γ ≤ δ/128) (hb : ‖B z - B y‖ ≤ γ^5)
    {v : Parameters n} (ha : ‖A z v - A y v‖ ≤ γ^5) (hv : ¬ IsNear η v p.u) :
    ‖part n (A z v) (B z) (initial n ⌊δ * (n:ℝ)⌋₊)‖ ≤
      p.V γ ^ n * Real.exp ((-δ/4)*n) := by
  apply low_bound w (p.V_nonneg hγ) hs
  · exact p.perturb hγ (p.norm_A v) (A_far p.unit hv) (ha.trans (p.error_le hγ))
  · calc
      _ ≤ ‖B z‖ + ‖A z v‖ := norm_sub_le _ _
      _ ≤ (‖B p.u‖ + γ) * p.V γ + (1 + γ) * p.V γ :=
        add_le_add (p.B_perturb hγ hb) (p.A_perturb hγ ha)
      _ ≤ _ := by
        rw [← add_mul]
        exact mul_le_mul_of_nonneg_right
          (by linarith only [B_unit hc p.unit, hs, w.small]) (p.V_nonneg hγ)

theorem near_bound (hc : n.Coprime 2) (w : Window δ η q)
    (hγ : 0 ≤ γ) (hs : γ ≤ δ/128) (hb : ‖B z - B y‖ ≤ γ^5)
    {v : Parameters n} (ha : ‖A z v - A y v‖ ≤ γ^5) (hv : IsNear η v p.u) :
    ‖B z^n - part n (A z v) (B z) (initial n ⌊δ * (n:ℝ)⌋₊)‖ ≤
      p.V γ ^ n * Real.exp ((-δ/4)*n) := by
  apply high_bound w (p.V_nonneg hγ) hs (p.A_perturb hγ ha)
  apply p.perturb hγ (p.norm_sub v) (B_sub_A_near hc w.near_pos.le p.unit hv)
  rw [show B z - A z v - (B y - A y v) = B z - B y - (A z v - A y v) by abel]
  exact (norm_sub_le _ _).trans ((add_le_add hb ha).trans (by linarith only [p.error_le hγ]))

end ToroidalQueens.Pointwise.Polar
