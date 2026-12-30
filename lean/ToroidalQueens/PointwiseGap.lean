import ToroidalQueens.PointwiseSlot
import ToroidalQueens.PointwisePolar

/-!
# The uniform radial and modulus gap

One exponential majorant for the moduli and another for the radii
combine with the Gaussian to give a sum of nonnegative losses.
-/

noncomputable section
open Finset

namespace ToroidalQueens.Pointwise

variable {n : ℕ} [NeZero n] {y W : Label (ZMod n) → ℂ}

/-- The absolute weight of the coefficient integrand. -/
def factor (W y : Label (ZMod n) → ℂ) : ℝ :=
  (∏ i, Real.sqrt (n:ℝ) * ‖W i‖) * Real.exp (-(n:ℝ) * (∑ i, ‖y i‖^2))

theorem factor_nonneg (W y : Label (ZMod n) → ℂ) : 0 ≤ factor W y := by
  unfold factor
  positivity

private theorem product_le (W : Label (ZMod n) → ℂ) :
    (∏ i, Real.sqrt (n:ℝ) * ‖W i‖) ≤
      Real.exp ((∑ d, (mass (fun x => W (d,x)) - 1)) * n) := by
  rw [Fintype.prod_prod_type, sum_mul, Real.exp_sum]
  exact prod_le_prod (fun _ _ => by positivity)
    (fun d _ => prod_mass_le (fun x => W (d,x)))

namespace Polar

variable (p : Polar y)

def loss (d : Fin 4) : ℝ :=
  (p.r d - 1)^2 + p.r d * distFlat (fun x => p.u (d,x)) / 2

def deficit : ℝ := ∑ d, p.loss d

theorem loss_nonneg (d : Fin 4) : 0 ≤ p.loss d :=
  add_nonneg (sq_nonneg _) (div_nonneg
    (mul_nonneg (p.nn d) (distFlat_nonneg _)) (by norm_num))

theorem deficit_nonneg : 0 ≤ p.deficit := sum_nonneg (fun d _ => p.loss_nonneg d)

theorem flat_of_deficit {L κ : ℝ} (hs : L ≤ 1) (hk : L ≤ κ)
    (hl : p.deficit < L/4) : IsFlat κ p.u := by
  intro d
  have hd : p.loss d < L/4 :=
    lt_of_le_of_lt (single_le_sum (f := p.loss) (fun i _ => p.loss_nonneg i) (mem_univ d)) hl
  let D := distFlat (fun x => p.u (d,x))
  have hD : 0 ≤ D := distFlat_nonneg _
  change (p.r d - 1)^2 + p.r d * D / 2 < L/4 at hd
  have hr : 1/2 ≤ p.r d := by
    nlinarith only [hd, hs, mul_nonneg (p.nn d) hD]
  change D < κ
  linarith only [hd, hk, sq_nonneg (p.r d - 1), mul_le_mul_of_nonneg_right hr hD]

private theorem power_le {γ : ℝ} (hγ : 0 ≤ γ) :
    p.V γ ^ n ≤ Real.exp ((∑ d, (p.r d + γ - 1)) * n) := by
  have h : p.V γ ≤ Real.exp (∑ d, (p.r d + γ - 1)) := by
    rw [Real.exp_sum]
    exact prod_le_prod (fun d _ => add_nonneg (p.nn d) hγ)
      (fun d _ => (sub_add_cancel (p.r d + γ) 1).symm.le.trans (Real.add_one_le_exp _))
  rw [mul_comm _ (n:ℝ), Real.exp_nat_mul]
  exact pow_le_pow_left₀ (p.V_nonneg hγ) h _

private theorem mass_fac (d : Fin 4) :
    mass (fun x => y (d,x)) = p.r d * (1 - distFlat (fun x => p.u (d,x)) / 2) := by
  rw [← mass_unit _ (p.unit d)]
  simp only [mass, p.norm_fac, ← mul_sum]
  ring

theorem gap {γ : ℝ} (hγ : 0 ≤ γ)
    (hw : ∀ d, energy (fun x => W (d,x) - y (d,x)) ≤ γ^2) :
    p.V γ ^ n * factor W y ≤ Real.exp ((-4 + 8*γ - p.deficit) * n) := by
  have hs :
      (∑ d, (p.r d + γ - 1)) + (∑ d, (mass (fun x => W (d,x)) - 1)) -
      (∑ d, p.r d^2) ≤ -4 + 8*γ - p.deficit := by
    rw [← sum_add_distrib, ← sum_sub_distrib]
    calc
      _ ≤ ∑ d : Fin 4, (-1 + 2*γ - p.loss d) := by
        apply sum_le_sum
        intro d _
        have h := mass_diff (f := fun x => W (d,x)) (g := fun x => y (d,x)) hγ (hw d)
        rw [p.mass_fac] at h
        unfold loss
        linarith only [h]
      _ = _ := by
        rw [sum_sub_distrib, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul, deficit]
        push_cast
        ring
  unfold factor
  rw [← mul_assoc, p.total_eq]
  calc
    _ ≤ (Real.exp ((∑ d, (p.r d + γ - 1)) * n) *
        Real.exp ((∑ d, (mass (fun x => W (d,x)) - 1)) * n)) *
        Real.exp (-(n:ℝ) * (∑ d, p.r d^2)) :=
      mul_le_mul_of_nonneg_right
        (mul_le_mul (p.power_le hγ) (product_le W) (by positivity) (Real.exp_pos _).le)
        (Real.exp_pos _).le
    _ ≤ _ := by
      rw [← Real.exp_add, ← Real.exp_add, Real.exp_le_exp]
      linarith only [mul_le_mul_of_nonneg_right hs (Nat.cast_nonneg n : 0 ≤ (n:ℝ))]

end Polar

end ToroidalQueens.Pointwise
