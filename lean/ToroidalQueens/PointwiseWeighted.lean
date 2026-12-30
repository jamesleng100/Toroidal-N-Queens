import ToroidalQueens.PointwiseGap
import ToroidalQueens.PointwisePerturb

/-! # The weighted savings for each summand of the residual -/

noncomputable section
open Finset

namespace ToroidalQueens.Pointwise.Polar

variable {n : ℕ} [NeZero n] {z W y : Label (ZMod n) → ℂ} (p : Polar y)
variable {γ δ η q κ : ℝ}

theorem weighted {t : ℂ} {L : ℝ} (hγ : 0 ≤ γ)
    (hw : ∀ d, energy (fun x => W (d,x) - y (d,x)) ≤ γ^2)
    (ht : ‖t‖ ≤ p.V γ ^ n * Real.exp (L*n)) (hl : L + 10*γ ≤ p.deficit) :
    ‖t‖ * factor W y ≤ Real.exp (-(4+2*γ)*n) := by
  calc
    _ ≤ p.V γ ^ n * Real.exp (L*n) * factor W y :=
      mul_le_mul_of_nonneg_right ht (factor_nonneg _ _)
    _ = p.V γ ^ n * factor W y * Real.exp (L*n) := by ring
    _ ≤ Real.exp ((-4 + 8*γ - p.deficit) * n) * Real.exp (L*n) :=
      mul_le_mul_of_nonneg_right (p.gap hγ hw) (Real.exp_pos _).le
    _ ≤ _ := by
      rw [← Real.exp_add, Real.exp_le_exp, ← add_mul]
      exact mul_le_mul_of_nonneg_right (by linarith only [hl]) (Nat.cast_nonneg _)

theorem weighted_tail {t : ℂ} (hγ : 0 ≤ γ) (hs : γ ≤ δ/128)
    (hw : ∀ d, energy (fun x => W (d,x) - y (d,x)) ≤ γ^2)
    (ht : ‖t‖ ≤ p.V γ ^ n * Real.exp ((-δ/4)*n)) :
    ‖t‖ * factor W y ≤ Real.exp (-(4+2*γ)*n) :=
  p.weighted hγ hw ht (by linarith only [hs, hγ, p.deficit_nonneg])

/-- With no phase nearby, either the modulus gap or the tensor gap pays
for the full board power. Stability is needed only in this case. -/
theorem weighted_power (hc : n.Coprime 2) (w : Window δ η q)
    (hγ : 0 ≤ γ) (hs : γ ≤ δ/128) (hk : γ ≤ κ/128)
    (hw : ∀ d, energy (fun x => W (d,x) - y (d,x)) ≤ γ^2)
    (hb : ‖B z - B y‖ ≤ γ^5)
    (hstab : ∀ u : Label (ZMod n) → ℂ, UnitBlocks u →
      1-κ ≤ ‖B u‖ → IsFlat κ u → ∃ v, IsNear η v u)
    (hf : ¬ ∃ v, IsNear η v p.u) :
    ‖B z^n‖ * factor W y ≤ Real.exp (-(4+2*γ)*n) := by
  apply p.weighted hγ hw (p.B_power hγ hb)
  by_cases hl : p.deficit < (128 * γ) / 4
  · have hf' : ‖B p.u‖ < 1 - κ := by
      apply lt_of_not_ge
      intro he
      exact hf (hstab p.u p.unit he
        (p.flat_of_deficit (by linarith only [hs, w.small]) (by linarith only [hk]) hl))
    linarith only [hf', hγ, hk, p.deficit_nonneg]
  · linarith only [hl, hγ, B_unit hc p.unit]

end ToroidalQueens.Pointwise.Polar
