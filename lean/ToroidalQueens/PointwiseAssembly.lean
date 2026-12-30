import ToroidalQueens.PointwiseWeighted
import ToroidalQueens.PointwiseLarge

/-! # Assembly of the estimates for all phases at a fixed order -/

noncomputable section
open Finset MvPolynomial

namespace ToroidalQueens.Pointwise

variable {n : ℕ} [NeZero n] {γ δ η q κ : ℝ}

/-- Erase the unique near phase if it exists and estimate its omitted
tail. When none is near, estimate the full board power separately. -/
theorem assemble (hc : n.Coprime 2) (w : Window δ η q)
    (hγ : 0 ≤ γ) (hs : γ ≤ δ/128) (hk : γ ≤ κ/128)
    (hstab : ∀ u : Label (ZMod n) → ℂ, UnitBlocks u →
      1-κ ≤ ‖B u‖ → IsFlat κ u → ∃ v, IsNear η v u)
    (huniq : ∀ {u : Label (ZMod n) → ℂ}, UnitBlocks u →
      ∀ {v t}, IsNear η v u → IsNear η t u → v = t)
    (z W y : Label (ZMod n) → ℂ)
    (hw : ∀ d, energy (fun x => W (d,x) - y (d,x)) ≤ γ^2)
    (hb : ‖B z - B y‖ ≤ γ^5)
    (ha : ∀ v, ‖A z v - A y v‖ ≤ γ^5) :
    ‖eval z (residual (localPolynomial n ⌊δ * (n:ℝ)⌋₊))‖ * factor W y ≤
      (1 + (n:ℝ)^3) * Real.exp (-(4+2*γ)*n) := by
  obtain ⟨p⟩ := polar y
  let F (v : Parameters n) := part n (A z v) (B z) (initial n ⌊δ * (n:ℝ)⌋₊)
  have far (v : Parameters n) (hv : ¬ IsNear η v p.u) :
      ‖F v‖ * factor W y ≤ Real.exp (-(4+2*γ)*n) :=
    p.weighted_tail hγ hs hw (p.far_bound hc w hγ hs hb (ha v) hv)
  rw [eval_residual]
  change ‖B z ^ n - ∑ v, F v‖ * factor W y ≤ _
  by_cases h : ∃ v, IsNear η v p.u
  · obtain ⟨v,hv⟩ := h
    have he : B z ^ n - ∑ t, F t =
        B z ^ n - F v - ∑ t ∈ univ.erase v, F t := by
      rw [← sum_erase_add univ F (mem_univ v)]
      abel
    rw [he]
    apply phase_sub_le (factor_nonneg _ _) (Real.exp_pos _).le
      (p.weighted_tail hγ hs hw (p.near_bound hc w hγ hs hb (ha v) hv))
    exact fun t ht => far t (fun ht' => (mem_erase.mp ht).1 (huniq p.unit ht' hv))
  · apply phase_sub_le (factor_nonneg _ _) (Real.exp_pos _).le
      (p.weighted_power hc w hγ hs hk hw hb hstab h)
    exact fun v _ => far v (fun hv => h ⟨v,hv⟩)

end ToroidalQueens.Pointwise
