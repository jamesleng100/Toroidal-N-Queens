import ToroidalQueens.PointwiseAssembly
import ToroidalQueens.Stability

/-! # Uniform pointwise localization for the toroidal queens residual -/

noncomputable section

namespace ToroidalQueens

open Pointwise

/-- For every sufficiently small fixed degree fraction, all perturbed
inputs enjoy a uniform exponential saving beyond the Gaussian scale. -/
theorem pointwise : PointwiseEstimate := by
  obtain ⟨d,hd,hwin⟩ := windows
  refine ⟨d, hd, ?_⟩
  intro δ hδ hd'
  obtain ⟨η,q,w⟩ := hwin δ hδ hd'
  obtain ⟨κ,hκ,hstab⟩ := stable η w.near_pos
  let γ := min (δ/128) (κ/128)
  have hγ : 0 < γ := by unfold γ; positivity
  obtain ⟨N,hN⟩ := absorb hγ
  refine ⟨γ, hγ, γ, hγ, N, ?_⟩
  intro n inst hn hc z W y hw hb ha
  rw [mul_assoc]
  apply le_trans _ (hN n hn)
  exact assemble (Stability.coprime_two hc) w hγ.le (min_le_left _ _) (min_le_right _ _)
    (hstab n hc) (by
      intro u hu v t hv ht
      exact near_unique hc w.near_pos w.near_small hu hv ht)
    z W y hw hb ha

end ToroidalQueens
