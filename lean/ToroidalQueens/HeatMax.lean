import ToroidalQueens.HeatJets

/-! # Necessary conditions at a space-time maximum -/

noncomputable section
open Set Filter Topology

namespace ToroidalQueens.Heat

theorem second_nonpos {f : ℝ → ℝ} {u v : ℝ} (h : J f u v)
    (hm : ∀ t, f t ≤ f 0) : v ≤ 0 := by
  obtain ⟨g, hg, _, hd⟩ := h
  have hmax : IsLocalMax f 0 := Filter.Eventually.of_forall hm
  have hz := hmax.hasDerivAt_eq_zero (hg 0)
  by_contra! hv
  have he := hd.tendsto_slope_zero_right.eventually (Ioi_mem_nhds hv)
  obtain ⟨d, hd', hsub⟩ := mem_nhdsGT_iff_exists_Ioo_subset.mp he
  obtain ⟨x, hx, hgx⟩ := exists_hasDerivAt_eq_slope f g hd'
    (fun t _ => (hg t).continuousAt.continuousWithinAt) (fun t _ => hg t)
  have hp : 0 < x⁻¹ • (g (0+x) - g 0) := hsub hx
  rw [zero_add, hz, sub_zero, smul_eq_mul, hgx] at hp
  exact not_le_of_gt hp (mul_nonpos_of_nonneg_of_nonpos (inv_nonneg.mpr hx.1.le)
    (div_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr (hm d)) (sub_nonneg.mpr hd'.le)))

theorem time_nonneg {f : ℝ → ℝ} {u t : ℝ} (ht : 0 < t)
    (h : HasDerivAt f u t) (hm : ∀ s ∈ Icc 0 t, f s ≤ f t) : 0 ≤ u := by
  apply ge_of_tendsto h.tendsto_slope_zero_left
  filter_upwards [self_mem_nhdsWithin, mem_nhdsWithin_of_mem_nhds
    (Ioi_mem_nhds (neg_neg_of_pos ht))] with r hr hrt
  change r < 0 at hr
  change -t < r at hrt
  rw [smul_eq_mul]
  exact mul_nonneg_of_nonpos_of_nonpos (inv_nonpos.mpr hr.le)
    (sub_nonpos.mpr (hm _ ⟨by linarith, by linarith⟩))

end ToroidalQueens.Heat
