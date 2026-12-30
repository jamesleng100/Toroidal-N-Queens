import ToroidalQueens.HeatGuard
import ToroidalQueens.SharpReduction
import ToroidalQueens.PointwiseNetDefs

/-! # Exponential localization via the comparison theorem -/

noncomputable section
open Finset MvPolynomial
namespace ToroidalQueens.Heat

variable {C γ τ : ℝ} {D : Radius C γ}
variable {n : ℕ} [NeZero n] {S : Finset (Positions n → ℂ)}

theorem Smooth.initial (J : Smooth D τ) (m : ℕ) (hc : n.Coprime 6) (hz : 0 ∈ S)
    (hgood : ∀ y r, energy y ≤ D.R^2 → energy r ≤ D.R^2 →
      (∀ s ∈ S, innerR r s ≤ τ) →
      ‖evolution n (residual (localPolynomial n m)) D.ε 0 y r‖ *
        Real.exp (-(n:ℝ) * energy y) ≤ Real.exp (-(4+4*C+C)*n)) (y r : Positions n → ℂ) :
    ‖evolution n (residual (localPolynomial n m)) D.ε 0 y r‖ *
      Real.exp (-(J.settings n).guard S 0 y r) ≤ Real.exp (-(4+4*C)*n) := by
  have h := coarse_bound hc m D.hε D.small y r
  have hp : 0 ≤ 384 * (energy y + energy r)^4 := by positivity
  by_cases hbig : D.R^2 ≤ energy y + energy r
  · exact compare_power n hp h (D.far _ hbig) (J.guard_bound hz y r)
  have hy : energy y ≤ D.R^2 := by linarith [energy_nn r]
  have hr : energy r ≤ D.R^2 := by linarith [energy_nn y]
  by_cases hsmall : ∀ s ∈ S, innerR r s ≤ τ
  · exact compare_near n (hgood y r hy hr hsmall) (J.guard_near hz y r hy)
  · push_neg at hsmall
    obtain ⟨s,hs,hτ⟩ := hsmall
    exact compare_power n hp h (J.spread_le hy hr) (J.guard_net hs y r hτ.le)

theorem Smooth.extract (J : Smooth D τ) (hC : 0 < C) (hlarge : 4 / (J.σ*C) < n)
    (hz : 0 ∈ S) (hu : ∀ s ∈ S, energy s ≤ 1) (hsize : S.card ≤ Real.exp (J.ν*n))
    (P : Poly n) (hi : ∀ y r, ‖evolution n P D.ε 0 y r‖ *
      Real.exp (-(J.settings n).guard S 0 y r) ≤ Real.exp (-(4+4*C)*n)) :
    ‖functional P‖ ≤ Real.exp (-(4+2*C)*n) := by
  have hh := (J.valid hC hlarge).compare (n:=n) rfl hz hu P (Real.exp_pos _).le hi
  rw [flow_final] at hh
  have hcard : 0 < (S.card:ℝ) := by exact_mod_cast card_pos.mpr (show S.Nonempty from ⟨_,hz⟩)
  have hb := mul_le_mul_of_nonneg_left ((Real.log_le_iff_le_exp hcard).mpr hsize) J.hA.le
  rw [← mul_assoc, J.entropy] at hb
  apply hh.trans
  simp only [settings, ← Real.exp_add, Real.exp_le_exp]
  linarith

theorem Radius.block_error (D : Radius C γ) {y r : Positions n → ℂ}
    (hr : energy r ≤ D.R^2) (d : Fin 4) :
    ToroidalQueens.energy (fun x => arg D.ε y r (d,x) - y (d,x)) ≤ γ^2 := by
  calc
    _ ≤ D.ε^2 * energy r := energy_arg_diff _ y r d
    _ ≤ D.ε^2 * D.R^2 := mul_le_mul_of_nonneg_left hr (sq_nonneg _)
    _ ≤ γ^2 := by
      rw [← mul_pow]
      exact pow_le_pow_left₀ (mul_nonneg D.hε.le D.hR.le) D.near 2

end ToroidalQueens.Heat

namespace ToroidalQueens

open Heat

theorem localization_of_pointwise (hp : PointwiseEstimate) (ht : PointwiseNet) :
    Localization := by
  obtain ⟨d,hd,hp⟩ := hp
  refine ⟨d,hd,fun δ hδ hδ' => ?_⟩
  obtain ⟨b,hb,γ,hγ,N,hp⟩ := hp δ hδ hδ'
  let C := min 1 (b/5)
  have hC : 0 < C := lt_min zero_lt_one (by positivity)
  have hb' : 4+4*C+C ≤ 4+b := by linarith [show C ≤ b/5 from min_le_right ..]
  obtain ⟨D⟩ := radius_exists hC (min_le_left ..) hγ
  obtain ⟨τ,hτ,hnet⟩ := ht D.R (γ^5) D.hR (by positivity)
  obtain ⟨J⟩ := smooth_exists hC D hτ
  obtain ⟨M,hM⟩ := hnet J.ν J.hν
  obtain ⟨K,hK⟩ := exists_nat_gt (4 / (J.σ*C))
  refine ⟨2*C, by positivity, max (max N M) K, ?_⟩
  intro n inst hn hc
  obtain ⟨hNM,hKn⟩ := max_le_iff.mp hn
  obtain ⟨hN,hMn⟩ := max_le_iff.mp hNM
  obtain ⟨S,hz,hu,hs,hS⟩ := hM n hMn hc
  have hk : 4 / (J.σ*C) < n := hK.trans_le (by exact_mod_cast hKn)
  apply J.extract hC hk hz hu hs
  apply J.initial _ hc hz
  intro y r hy hr hsmall
  obtain ⟨h1,h2⟩ := hS y r hy hr hsmall
  have hw := hp n hN hc (y+r) (arg D.ε y r) y (D.block_error hr) h1 h2
  unfold evolution argStar
  rw [flow_initial_norm]
  exact hw.trans (Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_right (neg_le_neg hb')
    (Nat.cast_nonneg n)))

end ToroidalQueens
