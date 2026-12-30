import ToroidalQueens.PointwiseNetControl
import ToroidalQueens.PointwiseNetSet

/-! # Uniform net for localization in the bounded region -/

noncomputable section
open Finset ComplexConjugate

namespace ToroidalQueens

namespace PNet

open Pointwise

private theorem tolerances {R ε : ℝ} (hR : 0 < R) (hε : 0 < ε) :
    ∃ τ α : ℝ, 0 < τ ∧ 0 < α ∧ α ≤ 1 ∧ 4 * ((4*τ + R*α) * (2*R)^3) ≤ ε := by
  let t := ε / (4 * (2*R)^3)
  have ht : 0 < t := by unfold t; positivity
  let α := min 1 (t / (2*R))
  refine ⟨t/8, α, by positivity, by unfold α; positivity, min_le_left _ _, ?_⟩
  have h : α * (2*R) ≤ t := (le_div_iff₀ (by positivity : 0 < 2*R)).mp (min_le_right _ _)
  calc
    _ = (4*(t/8) + R*α) * (4*(2*R)^3) := by ring
    _ ≤ t * (4*(2*R)^3) := mul_le_mul_of_nonneg_right (by linarith only [h]) (by positivity)
    _ = ε := div_mul_cancel₀ _ (by positivity : 4*(2*R)^3 ≠ 0)

private theorem increments {n m : ℕ} [NeZero n] (hc : n.Coprime 2)
    {R α τ ε : ℝ} (hR : 0 < R) (hα : 0 < α) (hα' : α ≤ 1)
    (hε : 4 * ((4*τ + R*α) * (2*R)^3) ≤ ε)
    (hm : 0 < (m:ℝ)) (hn : (m:ℝ) ≤ n) (he : 320 * (66 * (n:ℝ) / m)^2 / m ≤ α^2)
    {y r : Label (ZMod n) → ℂ} (hy : E y ≤ R^2) (hr : E r ≤ R^2)
    (ht : ∀ s ∈ tests hc m, (∑ i, r i * conj (s i)).re ≤ τ) :
    ‖B (y+r) - B y‖ ≤ ε ∧ ∀ v, ‖A (y+r) v - A y v‖ ≤ ε := by
  have hz : E (y+r) ≤ (2*R)^2 := by linarith only [E_add_le y r,hy,hr]
  have hy' : E y ≤ (2*R)^2 := by nlinarith only [hy]
  have hs (d : Fin 4) := (E_slot_le y d).trans hy'
  have hs' (d : Fin 4) := (E_slot_le (y+r) d).trans hz
  have hform (d : Fin 4) {a b c : ZMod n → ℂ}
      (ha : E a ≤ (2*R)^2) (hb : E b ≤ (2*R)^2) (hc' : E c ≤ (2*R)^2) :
      ‖(turn hc d).form (slot r d) a b c‖ ≤ (4*τ + R*α) * (2*R)^3 := by
    refine norm_form_le _ (by positivity) ha hb hc' hR.le ((E_slot_le r d).trans hr)
      hα.le hα' hm (by rw [ZMod.card]; exact hn) (by rw [ZMod.card]; exact he) ?_
    exact fun w hw => tests_bound hc ht d (.inl w) hw
  constructor
  · rw [B_inc hc]
    exact (four_le (hform 0 (hs' 1) (hs' 2) (hs' 3)) (hform 1 (hs' 2) (hs' 3) (hs 0))
      (hform 2 (hs' 3) (hs 0) (hs 1)) (hform 3 (hs 0) (hs 1) (hs 2))).trans hε
  · intro v
    apply le_trans _ hε
    apply flat_bound (by positivity : 0 ≤ 2*R) hy' hz v
    intro d
    exact (tests_bound hc ht d (.inr v)
      (by rw [vector, E_flat]; norm_num)).trans (le_add_of_nonneg_right (by positivity))

end PNet

open PNet

/-- The net size has arbitrarily small exponential rate, with a fixed
correlation threshold independent of this rate. -/
theorem pointwise_net : PointwiseNet := by
  intro R ε hR hε
  obtain ⟨τ,α,hτ,hα,hα',he⟩ := tolerances hR hε
  refine ⟨τ,hτ,?_⟩
  intro rate hrate
  obtain ⟨N,hN⟩ := schedule hα hrate
  refine ⟨N,?_⟩
  intro n inst hn hc
  have h₂ : n.Coprime 2 :=
    (Nat.coprime_mul_iff_left.mp (show (2*3 : ℕ).Coprime n from hc.symm)).1.symm
  obtain ⟨m,hm,hm',hE,hc'⟩ := hN n hn
  refine ⟨tests h₂ m, tests_zero h₂ m, tests_unit h₂ m, (tests_card h₂ m).trans hc', ?_⟩
  intro y r hy hr ht
  exact increments h₂ hR hα hα' he hm hm' hE hy hr ht

end ToroidalQueens
