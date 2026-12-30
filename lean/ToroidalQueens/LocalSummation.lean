import ToroidalQueens.LocalSeries
import ToroidalQueens.LocalChoose

/-!
# Passing from fixed degrees to a proportional cutoff

The dominating function has a finite initial part and a geometric tail.
All convergence is along positive odd orders.
-/

noncomputable section
open Function Finset Filter
open scoped Classical Topology

namespace ToroidalQueens.Local

def cut (δ : ℝ) (N : OddOrder) : ℕ := ⌊δ * (N.val : ℝ)⌋₊

theorem eventually_cut {δ : ℝ} (hδ : 0 < δ) (m : ℕ) :
    ∀ᶠ N in growing, m ≤ cut δ N := by
  filter_upwards [eventually_real (m / δ)] with N h
  exact Nat.le_floor ((div_le_iff₀' hδ).mp h)

theorem summed_limit {δ C : ℝ} (R : ℕ) (hδ : 0 < δ) (hC : 0 ≤ C)
    (f : OddOrder → ℕ → ℝ)
    (hlim : ∀ m, Tendsto (fun N => f N m) growing (𝓝 (coefficient m)))
    (hbasic : ∀ N m, m ≤ cut δ N → |f N m| ≤ C^m)
    (hgeo : ∀ N m, m ≤ cut δ N → R ≤ m → |f N m| ≤ (1/2 : ℝ)^m) :
    Tendsto (fun N => ∑ m ∈ range (cut δ N + 1), f N m) growing
      (𝓝 (Real.exp (-(3 : ℝ)/2))) := by
  let g := fun N m => if m ≤ cut δ N then f N m else 0
  let b := fun m : ℕ => (if m < R then C^m else 0) + (1/2 : ℝ)^m
  have hb : Summable b := by
    have h₁ : Summable (fun m : ℕ => if m < R then C^m else 0) := by
      apply summable_of_ne_finset_zero (s := range R)
      exact fun m hm => if_neg (mt mem_range.mpr hm)
    exact h₁.add (summable_geometric_of_lt_one (by norm_num) (by norm_num))
  have hg (m : ℕ) : Tendsto (fun N => g N m) growing (𝓝 (coefficient m)) := by
    refine (hlim m).congr' ?_
    filter_upwards [eventually_cut hδ m] with N hN
    exact (if_pos hN).symm
  have hbound (N : OddOrder) (m : ℕ) : ‖g N m‖ ≤ b m := by
    rw [Real.norm_eq_abs]
    unfold g b
    by_cases hm : m ≤ cut δ N
    · rw [if_pos hm]
      by_cases hl : m < R
      · rw [if_pos hl]
        exact (hbasic N m hm).trans (le_add_of_nonneg_right (by positivity))
      · rw [if_neg hl, zero_add]
        exact hgeo N m hm (le_of_not_gt hl)
    · rw [if_neg hm,abs_zero]
      split_ifs <;> positivity
  have ht := tendsto_tsum_of_dominated_convergence (f := g) (g := coefficient)
    hb hg (Eventually.of_forall hbound)
  rw [coefficient_sum] at ht
  refine ht.congr' (Eventually.of_forall fun N => ?_)
  have hs : (∑' m, g N m) = ∑ m ∈ range (cut δ N + 1), g N m := by
    apply tsum_eq_sum
    intro m hm
    exact if_neg (fun h => hm (mem_range.mpr (Nat.lt_succ_of_le h)))
  refine hs.trans (sum_congr rfl fun m hm => ?_)
  exact if_pos (Nat.le_of_lt_succ (mem_range.mp hm))

end ToroidalQueens.Local
