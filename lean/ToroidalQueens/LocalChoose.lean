import ToroidalQueens.LocalGeometry

/-! # Binomial normalization and limits along odd orders -/

noncomputable section
open Function Finset Filter
open scoped Classical Topology

namespace ToroidalQueens.Local

abbrev OddOrder := {n : ℕ // 0 < n ∧ n.Coprime 2}

instance (N : OddOrder) : NeZero N.val := ⟨N.property.1.ne'⟩

def growing : Filter OddOrder := Filter.comap Subtype.val atTop

theorem grows : Tendsto (fun N : OddOrder => N.val) growing atTop := tendsto_comap

theorem eventually_real (b : ℝ) : ∀ᶠ N in growing, b ≤ (N.val : ℝ) := by
  obtain ⟨k,hk⟩ := exists_nat_gt b
  filter_upwards [grows.eventually (eventually_ge_atTop k)] with N hN
  exact hk.le.trans (by exact_mod_cast hN)

def chooseRatio (n m : ℕ) : ℝ := (n.choose m : ℝ) / (n : ℝ)^m

theorem chooseRatio_nonneg (n m : ℕ) : 0 ≤ chooseRatio n m := by
  unfold chooseRatio
  positivity

theorem chooseRatio_le {n : ℕ} (hn : 0 < n) (m : ℕ) :
    chooseRatio n m ≤ 1 / (m.factorial : ℝ) := by
  have hn' : (n : ℝ) ≠ 0 := by positivity
  unfold chooseRatio
  calc
    _ ≤ ((n : ℝ)^m / m.factorial) / (n : ℝ)^m :=
      div_le_div_of_nonneg_right (Nat.choose_le_pow_div m n) (by positivity)
    _ = _ := by rw [div_right_comm, div_self (pow_ne_zero _ hn')]

theorem chooseRatio_limit (m : ℕ) :
    Tendsto (fun n => chooseRatio n m) atTop (𝓝 (1 / (m.factorial : ℝ))) := by
  let f : ℕ → ℝ := fun n => 1 + (1-(m : ℝ)) / n
  have hf : Tendsto f atTop (𝓝 1) := by
    have h₁ : Tendsto (fun _ : ℕ => (1 : ℝ)) atTop (𝓝 1) := tendsto_const_nhds
    simpa only [add_zero] using h₁.add (tendsto_const_div_atTop_nhds_zero_nat (1-(m : ℝ)))
  have ht : Tendsto (fun n => f n ^ m / (m.factorial : ℝ)) atTop
      (𝓝 (1 / (m.factorial : ℝ))) := by
    simpa only [one_pow] using (hf.pow m).div_const (m.factorial : ℝ)
  apply tendsto_of_tendsto_of_tendsto_of_le_of_le' ht tendsto_const_nhds
  · filter_upwards [eventually_ge_atTop (m+1)] with n hn
    have hp : 0 < n := by omega
    have h : f n = ((↑(n+1-m : ℕ) : ℝ) / n) := by
      rw [Nat.cast_sub (by omega), Nat.cast_add, Nat.cast_one]
      unfold f
      field_simp
      <;> ring
    rw [h, div_pow, div_right_comm, chooseRatio]
    exact div_le_div_of_nonneg_right (Nat.pow_le_choose m n) (by positivity)
  · filter_upwards [eventually_ge_atTop 1] with n hn
    exact chooseRatio_le hn m

end ToroidalQueens.Local
