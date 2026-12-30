import ToroidalQueens.Asymptotic

/-! # Limits through the admissible orders -/

noncomputable section
open Filter Topology Asymptotics

namespace ToroidalQueens

/-- Count as a real-valued sequence, extended by zero to the unused index 0. -/
def boardCount (n : ℕ) : ℝ := if h : n = 0 then 0 else @T n ⟨h⟩

theorem boardCount_eq (n : ℕ) [NeZero n] : boardCount n = (T n : ℝ) := by
  simp [boardCount, NeZero.ne n]

def admissible : Filter ℕ := atTop ⊓ 𝓟 {n : ℕ | n.Coprime 6}

instance admissible_neBot : NeBot admissible := by
  apply frequently_iff_neBot.mp
  rw [frequently_atTop]
  intro N
  exact ⟨1 + 6*N, by omega, (Nat.coprime_add_mul_left_left 1 6 N).mpr (by decide)⟩

theorem eventually_admissible : ∀ᶠ n in admissible, n.Coprime 6 :=
  (show ∀ᶠ n : ℕ in 𝓟 {i : ℕ | i.Coprime 6}, n.Coprime 6 from
    eventually_principal.mpr fun _ h => h).filter_mono inf_le_right

theorem eventually_large (N : ℕ) : ∀ᶠ n in admissible, N ≤ n :=
  (eventually_ge_atTop N).filter_mono inf_le_left

theorem ratio_tendsto_of_relative (h : RelativeAsymptotic) :
    Tendsto (fun n => boardCount n / mainTerm n) admissible (𝓝 1) := by
  rw [Metric.tendsto_nhds]
  intro ε hε
  obtain ⟨N,hN⟩ := h ε hε
  filter_upwards [eventually_admissible, eventually_large 1, eventually_large N] with n hc hn hk
  haveI : NeZero n := ⟨by omega⟩
  rw [boardCount_eq, Real.dist_eq]
  exact hN n hk hc

theorem equivalent_of_relative (h : RelativeAsymptotic) :
    boardCount ~[admissible] mainTerm := by
  have hp : ∀ᶠ n in admissible, mainTerm n ≠ 0 := by
    filter_upwards [eventually_large 1] with n hn
    haveI : NeZero n := ⟨by omega⟩
    exact (mainTerm_pos n).ne'
  exact (isEquivalent_iff_tendsto_one hp).mpr (ratio_tendsto_of_relative h)

end ToroidalQueens
