import ToroidalQueens.LocalCap
import ToroidalQueens.LocalSummation

/-! # Choosing a fixed cutoff and a summable bound -/

noncomputable section
open Function Finset Filter
open scoped Classical Topology

namespace ToroidalQueens.Local

def envelope : ℝ := base * Real.exp 1

def slope : ℝ := 2 * envelope

def width : ℝ := 1 / (2 * slope^6)

theorem envelope_nonneg : 0 ≤ envelope := by unfold envelope base; positivity

theorem slope_ge : 1 ≤ slope := by
  unfold slope envelope base
  linarith [Real.add_one_le_exp 1]

theorem width_pos : 0 < width := by
  have hs : 0 < slope := lt_of_lt_of_le zero_lt_one slope_ge
  unfold width
  positivity

theorem cap_bound (m : ℕ) :
    cap m / (m.factorial : ℝ) ≤ envelope^m := by
  have he : Real.exp (m : ℝ) = Real.exp 1 ^ m := by rw [← Real.exp_nat_mul, mul_one]
  unfold cap envelope
  rw [mul_pow, mul_pow, mul_div_assoc, ← he]
  exact mul_le_mul_of_nonneg_left
    (Real.pow_div_factorial_le_exp (m : ℝ) (Nat.cast_nonneg m) m) (by unfold base; positivity)

variable {m n : ℕ} {r δ : ℝ}

theorem normalized_bound (hn : 0 < n) (hr : 0 < r) (x : ℝ)
    (h : r^m * |x| ≤ cap m * (n : ℝ)^m) :
    |chooseRatio n m * (x/(n : ℝ)^m)| ≤ (envelope/r)^m := by
  have hn' : 0 < (n : ℝ)^m := by positivity
  have hr' : 0 < r^m := pow_pos hr m
  have hw : |x| / (n : ℝ)^m ≤ cap m / r^m := by
    rw [div_le_div_iff₀ hn' hr', mul_comm]
    exact h
  rw [abs_mul, abs_of_nonneg (chooseRatio_nonneg _ _), abs_div, abs_of_pos hn', div_pow]
  calc
    _ ≤ 1 / (m.factorial : ℝ) * (cap m / r^m) :=
      mul_le_mul (chooseRatio_le hn m) hw (by positivity) (by positivity)
    _ = cap m / (m.factorial : ℝ) / r^m := by ring
    _ ≤ _ := div_le_div_of_nonneg_right (cap_bound m) hr'.le

theorem cut_size (hδ : 0 < δ) (hd : δ ≤ width) (N : OddOrder) (hm : m ≤ cut δ N) :
    2 * (m : ℝ) * slope^6 ≤ (N.val : ℝ) := by
  have hs : 0 < slope := lt_of_lt_of_le zero_lt_one slope_ge
  have hm' : (m : ℝ) ≤ (N.val : ℝ) / (2 * slope^6) := by
    calc
      _ ≤ (↑⌊δ * (N.val : ℝ)⌋₊ : ℝ) := by exact_mod_cast hm
      _ ≤ δ * (N.val : ℝ) := Nat.floor_le (by positivity)
      _ ≤ width * (N.val : ℝ) := mul_le_mul_of_nonneg_right hd (by positivity)
      _ = _ := by unfold width; ring
  rw [le_div_iff₀ (by positivity)] at hm'
  linarith

theorem cut_small (hδ : 0 < δ) (hd : δ ≤ width) (N : OddOrder) (hm : m ≤ cut δ N) :
    2 * (m : ℝ) * (1 : ℝ)^6 ≤ (N.val : ℝ) := by
  refine le_trans ?_ (cut_size hδ hd N hm)
  exact mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ zero_le_one slope_ge _) (by positivity)

theorem cut_le (hδ : 0 < δ) (hd : δ ≤ width) (N : OddOrder) (hm : m ≤ cut δ N) :
    m ≤ N.val := by
  have h := cut_small hδ hd N hm
  have h' : (m : ℝ) ≤ (N.val : ℝ) := by linarith [Nat.cast_nonneg (α := ℝ) m]
  exact_mod_cast h'

theorem envelope_div : envelope/slope = 1/2 := by
  have h : envelope ≠ 0 := by unfold envelope base; positivity
  unfold slope
  field_simp
  ring

end ToroidalQueens.Local
