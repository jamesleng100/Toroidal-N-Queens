import Mathlib

/-! # Uniform choice of the cutoff radius for polynomial growth -/

noncomputable section
namespace ToroidalQueens.Heat

theorem exp_power13 (x : ℝ) (hx : 0 ≤ x) : (x/13)^13 ≤ Real.exp x := by
  have h : x/13 ≤ Real.exp (x/13) := by linarith [Real.add_one_le_exp (x/13)]
  calc
    _ ≤ Real.exp (x/13)^13 := pow_le_pow_left₀ (by positivity) h _
    _ = _ := by rw [← Real.exp_nat_mul]; norm_num; ring_nf

theorem exp_power_nat (x : ℝ) (n : ℕ) : (Real.exp x)^n = Real.exp (x*n) := by
  rw [← Real.exp_nat_mul, mul_comm]

/-- Choose the spatial radius after the desired savings C and accuracy γ
are fixed. The choice is independent of the order of the board. -/
structure Radius (C γ : ℝ) where
  R : ℝ
  ε : ℝ
  β : ℝ
  hR : 0 < R
  hε : 0 < ε
  hβ : 0 < β
  small : ε ≤ 1
  near : ε*R ≤ γ
  floor : β ≤ 1/2
  budget : 16*β = C*ε
  far : ∀ D : ℝ, R^2 ≤ D → 384 * D^4 * Real.exp (4+4*C) ≤ Real.exp (β*D)

theorem radius_exists {C γ : ℝ} (hC : 0 < C) (hC1 : C ≤ 1) (hγ : 0 < γ) :
    Nonempty (Radius C γ) := by
  let B := C/16
  have hb : 0 < B := by unfold B; positivity
  let V := 384 * Real.exp (4+4*C)
  obtain ⟨T,hT⟩ := exists_gt (max 1 (max (1/γ) (V / (B/13)^13)))
  have h1 : 1 < T := (le_max_left ..).trans_lt hT
  have h2 := (le_max_right ..).trans_lt hT
  have h3 := (le_max_left ..).trans_lt h2
  have h4 := (le_max_right ..).trans_lt h2
  have htp : 0 < T := zero_lt_one.trans h1
  have ht4 : 1 ≤ T^4 := one_le_pow₀ h1.le
  refine ⟨⟨T^3, 1/T^4, B/T^4, by positivity, by positivity, by positivity,
    ?_, ?_, ?_, ?_, ?_⟩⟩
  · exact (div_le_one (by positivity : 0 < T^4)).mpr ht4
  · rw [show 1/T^4 * T^3 = 1/T by field_simp; ring]
    rw [div_le_iff₀ htp, mul_comm]
    exact ((div_lt_iff₀ hγ).mp h3).le
  · rw [div_le_iff₀ (by positivity : 0 < T^4)]
    unfold B
    linarith
  · unfold B
    ring
  · intro D hD
    have hd : 0 ≤ D := (sq_nonneg _).trans hD
    have hv : V ≤ (B/13)^13 * T^2 := by
      have ha := (div_lt_iff₀ (by positivity : 0 < (B/13)^13)).mp h4
      calc
        _ ≤ T * (B/13)^13 := ha.le
        _ ≤ T^2 * (B/13)^13 := mul_le_mul_of_nonneg_right (by nlinarith) (by positivity)
        _ = _ := mul_comm _ _
    have h9 := pow_le_pow_left₀ (sq_nonneg _) hD 9
    have h52 : T^2 ≤ D^9 / T^52 := by
      apply (le_div_iff₀ (by positivity : 0 < T^52)).mpr
      exact le_trans (le_of_eq (by ring)) h9
    calc
      _ = D^4 * V := by unfold V; ring
      _ ≤ D^4 * ((B/13)^13 * (D^9 / T^52)) :=
        mul_le_mul_of_nonneg_left (hv.trans (mul_le_mul_of_nonneg_left h52 (by positivity)))
          (by positivity)
      _ = (B/T^4 * D/13)^13 := by ring
      _ ≤ Real.exp (B/T^4 * D) := exp_power13 _ (by positivity)

end ToroidalQueens.Heat
