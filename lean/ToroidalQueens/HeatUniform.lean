import ToroidalQueens.HeatRadius

/-!
# Choosing the heat equation parameters

The order of choices is essential. The amplitude and smoothing of the
penalty can wait until the correlation tolerance τ has been specified.
-/

noncomputable section
namespace ToroidalQueens.Heat

variable {C γ τ : ℝ}

structure Smooth (D : Radius C γ) (τ : ℝ) where
  σ : ℝ
  A : ℝ
  L : ℝ
  ν : ℝ
  hσ : 0 < σ
  hA : 0 < A
  hL : 0 < L
  hν : 0 < ν
  upper : σ ≤ 1
  accuracy : σ * D.R^2 ≤ C
  curvature : A * L^2 = D.ε * C
  entropy : A * ν = C
  penalty : 384 * (2 * D.R^2)^4 * Real.exp (4+4*C) ≤ Real.exp (A*L*τ)

theorem smooth_exists (hC : 0 < C) (D : Radius C γ) (ht : 0 < τ) :
    Nonempty (Smooth D τ) := by
  let V := 384 * (2*D.R^2)^4 * Real.exp (4+4*C)
  let K := V/τ
  let L := D.ε*C/K
  let A := K/L
  have hr := D.hR
  have he := D.hε
  have hk : 0 < K := by unfold K V; positivity
  have hl : 0 < L := by unfold L; positivity
  have ha : 0 < A := div_pos hk hl
  have hak : A * L = K := div_mul_cancel₀ _ hl.ne'
  refine ⟨⟨min 1 (C / D.R^2), A, L, C/A,
    lt_min zero_lt_one (by positivity), ha, hl, div_pos hC ha, min_le_left ..,
    ?_, ?_, ?_, ?_⟩⟩
  · exact (le_div_iff₀ (by positivity : 0 < D.R^2)).mp (min_le_right ..)
  · rw [sq, ← mul_assoc, hak, show L = D.ε*C/K from rfl, mul_div_cancel₀ _ hk.ne']
  · rw [mul_div_cancel₀ _ ha.ne']
  · rw [hak, show K = V/τ from rfl, div_mul_cancel₀ _ ht.ne']
    change V ≤ Real.exp V
    linarith [Real.add_one_le_exp V]

theorem Smooth.valid_budget {D : Radius C γ} (J : Smooth D τ)
    (hC : 0 < C) {n : ℕ} (hn : 4 / (J.σ*C) < n) :
    4 * ((n:ℝ) / J.σ) + D.ε⁻¹ * (4*(D.β*n)*(↑(4*n):ℝ) + J.A*(J.L*n)^2) <
      4*n*(C*(n:ℝ)) := by
  have he := D.hε
  have hs := J.hσ
  have hn' : (0:ℝ) < n := lt_trans (by positivity) hn
  have h1 : 4 * ((n:ℝ)/J.σ) < C*n^2 := by
    have h := (div_lt_iff₀ (by positivity : 0 < J.σ*C)).mp hn
    rw [← mul_div_assoc, div_lt_iff₀ hs]
    linarith [mul_lt_mul_of_pos_right h hn']
  have h2 : 4*(D.β*n)*(↑(4*n):ℝ) + J.A*(J.L*n)^2 = D.ε * (2*C*n^2) := by
    push_cast
    linear_combination (n:ℝ)^2 * D.budget + (n:ℝ)^2 * J.curvature
  rw [h2, inv_mul_cancel_left₀ he.ne']
  linarith [show 0 < C*(n:ℝ)^2 by positivity]

theorem count_power (n : ℕ) : 1 + (n:ℝ)^3 ≤ 8^n := by
  have h : (n:ℝ) + 1 ≤ 2^n := by
    induction n with
    | zero => simp
    | succ n ih =>
      rw [pow_succ, Nat.cast_succ]
      linarith [Nat.cast_nonneg (α := ℝ) n]
  calc
    _ ≤ ((n:ℝ)+1)^3 := by nlinarith [Nat.cast_nonneg (α := ℝ) n, sq_nonneg (n:ℝ)]
    _ ≤ ((2:ℝ)^n)^3 := pow_le_pow_left₀ (by positivity) h _
    _ = _ := by rw [← pow_mul, mul_comm n, pow_mul]; norm_num

end ToroidalQueens.Heat
