import ToroidalQueens.HeatFlow

/-! # Polynomial growth on the time interval -/

noncomputable section
open Finset Set ComplexConjugate
namespace ToroidalQueens.Heat

variable {I : Type} [Fintype I]

def energy (x : I → ℂ) : ℝ := ∑ i, ‖x i‖^2

theorem energy_nn (x : I → ℂ) : 0 ≤ energy x :=
  sum_nonneg fun _ _ => sq_nonneg _

theorem coord_sq (x : I → ℂ) (i : I) : ‖x i‖^2 ≤ energy x :=
  single_le_sum (f := fun j => ‖x j‖^2) (fun _ _ => sq_nonneg _) (mem_univ i)

theorem sup_norm (x : I → ℂ) : ‖x‖ ≤ 1 + energy x := by
  apply (pi_norm_le_iff_of_nonneg (by linarith [energy_nn x])).2
  intro i
  nlinarith [coord_sq x i, sq_nonneg (‖x i‖ - 1)]

def radius (y r : I → ℂ) := 2 + energy y + energy r

theorem radius_one (y r : I → ℂ) : 1 ≤ radius y r := by
  unfold radius
  linarith [energy_nn y, energy_nn r]

/-- The second variable of the polynomial is treated as independent in
the heat equation. Only on the comparison domain is conjugacy imposed. -/
def arg (ε : ℝ) (y r : I → ℂ) (i : I) : ℂ := y i + (ε:ℂ) * r i

def argStar (ε : ℝ) (y r : I → ℂ) (i : I) : ℂ := conj (arg ε y r i)

def Grow (f : Family I) : Prop :=
  ∃ C : ℝ, 0 ≤ C ∧ ∃ k : ℕ, ∀ (t : ℝ), t ∈ Icc (0:ℝ) 1 → ∀ y r : I → ℂ,
    ‖f t y r‖ ≤ C * (radius y r)^k

namespace Grow
variable {f g : Family I}

theorem const (c : ℂ) : Grow (I := I) (fun _ _ _ => c) :=
  ⟨‖c‖, norm_nonneg _, 0, fun _ _ _ _ => by simp⟩

theorem time : Grow (I := I) (fun t _ _ => t) := by
  refine ⟨1, zero_le_one, 0, fun t ht y r => ?_⟩
  simpa [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg ht.1] using ht.2

theorem add (hf : Grow f) (hg : Grow g) : Grow (fun t y r => f t y r + g t y r) := by
  obtain ⟨C,hC,k,hk⟩ := hf
  obtain ⟨D,hD,l,hl⟩ := hg
  refine ⟨C+D, add_nonneg hC hD, max k l, fun t ht y r => ?_⟩
  rw [add_mul]
  exact (norm_add_le _ _).trans (add_le_add
    ((hk t ht y r).trans (mul_le_mul_of_nonneg_left
      (pow_le_pow_right₀ (radius_one y r) (le_max_left ..)) hC))
    ((hl t ht y r).trans (mul_le_mul_of_nonneg_left
      (pow_le_pow_right₀ (radius_one y r) (le_max_right ..)) hD)))

theorem mul (hf : Grow f) (hg : Grow g) : Grow (fun t y r => f t y r * g t y r) := by
  obtain ⟨C,hC,k,hk⟩ := hf
  obtain ⟨D,hD,l,hl⟩ := hg
  refine ⟨C*D, mul_nonneg hC hD, k+l, fun t ht y r => ?_⟩
  rw [norm_mul, pow_add, mul_mul_mul_comm]
  exact mul_le_mul (hk t ht y r) (hl t ht y r) (norm_nonneg _) ((norm_nonneg _).trans (hk t ht y r))

theorem pow (k : ℕ) (hf : Grow f) : Grow (fun t y r => (f t y r)^k) := by
  induction k with
  | zero => simpa using const (I := I) 1
  | succ k ih => simp only [pow_succ]; exact ih.mul hf

theorem sum {B : Type} (b : Finset B) {g : B → Family I}
    (h : ∀ i ∈ b, Grow (g i)) : Grow (fun t y r => ∑ i ∈ b, g i t y r) := by
  classical
  induction b using Finset.induction_on with
  | empty => simpa using const (I := I) 0
  | @insert i b hi ih =>
    simp only [sum_insert hi]
    exact (h i (mem_insert_self ..)).add (ih fun j hj => h j (mem_insert_of_mem hj))

theorem prod {B : Type} (b : Finset B) {g : B → Family I}
    (h : ∀ i ∈ b, Grow (g i)) : Grow (fun t y r => ∏ i ∈ b, g i t y r) := by
  classical
  induction b using Finset.induction_on with
  | empty => simpa using const (I := I) 1
  | @insert i b hi ih =>
    simp only [prod_insert hi]
    exact (h i (mem_insert_self ..)).mul (ih fun j hj => h j (mem_insert_of_mem hj))

theorem coord₁ (i : I) : Grow (fun _ y _ => y i) := by
  refine ⟨1,zero_le_one,1,fun t ht y r => ?_⟩
  rw [pow_one, one_mul]
  exact (norm_le_pi_norm y i).trans ((sup_norm y).trans (by unfold radius; linarith [energy_nn r]))

theorem coord₂ (i : I) : Grow (fun _ _ r => r i) := by
  refine ⟨1,zero_le_one,1,fun t ht y r => ?_⟩
  rw [pow_one, one_mul]
  exact (norm_le_pi_norm r i).trans ((sup_norm r).trans (by unfold radius; linarith [energy_nn y]))

theorem conj_of (hf : Grow f) : Grow (fun t y r => conj (f t y r)) := by
  simpa only [Grow, Complex.norm_conj] using hf

end Grow

theorem flow_grow [DecidableEq I] (n : ℕ) (P : MvPolynomial I ℂ) (ε : ℝ) :
    Grow (fun t y r => flow n P t (y+r) (argStar ε y r)) := by
  unfold flow
  apply Grow.mul (Grow.const _)
  apply Grow.sum
  intro m _
  apply Grow.mul (Grow.const _)
  apply Grow.prod
  intro i _
  have hu := (Grow.coord₁ i).add (Grow.coord₂ i)
  have hv := ((Grow.coord₁ i).add ((Grow.const (ε:ℂ)).mul (Grow.coord₂ i))).conj_of
  unfold factor
  simp only [div_eq_mul_inv]
  exact ((hu.pow _).mul hv).add
    (((Grow.time.mul (Grow.const _)).mul (Grow.const _)).mul (hu.pow _))

end ToroidalQueens.Heat
