import ToroidalQueens.HeatGrowth

/-!
# A rank-one projection for the comparison principle

The component in the direction of the gradient will be charged to the
Gaussian in y. All complementary directions are stationary for the penalty in r.
-/
noncomputable section
open Finset ComplexConjugate

namespace ToroidalQueens.Heat

variable {ι : Type} [Fintype ι]

def dot (x y : ι → ℂ) : ℂ := ∑ i, x i * conj (y i)

theorem cast_energy (x : ι → ℂ) :
    (energy x : ℂ) = ∑ i, x i * conj (x i) := by
  simp only [energy, Complex.mul_conj, Complex.normSq_eq_norm_sq, Complex.ofReal_sum]

theorem dot_self (x : ι → ℂ) : dot x x = (energy x : ℂ) := (cast_energy x).symm

theorem dot_sub (x y z : ι → ℂ) : dot (x-y) z = dot x z - dot y z := by
  simp only [dot, Pi.sub_apply, sub_mul, sum_sub_distrib]

theorem energy_zero_imp {v : ι → ℂ} (h : energy v = 0) (j : ι) : v j = 0 := by
  apply norm_eq_zero.mp
  nlinarith [coord_sq v j]

variable [DecidableEq ι]

def axis (j i : ι) : ℂ := if j = i then 1 else 0
def proj (v : ι → ℂ) (j i : ι) : ℂ := v i * conj (v j) / (energy v : ℂ)
def comp (v : ι → ℂ) (j : ι) : ι → ℂ := axis j - proj v j

theorem dot_axis (j : ι) (x : ι → ℂ) : dot (axis j) x = conj (x j) := by
  simp [dot, axis]

theorem dot_comp (v : ι → ℂ) (j : ι) : dot (comp v j) v = 0 := by
  rw [comp, dot_sub, dot_axis, sub_eq_zero]
  by_cases h : energy v = 0
  · simp [dot, energy_zero_imp h]
  have hv := Complex.ofReal_ne_zero.mpr h
  calc
    _ = conj (v j) / (energy v : ℂ) * (∑ i, v i * conj (v i)) := by
      rw [← cast_energy, div_mul_cancel₀ _ hv]
    _ = _ := by
      rw [mul_sum]
      exact sum_congr rfl fun i _ => by unfold proj; ring

omit [DecidableEq ι] in
theorem proj_star (v : ι → ℂ) (j k : ι) : conj (proj v j k) = proj v k j := by
  simp [proj, mul_comm]

omit [DecidableEq ι] in
theorem proj_sq (v : ι → ℂ) (i k : ι) :
    ∑ j, proj v j i * conj (proj v j k) = proj v k i := by
  by_cases h : energy v = 0
  · simp [proj, h]
  have hv := Complex.ofReal_ne_zero.mpr h
  calc
    _ = proj v k i / (energy v : ℂ) * (∑ j, v j * conj (v j)) := by
      rw [mul_sum]
      refine sum_congr rfl fun j _ => ?_
      rw [proj_star]
      unfold proj
      ring
    _ = _ := by rw [← cast_energy, div_mul_cancel₀ _ hv]

theorem covariance (v : ι → ℂ) (i k : ι) :
    (∑ j, proj v j i * conj (proj v j k)) +
    (∑ j, comp v j i * conj (comp v j k)) = if i = k then 1 else 0 := by
  simp only [comp, Pi.sub_apply, map_sub, sub_mul, mul_sub, sum_sub_distrib, proj_sq]
  simp [axis, proj_star, eq_comm (a:=k) (b:=i)]

omit [DecidableEq ι] in
theorem proj_trace (v : ι → ℂ) : ∑ j, energy (proj v j) ≤ 1 := by
  by_cases h : energy v = 0
  · simp [energy, proj, show (∑ i, ‖v i‖^2) = 0 from h]
  apply le_of_eq
  apply Complex.ofReal_injective
  rw [Complex.ofReal_sum, Complex.ofReal_one]
  simp_rw [cast_energy (proj v _)]
  rw [sum_comm]
  simp_rw [proj_sq]
  unfold proj
  rw [← sum_div, ← cast_energy, div_self (Complex.ofReal_ne_zero.mpr h)]

theorem trace_sum (v : ι → ℂ) :
    (∑ j, energy (proj v j)) + (∑ j, energy (comp v j)) = Fintype.card ι := by
  apply Complex.ofReal_injective
  rw [Complex.ofReal_add, Complex.ofReal_sum, Complex.ofReal_sum, Complex.ofReal_natCast]
  simp only [cast_energy]
  rw [sum_comm, sum_comm (s := univ) (t := univ)
    (f := fun j i => comp v j i * conj (comp v j i)), ← sum_add_distrib]
  simp [covariance]

theorem comp_trace (v : ι → ℂ) :
    ∑ j, energy (comp v j) ≤ Fintype.card ι := by
  rw [← trace_sum v]
  exact le_add_of_nonneg_left (sum_nonneg fun _ _ => energy_nn _)

omit [DecidableEq ι] in
private theorem dot_expand (P : ι → ι → ℂ) (x : ι → ℂ) :
    ((∑ j, ‖dot (P j) x‖^2 : ℝ) : ℂ) =
      ∑ i, ∑ k, (∑ j, P j i * conj (P j k)) * (conj (x i) * x k) := by
  change (energy (fun j => dot (P j) x) : ℂ) = _
  rw [cast_energy]
  simp only [dot, map_sum, map_mul, starRingEnd_self_apply, sum_mul, mul_sum]
  conv_rhs => rw [sum_comm]
  rw [sum_comm]
  apply sum_congr rfl
  intro i _
  rw [sum_comm]
  exact sum_congr rfl fun k _ => sum_congr rfl fun j _ => by ring

theorem projection_bound (v x : ι → ℂ) :
    (∑ j, ‖dot (proj v j) x‖^2) + (∑ j, ‖dot (comp v j) x‖^2) = energy x := by
  apply Complex.ofReal_injective
  rw [Complex.ofReal_add, dot_expand, dot_expand, ← sum_add_distrib, cast_energy]
  refine sum_congr rfl fun i _ => ?_
  rw [← sum_add_distrib]
  simp only [← add_mul, covariance]
  simp [ite_mul, mul_comm]

theorem proj_bound (v x : ι → ℂ) : ∑ j, ‖dot (proj v j) x‖^2 ≤ energy x :=
  (le_add_of_nonneg_right (sum_nonneg fun _ _ => sq_nonneg _)).trans_eq (projection_bound v x)

theorem comp_bound (v x : ι → ℂ) : ∑ j, ‖dot (comp v j) x‖^2 ≤ energy x :=
  (le_add_of_nonneg_left (sum_nonneg fun _ _ => sq_nonneg _)).trans_eq (projection_bound v x)

end ToroidalQueens.Heat
