import ToroidalQueens.LocalGeometry

/-!
# Centered permutation moments

The variables in a single direction sample without replacement. Colliding
target labels satisfy a pointwise deletion identity. If a target label is
unique, averaging it over the alphabet reduces the estimate to collisions.
-/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

variable {I : Type} [DecidableEq I] {n : ℕ} [NeZero n]

def atom (x y : ZMod n) : ℝ := (if x = y then (n : ℝ) else 0) - 1

theorem atom_sum (x : ZMod n) : ∑ y, atom x y = 0 := by
  simp [atom, sum_sub_distrib, ZMod.card]

/-- The row embedding specifies the ordered sample. -/
def moment (e : I ↪ ZMod n) (s : Finset I) (f : I → ZMod n) : ℝ :=
  (∑ π : Equiv.Perm (ZMod n), ∏ i ∈ s, atom (π (e i)) (f i)) / (n.factorial : ℝ)

variable (e : I ↪ ZMod n) (s : Finset I) (f : I → ZMod n)

@[simp] theorem moment_empty : moment e ∅ f = 1 := by
  have hn : (n.factorial : ℝ) ≠ 0 := by positivity
  simp [moment, Fintype.card_perm, ZMod.card, hn]

theorem moment_congr {g : I → ZMod n} (h : ∀ i ∈ s, f i = g i) :
    moment e s f = moment e s g := by
  unfold moment
  congr 1
  exact sum_congr rfl fun π _ => prod_congr rfl fun i hi => by rw [h i hi]

theorem moment_relabel (τ : Equiv.Perm (ZMod n)) :
    moment e s f = moment e s (τ ∘ f) := by
  unfold moment
  congr 1
  refine Fintype.sum_equiv (Equiv.mulLeft τ) _ _ fun π => ?_
  apply prod_congr rfl
  intro i _
  change atom (π (e i)) (f i) = atom (τ (π (e i))) (τ (f i))
  simp [atom]

theorem moment_duplicate {i j : I} (hi : i ∈ s) (hj : j ∈ s)
    (hij : i ≠ j) (hf : f i = f j) :
    moment e s f = -(moment e (s.erase i) f + moment e (s.erase j) f +
      moment e ((s.erase i).erase j) f) := by
  have hj' := mem_erase.mpr ⟨hij.symm, hj⟩
  have hi' := mem_erase.mpr ⟨hij, hi⟩
  unfold moment
  rw [← add_div, ← add_div, ← neg_div, ← sum_add_distrib, ← sum_add_distrib, ← sum_neg_distrib]
  congr 1
  apply sum_congr rfl
  intro π _
  rw [← mul_prod_erase _ _ hi, ← mul_prod_erase _ _ hj',
    ← mul_prod_erase _ _ hi', erase_right_comm (s := s) (a := j) (b := i)]
  have hp : π (e i) ≠ π (e j) := fun h => hij (e.injective (π.injective h))
  rw [hf]
  by_cases h : π (e i) = f j
  · have h' : π (e j) ≠ f j := fun h'' => hp (h.trans h''.symm)
    simp only [atom, if_pos h, if_neg h']
    ring
  · simp only [atom, if_neg h]
    ring

theorem moment_average {i : I} (hi : i ∈ s) :
    (∑ y, moment e s (update f i y)) = 0 := by
  unfold moment
  rw [← sum_div, sum_comm]
  suffices h : ∀ π : Equiv.Perm (ZMod n),
      (∑ y, ∏ j ∈ s, atom (π (e j)) (update f i y j)) = 0 by
    simp [h]
  intro π
  calc
    _ = ∑ y, atom (π (e i)) y * ∏ j ∈ s.erase i, atom (π (e j)) (f j) := by
      refine sum_congr rfl fun y _ => ?_
      rw [← mul_prod_erase _ _ hi, update_self]
      congr 1
      exact prod_congr rfl fun j hj => by rw [update_of_ne (mem_erase.mp hj).1]
    _ = 0 := by rw [← sum_mul, atom_sum, zero_mul]

theorem moment_center {i : I} (hi : i ∈ s)
    (hu : ∀ j ∈ s, i ≠ j → f i ≠ f j) :
    (n : ℝ) * moment e s f =
      ∑ y ∈ (s.erase i).image f, (moment e s f - moment e s (update f i y)) := by
  calc
    _ = ∑ y, (moment e s f - moment e s (update f i y)) := by
      rw [sum_sub_distrib, sum_const, card_univ, ZMod.card, nsmul_eq_mul,
        moment_average e s f hi, sub_zero]
    _ = _ := by
      symm
      apply sum_subset (subset_univ _)
      intro y _ hy
      rw [sub_eq_zero]
      refine (moment_relabel e s f (Equiv.swap (f i) y)).trans
        (moment_congr _ _ _ ?_)
      intro j hj
      by_cases h : j = i
      · simp [h]
      · have hy' : f j ≠ y := fun h' => hy (mem_image.mpr ⟨j,mem_erase.mpr ⟨h,hj⟩,h'⟩)
        exact (Equiv.swap_apply_of_ne_of_ne (hu j hj h.symm).symm hy').trans
          (update_of_ne h _ _).symm

end ToroidalQueens.Local
