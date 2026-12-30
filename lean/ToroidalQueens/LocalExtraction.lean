import ToroidalQueens.LocalGeometry

/-!
# Four independent permutations

The squarefree coefficient of four products of linear forms factors
into a product of permutation averages. All normalization is explicit.
-/

noncomputable section
open Function Finset MvPolynomial
open scoped Classical

namespace ToroidalQueens.Local

variable {n : ℕ} [NeZero n]

/-- A linear form with the counting measure divided by n. -/
def lin (d : Dir) (w : ZMod n → ℝ) : Poly n :=
  ∑ y, monomial (Finsupp.single (d,y) 1) ((w y : ℂ) / n)

def plane (d : Dir) (w : ZMod n → ZMod n → ℝ) : Poly n :=
  ∏ i, lin d (w i)

private def exponent (d : Dir) (v : ZMod n → ZMod n) : Label (ZMod n) →₀ ℕ :=
  ∑ i, Finsupp.single (d,v i) 1

omit [NeZero n] in
private theorem prod_monomial' {I : Type} (s : Finset I)
    (u : I → (Label (ZMod n) →₀ ℕ)) (a : I → ℂ) :
    (∏ i ∈ s, monomial (u i) (a i)) = monomial (∑ i ∈ s, u i) (∏ i ∈ s, a i) := by
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih => rw [prod_insert hi, ih, sum_insert hi, prod_insert hi, monomial_mul]

private theorem plane_sum (d : Dir) (w : ZMod n → ZMod n → ℝ) :
    plane d w = ∑ v : ZMod n → ZMod n,
      monomial (exponent d v) (↑((∏ i, w i (v i)) / (n : ℝ)^n) : ℂ) := by
  unfold plane lin
  rw [Fintype.prod_sum (fun (i y : ZMod n) =>
    monomial (Finsupp.single (d,y) 1) ((w i y : ℂ) / n))]
  refine sum_congr rfl fun v _ => ?_
  rw [prod_monomial']
  simp only [exponent, prod_div_distrib, prod_const, card_univ, ZMod.card]
  push_cast
  rfl

private theorem exponent_iff (v : Dir → ZMod n → ZMod n) :
    (∑ d, exponent d (v d)) = squarefree (ZMod n) ↔ ∀ d, Bijective (v d) := by
  have h (d : Dir) (y : ZMod n) :
      (∑ e, exponent e (v e)) (d,y) = ∑ i, if v d i = y then 1 else 0 := by
    rw [Finsupp.finset_sum_apply, sum_eq_single d]
    · simp [exponent, Finsupp.finset_sum_apply, Finsupp.single_apply]
    · intro e _ he
      simp [exponent, Finsupp.finset_sum_apply, Finsupp.single_apply, he]
    · simp
  constructor
  · intro he d
    apply Finite.surjective_iff_bijective.mp
    intro y
    by_contra hy
    have hv : ∀ i, v d i ≠ y := fun i hi => hy ⟨i,hi⟩
    have hz : (∑ e, exponent e (v e)) (d,y) = 0 := by simp [h, hv]
    rw [he] at hz
    exact one_ne_zero hz
  · intro hv
    ext ⟨d,y⟩
    rw [h, (hv d).sum_comp (fun x => if x = y then (1 : ℕ) else 0)]
    simp [squarefree]

private theorem sum_bijections (g : (ZMod n → ZMod n) → ℂ) :
    (∑ v, if Bijective v then g v else 0) = ∑ π : Equiv.Perm (ZMod n), g π := by
  rw [← sum_filter]
  refine sum_bij (fun v hv => Equiv.ofBijective v (mem_filter.mp hv).2) ?_ ?_ ?_ ?_
  · exact fun _ _ => mem_univ _
  · exact fun _ _ _ _ h => funext fun i => congrArg (fun e : Equiv.Perm (ZMod n) => e i) h
  · intro π _
    exact ⟨π,mem_filter.mpr ⟨mem_univ _,π.bijective⟩,Equiv.ext fun _ => rfl⟩
  · exact fun _ _ => rfl

theorem coeff_planes (w : Dir → ZMod n → ZMod n → ℝ) :
    coeff (squarefree (ZMod n)) (∏ d, plane d (w d)) =
      ∏ d, (↑((∑ π : Equiv.Perm (ZMod n), ∏ i, w d i (π i)) / (n : ℝ)^n) : ℂ) := by
  let a (d : Dir) (v : ZMod n → ZMod n) : ℂ :=
    ↑((∏ i, w d i (v i)) / (n : ℝ)^n)
  have h (d : Dir) : (↑((∑ π : Equiv.Perm (ZMod n), ∏ i, w d i (π i)) / (n : ℝ)^n) : ℂ) =
      ∑ v, if Bijective v then a d v else 0 := by
    rw [sum_bijections, sum_div, Complex.ofReal_sum]
  simp_rw [plane_sum, h]
  rw [Fintype.prod_sum (fun d v => monomial (exponent d v) (a d v)),
    Fintype.prod_sum (fun d v => if Bijective v then a d v else 0), coeff_sum]
  refine sum_congr rfl fun v _ => ?_
  rw [prod_monomial', coeff_monomial]
  simp only [exponent_iff]
  split_ifs with hv
  · exact prod_congr rfl fun d _ => (if_pos (hv d)).symm
  · push_neg at hv
    obtain ⟨d,hd⟩ := hv
    exact (prod_eq_zero (mem_univ d) (if_neg hd)).symm

end ToroidalQueens.Local
