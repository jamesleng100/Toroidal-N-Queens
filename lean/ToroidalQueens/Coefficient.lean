import ToroidalQueens.Basic

/-!
# Squarefree coefficient extraction

Each variable is a pair (direction, label).  The proof first expands the power as
a sum over pairs of functions, with no assumptions about collisions.  Its exponent
at a variable counts precisely the occurrences of that label in that direction.
-/

noncomputable section
open Function Finset MvPolynomial
open scoped Classical

namespace ToroidalQueens

abbrev Label (G : Type*) := Fin 4 × G

variable {G : Type*} [AddCommGroup G]

def directions (a b : G → G) : Fin 4 → (G → G) := ![a, b, a + b, a - b]

def cellExponent (x y : G) : Label G →₀ ℕ :=
  Finsupp.single (0, x) 1 + Finsupp.single (1, y) 1 +
    Finsupp.single (2, x+y) 1 + Finsupp.single (3, x-y) 1

variable [Fintype G] [DecidableEq G]

def occupancy (a b : G → G) : Label G →₀ ℕ :=
  ∑ i, cellExponent (a i) (b i)

def squarefree (G : Type*) [Fintype G] : Label G →₀ ℕ :=
  Finsupp.equivFunOnFinite.symm (fun _ => 1)

theorem occupancy_apply (a b : G → G) (d : Fin 4) (y : G) :
    occupancy a b (d, y) = ∑ i, if directions a b d i = y then 1 else 0 := by
  rw [occupancy, Finsupp.finset_sum_apply]
  apply sum_congr rfl
  intro i _
  fin_cases d <;> simp [cellExponent, Finsupp.single_apply, directions]

omit [AddCommGroup G] in
private theorem multiplicities (v : G → G) :
    (∀ y, (∑ i, if v i = y then (1 : ℕ) else 0) = 1) ↔ Bijective v := by
  constructor
  · intro h
    apply Finite.surjective_iff_bijective.mp
    intro y
    by_contra hy
    have hn : ∀ i, v i ≠ y := fun i hi => hy ⟨i, hi⟩
    simpa [hn] using h y
  · intro h y
    rw [h.sum_comp (fun t => if t = y then (1 : ℕ) else 0)]
    simp

theorem occupancy_eq_iff (a b : G → G) :
    occupancy a b = squarefree G ↔ GoodPair a b := by
  have aux : occupancy a b = squarefree G ↔ ∀ d, Bijective (directions a b d) := by
    constructor
    · intro h d
      apply (multiplicities _).mp
      intro y
      rw [← occupancy_apply, h]
      rfl
    · intro h
      ext ⟨d, y⟩
      rw [occupancy_apply, (multiplicities _).mpr (h d) y]
      rfl
  rw [aux]
  constructor
  · exact fun h => ⟨h 0, h 1, h 2, h 3⟩
  · rintro ⟨ha, hb, hp, hm⟩ d
    fin_cases d
    · exact ha
    · exact hb
    · exact hp
    · exact hm

variable (R : Type*) [CommSemiring R]

def cellMonomial (x y : G) : MvPolynomial (Label G) R :=
  X (0, x) * X (1, y) * X (2, x+y) * X (3, x-y)

def boardPolynomial (G : Type*) [AddCommGroup G] [Fintype G] :
    MvPolynomial (Label G) R := ∑ x : G, ∑ y : G, cellMonomial R x y

omit [Fintype G] in
theorem cell_product (s : Finset G) (a b : G → G) :
    (∏ i ∈ s, cellMonomial R (a i) (b i)) =
      monomial (∑ i ∈ s, cellExponent (a i) (b i)) (1 : R) := by
  induction s using Finset.induction_on with
  | empty => simp [monomial_zero']
  | @insert i s hi ih =>
    rw [prod_insert hi, sum_insert hi, ih]
    simp only [cellMonomial, X, cellExponent, monomial_mul, one_mul]

/-- Ordered selection of one cell per factor, with multiplicity. -/
theorem polynomial_expansion :
    boardPolynomial R G ^ Fintype.card G =
      ∑ a : G → G, ∑ b : G → G, monomial (occupancy a b) (1 : R) := by
  calc
    _ = ∏ _i : G, ∑ x : G, ∑ y : G, cellMonomial R x y := by
      simp [boardPolynomial]
    _ = ∑ a : G → G, ∏ i : G, ∑ y : G, cellMonomial R (a i) y :=
      Fintype.prod_sum (fun (_i x : G) => ∑ y : G, cellMonomial R x y)
    _ = _ := by
      apply sum_congr rfl
      intro a _
      rw [Fintype.prod_sum (fun (i y : G) => cellMonomial R (a i) y)]
      exact sum_congr rfl fun b _ => cell_product R univ a b

theorem coeff_eq_listing :
    coeff (squarefree G) (boardPolynomial R G ^ Fintype.card G) =
      (Fintype.card (Listing G) : R) := by
  rw [polynomial_expansion, ← listing_sum G]
  simp only [coeff_sum, coeff_monomial, occupancy_eq_iff, indicator_product, Nat.cast_sum]
  refine sum_congr rfl fun a _ => sum_congr rfl fun b _ => ?_
  by_cases h : GoodPair a b <;> simp [h]

/-- Equation (1) of the paper before division by n^(2n), over any coefficient semiring. -/
theorem squarefree_coefficient (n : ℕ) [NeZero n] :
    coeff (squarefree (ZMod n)) (boardPolynomial R (ZMod n) ^ n) =
      (↑(n.factorial * T n) : R) := by
  simpa only [ZMod.card, listing_card] using coeff_eq_listing (G := ZMod n) R

end ToroidalQueens
