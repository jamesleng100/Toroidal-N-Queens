import Mathlib

/-!
# Labelled toroidal boards and ordered listings

The coordinates of a vector are indexed by the group itself.  A listing chooses an
ordering of the rows as well as a board.  Only the row ordering is forgotten in T.
-/

noncomputable section
open Function
open scoped Classical

namespace ToroidalQueens

variable {G : Type*} [AddCommGroup G]

/-- Each row, column and diagonal label occurs exactly once. -/
def IsBoard (f : G → G) : Prop :=
  Bijective f ∧ Bijective (fun x => f x + x) ∧ Bijective (fun x => f x - x)

abbrev Board (G : Type*) [AddCommGroup G] := {f : G → G // IsBoard f}

/-- The count is for positive orders. This includes the trivial group at n = 1. -/
def T (n : ℕ) [NeZero n] : ℕ := Fintype.card (Board (ZMod n))

/-- The positions are ordered. The difference here is row minus column. -/
def GoodPair (a b : G → G) : Prop :=
  Bijective a ∧ Bijective b ∧ Bijective (a + b) ∧ Bijective (a - b)

abbrev Listing (G : Type*) [AddCommGroup G] :=
  {p : (G → G) × (G → G) // GoodPair p.1 p.2}

private theorem swap_difference {a b : G → G} (h : Bijective (a - b)) :
    Bijective (b - a) := by
  have hneg : Bijective (fun x : G => -x) :=
    (show Involutive (fun x : G => -x) from neg_neg).bijective
  simpa only [Function.comp_def, Pi.sub_apply, neg_sub] using hneg.comp h

/-- List the cells in the order given by a permutation of rows. -/
def listBoard (a : Equiv.Perm G) (f : Board G) : Listing G := by
  refine ⟨(a, f.val ∘ a), a.bijective, f.property.1.comp a.bijective, ?_, ?_⟩
  · change Bijective (fun x => a x + f.val (a x))
    simpa only [Function.comp_def, add_comm] using f.property.2.1.comp a.bijective
  · apply swap_difference
    exact f.property.2.2.comp a.bijective

def rowOrder (p : Listing G) : Equiv.Perm G :=
  Equiv.ofBijective p.val.1 p.property.1

/-- Re-index the second vector by the inverse of the first. -/
def readBoard (p : Listing G) : Board G := by
  let a := rowOrder p
  have ha : ∀ x, p.val.1 (a.symm x) = x := fun x => a.apply_symm_apply x
  refine ⟨p.val.2 ∘ a.symm, p.property.2.1.comp a.symm.bijective, ?_, ?_⟩
  · simpa only [Function.comp_def, Pi.add_apply, ha, add_comm] using
      p.property.2.2.1.comp a.symm.bijective
  · simpa only [Function.comp_def, Pi.sub_apply, ha] using
      (swap_difference p.property.2.2.2).comp a.symm.bijective

/-- A bijection of actual configurations, before taking cardinalities. -/
def listingEquiv (G : Type*) [AddCommGroup G] :
    Listing G ≃ Equiv.Perm G × Board G where
  toFun p := (rowOrder p, readBoard p)
  invFun q := listBoard q.1 q.2
  left_inv p := by
    apply Subtype.ext
    refine Prod.ext rfl ?_
    funext x
    exact congrArg p.val.2 ((rowOrder p).symm_apply_apply x)
  right_inv := by
    rintro ⟨a, f⟩
    refine Prod.ext (Equiv.ext fun _ => rfl) ?_
    apply Subtype.ext
    funext x
    exact congrArg f.val ((rowOrder (listBoard a f)).apply_symm_apply x)

/-- The unnormalized permutation indicator. -/
def permIndicator (v : G → G) : ℕ := if Bijective v then 1 else 0

theorem indicator_product (a b : G → G) :
    permIndicator a * permIndicator b * permIndicator (a + b) * permIndicator (a - b) =
      if GoodPair a b then 1 else 0 := by
  unfold permIndicator GoodPair
  split_ifs <;> simp_all

theorem listing_sum (G : Type*) [AddCommGroup G] [Fintype G] [DecidableEq G] :
    (∑ a : G → G, ∑ b : G → G,
      permIndicator a * permIndicator b * permIndicator (a + b) * permIndicator (a - b)) =
      Fintype.card (Listing G) := by
  unfold Listing
  rw [Fintype.card_subtype, Finset.card_filter, Fintype.sum_prod_type]
  exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => indicator_product a b

theorem listing_card (n : ℕ) [NeZero n] :
    Fintype.card (Listing (ZMod n)) = n.factorial * T n := by
  unfold T
  rw [Fintype.card_congr (listingEquiv (ZMod n)), Fintype.card_prod,
    Fintype.card_perm, ZMod.card]

/-- The symmetric formulation of the toroidal queens problem. -/
theorem symmetric_count (n : ℕ) [NeZero n] :
    n.factorial * T n =
      ∑ a : ZMod n → ZMod n, ∑ b : ZMod n → ZMod n,
        permIndicator a * permIndicator b * permIndicator (a + b) * permIndicator (a - b) := by
  exact (listing_card n).symm.trans (listing_sum (ZMod n)).symm

end ToroidalQueens
