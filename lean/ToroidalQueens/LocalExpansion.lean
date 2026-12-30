import ToroidalQueens.LocalCenter

/-!
# Expansion of the normalized local coefficient

After division by the fourth power of the permutation density, term m
is a sum of products of four centered permutation moments.
-/

noncomputable section
open Function Finset MvPolynomial
open scoped Classical

namespace ToroidalQueens.Local

variable {m n : ℕ} [NeZero n]

def decomp (h : m ≤ n) : Fin m ⊕ Fin (n-m) ≃ ZMod n :=
  Fintype.equivOfCardEq (by simp [ZMod.card, Nat.add_sub_of_le h])

def rows (h : m ≤ n) : Fin m ↪ ZMod n :=
  ⟨fun i => decomp h (Sum.inl i), (decomp h).injective.comp Sum.inl_injective⟩

def term (n m : ℕ) [NeZero n] : ℝ :=
  if h : m ≤ n then (n.choose m : ℝ) *
    (∑ u : Fin m → Pick n, value (rows h) u) / (n : ℝ)^(2*m) else 0

private def padded (h : m ≤ n) (u : Fin m → Pick n) (d : Dir)
    (i : ZMod n) : ZMod n → ℝ :=
  Sum.elim (fun k => activity (u k) d) (fun _ _ => 1) ((decomp h).symm i)

private theorem padded_product (h : m ≤ n) (u : Fin m → Pick n) :
    (∏ d, plane d (padded h u d)) =
      (∏ d, mean n d) ^ (n-m) * ∏ i, piece (u i) := by
  have hl (d : Dir) :
      plane d (padded h u d) = mean n d ^ (n-m) * ∏ i, lin d (activity (u i) d) := by
    rw [plane, ← (decomp h).prod_comp, Fintype.prod_sum_type, mul_comm]
    simp [padded, mean]
  simp only [hl, prod_mul_distrib, ← prod_pow, piece]
  congr 1
  exact prod_comm

