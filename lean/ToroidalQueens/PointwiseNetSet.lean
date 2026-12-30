import ToroidalQueens.PointwiseNetFlat
import ToroidalQueens.PointwiseNetDerivative
import ToroidalQueens.PointwiseNetSchedule

/-! # A single net for board derivatives and all phase overlaps -/

noncomputable section
open Finset ComplexConjugate
open scoped Classical

namespace ToroidalQueens.PNet

variable {n m : ℕ} [NeZero n]

abbrev Index (n m : ℕ) [NeZero n] :=
  Fin 4 × Axis × (Triple (ZMod n) m ⊕ Parameters n)

def vector (hc : n.Coprime 2) (d : Fin 4) :
    Triple (ZMod n) m ⊕ Parameters n → ZMod n → ℂ
  | .inl w => (turn hc d).image w
  | .inr v => flatVector v d

def probe (hc : n.Coprime 2) (i : Index n m) :=
  test i.1 i.2.1 (vector hc i.1 i.2.2)

def tests (hc : n.Coprime 2) (m : ℕ) : Finset (Label (ZMod n) → ℂ) :=
  insert 0 ((univ : Finset (Index n m)).image (probe hc))

theorem tests_zero (hc : n.Coprime 2) (m : ℕ) : 0 ∈ tests hc m := mem_insert_self _ _

theorem tests_unit (hc : n.Coprime 2) (m : ℕ) :
    ∀ s ∈ tests hc m, E s ≤ 1 := by
  intro s hs
  rcases mem_insert.mp hs with rfl | h
  · rw [E_zero]; exact zero_le_one
  · obtain ⟨i,_,rfl⟩ := mem_image.mp h
    exact test_le _ _ _

theorem tests_card (hc : n.Coprime 2) (m : ℕ) :
    ((tests hc m).card : ℝ) ≤ count n m := by
  have h : (tests hc m).card ≤ Fintype.card (Index n m) + 1 := by
    unfold tests
    exact (card_insert_le _ _).trans
      (Nat.succ_le_succ (card_image_le.trans_eq card_univ))
  have he : ((Fintype.card (Index n m) + 1:ℕ) : ℝ) = count n m := by
    have hA : Fintype.card Axis = 4 := by decide
    simp only [Index, Triple, Word, Parameters, Fintype.card_prod, Fintype.card_sum,
      Fintype.card_fun, Fintype.card_fin, card_letter, ZMod.card, hA, Fintype.card_bool,
      count, alphabet]
    push_cast
    ring
  exact (Nat.cast_le.mpr h).trans_eq he

theorem tests_bound (hc : n.Coprime 2) {r : Label (ZMod n) → ℂ} {τ : ℝ}
    (ht : ∀ s ∈ tests hc m, (∑ i, r i * conj (s i)).re ≤ τ)
    (d : Fin 4) (j : Triple (ZMod n) m ⊕ Parameters n)
    (h : E (vector hc d j) ≤ 4) :
    ‖∑ x, slot r d x * vector hc d j x‖ ≤ 4 * τ := by
  apply norm_test _ _ h
  intro b
  exact ht (probe hc (d,b,j))
    (mem_insert_of_mem (mem_image_of_mem _ (mem_univ (d,b,j))))

end ToroidalQueens.PNet
