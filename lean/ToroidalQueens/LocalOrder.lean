import ToroidalQueens.LocalNeighbors

/-!
# Averaging the exposure score

Pair each order with its reversal. Two specified neighbors straddle a
row in at least one third of the orders, as seen by interchanging
the priority of that row with each neighbor.
-/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

variable {m n : ℕ} [NeZero n]

def revp (p : Order m) : Order m := Fin.revPerm * p

private theorem sum_revp (f : Order m → ℕ) : (∑ p, f (revp p)) = ∑ p, f p :=
  (Equiv.mulLeft (Fin.revPerm : Order m)).sum_comp f

theorem mem_rev {p : Order m} {i j : Fin m} : j ∈ past (revp p) i ↔ p i < p j := by
  rw [mem_past]
  exact Fin.rev_lt_rev

theorem past_or_rev (p : Order m) {i j : Fin m} (h : j ≠ i) :
    j ∈ past p i ∨ j ∈ past (revp p) i := by
  rw [mem_past, mem_rev]
  exact lt_or_gt_of_ne (p.injective.ne h)

private def splitAt (i j k : Fin m) (p : Order m) : ℕ :=
  if (p j < p i ∧ p i < p k) ∨ (p k < p i ∧ p i < p j) then 1 else 0

private theorem straddle_sum {i j k : Fin m} (hj : j ≠ i) (hk : k ≠ i) (hjk : j ≠ k) :
    Fintype.card (Order m) ≤ 3 * ∑ p, splitAt i j k p := by
  have h (p : Order m) : 1 ≤ splitAt i j k p + splitAt i j k (p * Equiv.swap i j) +
      splitAt i j k (p * Equiv.swap i k) := by
    have hj' := p.injective.ne hj
    have hk' := p.injective.ne hk
    have hjk' := p.injective.ne hjk
    simp only [splitAt, Equiv.Perm.mul_apply, Equiv.swap_apply_left,
      Equiv.swap_apply_right, Equiv.swap_apply_of_ne_of_ne hk hjk.symm,
      Equiv.swap_apply_of_ne_of_ne hj hjk]
    split_ifs <;> omega
  have hs := sum_le_sum (s := univ) fun p _ => h p
  simp only [sum_const, card_univ, smul_eq_mul, mul_one, sum_add_distrib] at hs
  have hr (τ : Order m) : (∑ p, splitAt i j k (p * τ)) = ∑ p, splitAt i j k p :=
    (Equiv.mulRight τ).sum_comp _
  rw [hr,hr] at hs
  omega

private theorem three_labels (u : Sample m n) (p : Order m) (i : Fin m) :
    3 ≤ (lone u i).card + (visible u (past p i) (u i).1).card +
      (visible u (past (revp p) i) (u i).1).card := by
  have hs : colors (u i).2 ⊆
      (lone u i ∪ visible u (past p i) (u i).1) ∪ visible u (past (revp p) i) (u i).1 := by
    intro d hd
    rw [mem_union, mem_union]
    by_cases h : d ∈ lone u i
    · exact .inl (.inl h)
    obtain ⟨j,hj,_,he⟩ := shared_of_not_lone hd h
    rcases past_or_rev p hj with h' | h'
    · exact .inl (.inr (mem_filter.mpr ⟨mem_univ _,j,h',he⟩))
    · exact .inr (mem_filter.mpr ⟨mem_univ _,j,h',he⟩)
  exact (colors_card _).trans ((card_le_card hs).trans
    ((card_union_le _ _).trans (Nat.add_le_add_right (card_union_le _ _) _)))

def gain (u : Sample m n) (i : Fin m) (p : Order m) : ℕ :=
  (lone u i).card + 2 * seen u (past p i) (u i).1

def rep (u : Sample m n) (i : Fin m) (p : Order m) : ℕ :=
  duplicate u (past p i) (u i).1

private theorem visible_pos (u : Sample m n) {i j : Fin m} {p : Order m}
    (h : hits (u i) (u j)) (hj : j ∈ past p i) :
    0 < (visible u (past p i) (u i).1).card := by
  obtain ⟨d,hd⟩ := h
  exact card_pos.mpr ⟨d,mem_filter.mpr ⟨mem_univ _,j,hj,hd⟩⟩

theorem gain_sum (u : Sample m n) (i : Fin m) :
    2 * Fintype.card (Order m) ≤ ∑ p, gain u i p := by
  have h (p : Order m) : 4 ≤ gain u i p + gain u i (revp p) := by
    have ht := three_labels u p i
    unfold gain seen
    omega
  have hs := sum_le_sum (s := univ) fun p _ => h p
  rw [sum_const, card_univ, smul_eq_mul, sum_add_distrib, sum_revp] at hs
  omega

