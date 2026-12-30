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
  (Equiv.mulLeft (Fin.revPerm : Order m)).bijective.sum_comp f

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
    (Equiv.mulRight τ).bijective.sum_comp (splitAt i j k)
  rw [hr,hr] at hs
  omega

omit [NeZero n] in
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

omit [NeZero n] in
private theorem visible_pos (u : Sample m n) {i j : Fin m} {p : Order m}
    (h : hits (u i) (u j)) (hj : j ∈ past p i) :
    0 < (visible u (past p i) (u i).1).card := by
  obtain ⟨d,hd⟩ := h
  exact card_pos.mpr ⟨d,mem_filter.mpr ⟨mem_univ _,j,hj,hd⟩⟩

omit [NeZero n] in
theorem gain_sum (u : Sample m n) (i : Fin m) :
    2 * Fintype.card (Order m) ≤ ∑ p, gain u i p := by
  have h (p : Order m) : 4 ≤ gain u i p + gain u i (revp p) := by
    have ht := three_labels u p i
    unfold gain seen
    omega
  have hs := sum_le_sum (s := univ) fun p _ => h p
  rw [sum_const, card_univ, smul_eq_mul, sum_add_distrib, sum_revp] at hs
  omega

omit [NeZero n] in
theorem gain_sum_wide (u : Sample m n) {i : Fin m} (hw : Wide u i) :
    7 * Fintype.card (Order m) ≤ 3 * ∑ p, gain u i p := by
  rcases hw with hl | ⟨j,k,hj,hk,hjk,h₁,h₂⟩
  · have h (p : Order m) : 6 ≤ gain u i p + gain u i (revp p) := by
      have ht := three_labels u p i
      have hs := card_pos.mpr hl
      unfold gain seen
      omega
    have hs := sum_le_sum (s := univ) fun p _ => h p
    rw [sum_const, card_univ, smul_eq_mul, sum_add_distrib, sum_revp] at hs
    omega
  · have h (p : Order m) :
        4 + 2 * splitAt i j k p ≤ gain u i p + gain u i (revp p) := by
      have ht := three_labels u p i
      unfold gain seen splitAt
      split
      · rename_i h
        rcases h with ⟨ha,hb⟩ | ⟨ha,hb⟩
        · have ha' := visible_pos u h₁ (mem_past.mpr ha)
          have hb' := visible_pos u h₂ (mem_rev.mpr hb)
          omega
        · have ha' := visible_pos u h₂ (mem_past.mpr ha)
          have hb' := visible_pos u h₁ (mem_rev.mpr hb)
          omega
      · omega
    have hs := sum_le_sum (s := univ) fun p _ => h p
    rw [sum_add_distrib, sum_const, card_univ, smul_eq_mul, ← mul_sum,
      sum_add_distrib, sum_revp] at hs
    have ht := straddle_sum hj hk hjk
    omega

theorem gain_sum_rep (hc : n.Coprime 2) (u : Sample m n) (i : Fin m) :
    7 * Fintype.card (Order m) ≤ 3 * (∑ p, gain u i p) + 2 * ∑ p, rep u i p := by
  by_cases hw : Wide u i
  · exact (gain_sum_wide u hw).trans (Nat.le_add_right _ _)
  obtain ⟨j,hj,he,_,_⟩ := neighbor_of_narrow hc u i hw
  have hr (p : Order m) (hp : j ∈ past p i) : rep u i p = 1 := by
    unfold rep duplicate
    rw [if_pos ⟨j,hp,he.symm⟩]
  have h (p : Order m) : 1 ≤ rep u i p + rep u i (revp p) := by
    rcases past_or_rev p hj with h | h
    · rw [hr p h]; omega
    · rw [hr _ h]; omega
  have hs := sum_le_sum (s := univ) fun p _ => h p
  rw [sum_const, card_univ, smul_eq_mul, sum_add_distrib, sum_revp] at hs
  have ht := gain_sum u i
  omega

def gains (u : Sample m n) (p : Order m) := ∑ i, gain u i p
def reps (u : Sample m n) (p : Order m) := ∑ i, rep u i p
def solos (u : Sample m n) := ∑ i, (lone u i).card

omit [NeZero n] in
theorem gains_sum (u : Sample m n) :
    2 * m * Fintype.card (Order m) ≤ ∑ p, gains u p := by
  unfold gains
  rw [sum_comm]
  have h := sum_le_sum (s := univ) fun i _ => gain_sum u i
  rw [sum_const, card_univ, Fintype.card_fin, smul_eq_mul] at h
  exact le_trans (le_of_eq (by ring)) h

theorem gains_sum_bad (hc : n.Coprime 2) (u : Sample m n) (hb : ¬Paired univ u) :
    (6 * m + 1) * Fintype.card (Order m) ≤ 3 * ∑ p, gains u p := by
  obtain ⟨j,hj⟩ := wide_of_not_paired hc u hb
  have h (i : Fin m) :
      6 * Fintype.card (Order m) + (if i = j then Fintype.card (Order m) else 0) ≤
        3 * ∑ p, gain u i p := by
    by_cases he : i = j
    · subst i
      rw [if_pos rfl]
      have h := gain_sum_wide u hj
      omega
    rw [if_neg he]
    have h := gain_sum u i
    omega
  have hs := sum_le_sum (s := univ) fun i _ => h i
  rw [sum_add_distrib, sum_const, card_univ, Fintype.card_fin, smul_eq_mul,
    sum_ite_eq', if_pos (mem_univ _), ← mul_sum, sum_comm] at hs
  refine le_trans ?_ hs
  exact le_of_eq (by ring)

theorem gains_sum_rep (hc : n.Coprime 2) (u : Sample m n) :
    7 * m * Fintype.card (Order m) ≤
      3 * (∑ p, gains u p) + 2 * ∑ p, reps u p := by
  have hs := sum_le_sum (s := univ) fun i _ => gain_sum_rep hc u i
  rw [sum_const, card_univ, Fintype.card_fin, smul_eq_mul, sum_add_distrib,
    ← mul_sum, ← mul_sum] at hs
  unfold gains reps
  rw [sum_comm, sum_comm (f := fun p i => rep u i p)]
  refine le_trans ?_ hs
  exact le_of_eq (by ring)

end ToroidalQueens.Local
