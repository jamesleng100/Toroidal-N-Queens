import ToroidalQueens.LocalExposure

/-!
# Detecting isolated pairs

A row with no singleton has at least three shared labels. If it has
only one neighbor, the neighbor must be the same cell. Applying this
observation at both endpoints also identifies the masks.
-/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

variable {m n : ℕ} [NeZero n]

def Wide (u : Sample m n) (i : Fin m) : Prop :=
  (lone u i).Nonempty ∨ ∃ j k, j ≠ i ∧ k ≠ i ∧ j ≠ k ∧ hits (u i) (u j) ∧ hits (u i) (u k)

def colors (t : Mask) : Finset Dir := univ.filter fun d => t ≠ some d

theorem colors_card (t : Mask) : 3 ≤ (colors t).card := by revert t; decide

theorem mem_colors {d : Dir} {t : Mask} : d ∈ colors t ↔ t ≠ some d := by simp [colors]

omit [NeZero n] in
theorem shared_of_not_lone {u : Sample m n} {i : Fin m} {d : Dir}
    (hd : d ∈ colors (u i).2) (h : d ∉ lone u i) :
    ∃ j, j ≠ i ∧ (u j).2 ≠ some d ∧ labels u d i = labels u d j := by
  have ha : i ∈ active u univ d := mem_filter.mpr ⟨mem_univ _,mem_colors.mp hd⟩
  have hs : ¬ ∀ j ∈ active u univ d, i ≠ j → labels u d i ≠ labels u d j :=
    fun hu => h (mem_filter.mpr ⟨mem_univ _,mem_singles.mpr ⟨ha,hu⟩⟩)
  push_neg at hs
  obtain ⟨j,hj,hij,he⟩ := hs
  exact ⟨j,hij.symm,(mem_filter.mp hj).2,he⟩

theorem neighbor_of_narrow (hc : n.Coprime 2) (u : Sample m n) (i : Fin m)
    (h : ¬ Wide u i) :
    ∃ j, j ≠ i ∧ (u j).1 = (u i).1 ∧ colors (u i).2 ⊆ colors (u j).2 ∧
      ∀ k, k ≠ i → hits (u i) (u k) → k = j := by
  have hu (d : Dir) (hd : d ∈ colors (u i).2) :=
    shared_of_not_lone (i := i) (u := u) hd (fun hl => h (.inl ⟨d,hl⟩))
  obtain ⟨d,hd,e,he,hde⟩ := one_lt_card.mp
    (show 1 < (colors (u i).2).card from lt_of_lt_of_le (by decide) (colors_card _))
  obtain ⟨j,hj,_,hj'⟩ := hu d hd
  have huniq (k : Fin m) (hk : k ≠ i) (hh : hits (u i) (u k)) : k = j := by
    by_contra hne
    exact h (.inr ⟨k,j,hk,hj,hne,hh,⟨d,hj'⟩⟩)
  have heq (a : Dir) (ha : a ∈ colors (u i).2) :
      a ∈ colors (u j).2 ∧ labels u a i = labels u a j := by
    obtain ⟨k,hk,hm,heq⟩ := hu a ha
    rw [huniq k hk ⟨a,heq⟩] at hm heq
    exact ⟨mem_colors.mpr hm,heq⟩
  refine ⟨j,hj,?_,fun a ha => (heq a ha).1,huniq⟩
  exact (lab_bijective hc hde).1 (Prod.ext hj'.symm (heq e he).2.symm)

theorem wide_of_not_paired (hc : n.Coprime 2) (u : Sample m n)
    (h : ¬Paired univ u) : ∃ i, Wide u i := by
  by_contra! hne
  apply h
  intro i _
  obtain ⟨j,hj,he,hij,huniq⟩ := neighbor_of_narrow hc u i (hne i)
  obtain ⟨k,_,_,hjk,huniq'⟩ := neighbor_of_narrow hc u j (hne j)
  have hk : i = k := huniq' i hj.symm ⟨0, by rw [he]⟩
  rw [← hk] at hjk
  have hinj : Injective colors := by
    intro a b
    exact (show ∀ a b, colors a = colors b → a = b by decide) a b
  exact ⟨j,mem_univ _,hj,Prod.ext he (hinj (Subset.antisymm hjk hij)),
    fun k _ => huniq k⟩

end ToroidalQueens.Local
