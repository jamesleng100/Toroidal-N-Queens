import ToroidalQueens.LocalPairs
import ToroidalQueens.LocalCoin

/-! # Removing an isolated pair -/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

variable {m n : ℕ} [NeZero n]

def rest (s : Finset (Fin m)) (i j : Fin m) := (s.erase i).erase j

theorem mem_rest {s : Finset (Fin m)} {i j k : Fin m} :
    k ∈ rest s i j ↔ k ∈ s ∧ k ≠ i ∧ k ≠ j := by
  simp [rest, and_left_comm, and_comm, and_assoc]

theorem mem_touched {s : Finset (Fin m)} {u : Sample m n} {v : Pick n} :
    v.1 ∈ touched u s ↔ ∃ k ∈ s, hits v (u k) := by
  constructor
  · intro h
    obtain ⟨d,hd⟩ := (mem_filter.mp h).2
    obtain ⟨k,hk,he⟩ := (mem_filter.mp hd).2
    exact ⟨k,hk,d,he⟩
  · rintro ⟨k,hk,d,he⟩
    exact mem_filter.mpr ⟨mem_univ _,d,mem_filter.mpr ⟨mem_univ _,k,hk,he⟩⟩

def Edge (s : Finset (Fin m)) (u : Sample m n) (i j : Fin m) : Prop :=
  u i = u j ∧ (u i).1 ∉ touched u (rest s i j)

variable {s : Finset (Fin m)} {u : Sample m n} {i j : Fin m}

theorem edge_iff :
    Edge s u i j ↔ u j = u i ∧ ∀ k ∈ s, k ≠ i → hits (u i) (u k) → k = j := by
  constructor
  · rintro ⟨he,h⟩
    refine ⟨he.symm,fun k hk hki hh => ?_⟩
    by_contra hkj
    exact h (mem_touched.mpr ⟨k,mem_rest.mpr ⟨hk,hki,hkj⟩,hh⟩)
  · rintro ⟨he,h⟩
    refine ⟨he.symm,fun hh => ?_⟩
    obtain ⟨k,hk,ht⟩ := mem_touched.mp hh
    obtain ⟨hk,hki,hkj⟩ := mem_rest.mp hk
    exact hkj (h k hk hki ht)

theorem edge_rest (hi : i ∈ s) (hj : j ∈ s) (hji : j ≠ i) (h : Edge s u i j) :
    Paired s u ↔ Paired (rest s i j) u := by
  have hmiss (k : Fin m) (hk : k ∈ rest s i j) (l : Fin m) (hl : l ∈ s)
      (hh : hits (u k) (u l)) : l ∈ rest s i j := by
    have h₀ : ¬hits (u k) (u i) := fun ht =>
      h.2 (mem_touched.mpr ⟨k,hk,hits_symm ht⟩)
    refine mem_rest.mpr ⟨hl,?_,?_⟩
    · exact fun he => h₀ (he ▸ hh)
    · intro he
      rw [he, ← h.1] at hh
      exact h₀ hh
  constructor
  · intro hp k hk
    obtain ⟨l,hl,hlk,he,hu⟩ := hp k (mem_rest.mp hk).1
    exact ⟨l,hmiss k hk l hl (by rw [he]; exact hits_self _), hlk,he,
      fun a ha => hu a (mem_rest.mp ha).1⟩
  intro hp k hk
  obtain ⟨he,hu⟩ := edge_iff.mp h
  by_cases hki : k = i
  · subst k
    exact ⟨j,hj,hji,he,hu⟩
  by_cases hkj : k = j
  · subst k
    refine ⟨i,hi,hji.symm,h.1,fun l hl hlj hh => ?_⟩
    by_contra hli
    rw [he] at hh
    exact hlj (hu l hl hli hh)
  have hk' := mem_rest.mpr ⟨hk,hki,hkj⟩
  obtain ⟨l,hl,hlk,hel,hul⟩ := hp k hk'
  exact ⟨l,(mem_rest.mp hl).1,hlk,hel, fun a ha hak hh =>
    hul a (hmiss k hk' a ha hh) hak hh⟩

def maskSign : Mask → ℝ
  | none => 1
  | some _ => -1

theorem maskSign_none : maskSign none = 1 := rfl

theorem maskSign_some (d : Dir) : maskSign (some d) = -1 := rfl

private theorem sign_product (t : Mask) :
    (∏ d, if t = some d then (1 : ℝ) else -1) = maskSign t := by
  cases t with
  | none => simp (config := {decide := true}) only [Fin.prod_univ_four, maskSign, if_true, if_false]; norm_num
  | some d => fin_cases d <;> simp (config := {decide := true}) only [Fin.prod_univ_four, maskSign, if_true, if_false] <;> norm_num

omit [NeZero n] in
private theorem active_rest (d : Dir) :
    active u (rest s i j) d = ((active u s d).erase i).erase j := by
  ext k
  simp [active,rest,and_assoc,and_left_comm,and_comm]

omit [NeZero n] in
private theorem sign_rest (hi : i ∈ s) (hj : j ∈ s) (hji : j ≠ i) (he : u i = u j) :
    sign s u = maskSign (u i).2 * sign (rest s i j) u := by
  rw [sign, sign, ← sign_product, ← prod_mul_distrib]
  apply prod_congr rfl
  intro d _
  rw [active_rest]
  by_cases h : (u i).2 = some d
  · have hi' : i ∉ active u s d := by simp [active,h]
    have hj' : j ∉ active u s d := by simp [active,← he,h]
    rw [if_pos h, one_mul, erase_eq_of_not_mem hi', erase_eq_of_not_mem hj']
  have hi' : i ∈ active u s d := mem_filter.mpr ⟨hi,h⟩
  have hj' : j ∈ (active u s d).erase i :=
    mem_erase.mpr ⟨hji, mem_filter.mpr ⟨hj,by rw [← he]; exact h⟩⟩
  have hc : (active u s d).card = (((active u s d).erase i).erase j).card + 2 := by
    have h₁ := card_erase_add_one hi'
    have h₂ := card_erase_add_one hj'
    omega
  rw [if_neg h, hc, pairFactor_add_two, neg_one_mul]

theorem wick_rest (hi : i ∈ s) (hj : j ∈ s) (hji : j ≠ i) (h : Edge s u i j) :
    wick s u = maskSign (u i).2 * wick (rest s i j) u := by
  by_cases hp : Paired s u
  · rw [wick, wick, if_pos hp, if_pos ((edge_rest hi hj hji h).mp hp)]
    exact sign_rest hi hj hji h.1
  · rw [wick, wick, if_neg hp, if_neg (mt (edge_rest hi hj hji h).mpr hp), mul_zero]

end ToroidalQueens.Local
