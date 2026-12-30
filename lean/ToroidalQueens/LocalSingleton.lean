import ToroidalQueens.LocalMoment

/-!
# A uniform saving per singleton

For a sample of size m ≤ n/2, take q = √(n/(2m)). The quantity controlled
here is the normalized coefficient itself, with a factor q for every
label occurring once in its direction.
-/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

variable {I : Type} [DecidableEq I] {n : ℕ} [NeZero n]

def singles (s : Finset I) (f : I → ZMod n) : Finset I :=
  s.filter fun i => ∀ j ∈ s, i ≠ j → f i ≠ f j

theorem mem_singles {s : Finset I} {f : I → ZMod n} {i : I} :
    i ∈ singles s f ↔ i ∈ s ∧ (∀ j ∈ s, i ≠ j → f i ≠ f j) := mem_filter

private theorem singles_update (s : Finset I) (f : I → ZMod n) (i : I) {j : I} (hj : j ∈ s) :
    (singles s f).card ≤ (singles s (update f i (f j))).card + 2 := by
  have hs : ((singles s f).erase i).erase j ⊆ singles s (update f i (f j)) := by
    intro k hk
    obtain ⟨hkj,hk⟩ := mem_erase.mp hk
    obtain ⟨hki,hk⟩ := mem_erase.mp hk
    obtain ⟨hk,hu⟩ := mem_singles.mp hk
    refine mem_singles.mpr ⟨hk, fun l hl hkl => ?_⟩
    rw [update_of_ne hki]
    by_cases he : l = i
    · rw [he, update_self]
      exact hu j hj hkj
    · rw [update_of_ne he]
      exact hu l hl hkl
  have h := card_le_card hs
  rw [card_erase_eq_ite, card_erase_eq_ite] at h
  split_ifs at h <;> omega

private theorem singles_erase {s : Finset I} {f : I → ZMod n} {i j : I}
    (hj : j ∈ s) (hij : i ≠ j) (hf : f i = f j) :
    singles s f ⊆ s.erase i := by
  intro k hk
  obtain ⟨hk,hu⟩ := mem_singles.mp hk
  refine mem_erase.mpr ⟨?_,hk⟩
  rintro rfl
  exact hu j hj hij hf

variable (e : I ↪ ZMod n) (s : Finset I) (f : I → ZMod n) {q : ℝ}

private theorem duplicate_bound (hq : 1 ≤ q)
    (ih : ∀ t ⊂ s, ∀ g, |moment e t g| * q ^ (singles t g).card ≤ 4 ^ t.card)
    {i j : I} (hi : i ∈ s) (hj : j ∈ s) (hij : i ≠ j) (hf : f i = f j) :
    |moment e s f| * q ^ (singles s f).card ≤ 4 ^ s.card := by
  have hq' : 0 ≤ q := by linarith
  have h (t : Finset I) (ht : t ⊂ s) (hu : singles s f ⊆ t) :
      |moment e t f| * q ^ (singles s f).card ≤ 4 ^ (s.card - 1) := by
    have hs : singles s f ⊆ singles t f := by
      intro k hk
      exact mem_singles.mpr ⟨hu hk,fun l hl => (mem_singles.mp hk).2 l (ht.1 hl)⟩
    have hlt := card_lt_card ht
    exact (mul_le_mul_of_nonneg_left (pow_le_pow_right₀ hq (card_le_card hs))
      (abs_nonneg _)).trans ((ih t ht f).trans (pow_le_pow_right₀ (by norm_num) (by omega)))
  have hi' := singles_erase hj hij hf
  have hj' := singles_erase hi hij.symm hf.symm
  have ha := h _ (erase_ssubset hi) hi'
  have hb := h _ (erase_ssubset hj) hj'
  have hc := h ((s.erase i).erase j)
    (ssubset_of_subset_of_ssubset (erase_subset _ _) (erase_ssubset hi))
    (subset_erase.mpr ⟨hi',(subset_erase.mp hj').2⟩)
  have hs := card_pos.mpr ⟨i,hi⟩
  have hpow : (4 : ℝ) ^ s.card = 4 ^ (s.card - 1) * 4 := by
    rw [← pow_succ, Nat.sub_add_cancel hs]
  rw [moment_duplicate e s f hi hj hij hf, abs_neg, hpow]
  apply le_trans (mul_le_mul_of_nonneg_right ((abs_add_le _ _).trans
    (add_le_add (abs_add_le _ _) le_rfl)) (by positivity))
  linarith [show (0 : ℝ) ≤ 4 ^ (s.card - 1) by positivity]

private theorem absorb_singleton {m n q X Y : ℝ}
    (hq : 1 ≤ q) (hm : 0 ≤ m) (hn : 0 < n) (hs : 2*m*q^2 ≤ n)
    (hX : 0 ≤ X) (hY : 0 ≤ Y) (h : n*X ≤ m*(X + q^2*Y)) : X ≤ Y := by
  have hm' : 2*m ≤ n := by
    have hh : 1 ≤ q^2 := one_le_pow₀ hq
    nlinarith
  apply le_of_mul_le_mul_left _ hn
  linarith [mul_le_mul_of_nonneg_right hm' hX, mul_le_mul_of_nonneg_right hs hY]

theorem moment_bound (hq : 1 ≤ q) (hs : 2*(s.card : ℝ)*q^2 ≤ n) :
    |moment e s f| * q ^ (singles s f).card ≤ 4 ^ s.card := by
  have hq' : 0 ≤ q := by linarith
  induction s using Finset.strongInductionOn generalizing f with
  | _ s ih =>
    have ih' (t : Finset I) (ht : t ⊂ s) (g) :
        |moment e t g| * q ^ (singles t g).card ≤ 4 ^ t.card := by
      have hcard : (t.card : ℝ) ≤ s.card := by exact_mod_cast card_le_card ht.1
      exact ih t ht g (le_trans (by gcongr) hs)
    rcases eq_empty_or_nonempty s with h | ⟨i,hi⟩
    · simp [h, singles]
    by_cases hu : ∀ j ∈ s, i ≠ j → f i ≠ f j
    · have hn : (0 : ℝ) < n := by positivity
      apply absorb_singleton hq (Nat.cast_nonneg _) hn hs (by positivity) (by positivity)
      let b := (s.erase i).image f
      calc
        _ = |(n : ℝ) * moment e s f| * q ^ (singles s f).card := by
            rw [abs_mul, abs_of_pos hn, mul_assoc]
        _ ≤ ∑ y ∈ b, |moment e s f - moment e s (update f i y)| *
            q ^ (singles s f).card := by
          rw [moment_center e s f hi hu, ← sum_mul]
          exact mul_le_mul_of_nonneg_right (abs_sum_le_sum_abs _ _) (by positivity)
        _ ≤ ∑ _y ∈ b, (|moment e s f| * q ^ (singles s f).card + q^2*4^s.card) := by
          refine sum_le_sum fun y hy => ?_
          obtain ⟨j,hj,rfl⟩ := mem_image.mp hy
          obtain ⟨hji,hj⟩ := mem_erase.mp hj
          let g := update f i (f j)
          have hg : g i = g j := by simp [g,hji]
          have hb := duplicate_bound e s g hq ih' hi hj hji.symm hg
          refine le_trans (mul_le_mul_of_nonneg_right (abs_sub _ _) (by positivity)) ?_
          rw [add_mul]
          apply add_le_add le_rfl
          calc
            _ ≤ |moment e s g| * q ^ ((singles s g).card + 2) :=
              mul_le_mul_of_nonneg_left
                (pow_le_pow_right₀ hq (singles_update s f i hj)) (abs_nonneg _)
            _ = q^2 * (|moment e s g| * q ^ (singles s g).card) := by rw [pow_add]; ring
            _ ≤ _ := mul_le_mul_of_nonneg_left hb (sq_nonneg _)
        _ ≤ _ := by
          rw [sum_const, nsmul_eq_mul]
          have hb : (b.card : ℝ) ≤ s.card := by
            exact_mod_cast card_image_le.trans (card_le_card (erase_subset i s))
          exact mul_le_mul_of_nonneg_right hb (by positivity)
    · push_neg at hu
      obtain ⟨j,hj,hij,hf⟩ := hu
      exact duplicate_bound e s f hq ih' hi hj hij hf

end ToroidalQueens.Local
