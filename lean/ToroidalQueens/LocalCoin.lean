import ToroidalQueens.LocalExposure

/-! # The conditional cost of exposing one more cell -/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

variable {m n : ℕ} [NeZero n]

def touched (u : Sample m n) (s : Finset (Fin m)) : Finset (Cell n) :=
  univ.filter fun x => (visible u s x).Nonempty

theorem touched_card (hc : n.Coprime 2) (u : Sample m n) (s : Finset (Fin m)) :
    (touched u s).card ≤ m * 4 * n := by
  let A (p : Fin m × Dir) : Finset (Cell n) :=
    univ.filter fun x => lab p.2 x = labels u p.2 p.1
  have hA (p : Fin m × Dir) : (A p).card = n := by
    have h := lab_sum hc p.2 (fun t => if t = labels u p.2 p.1 then (1 : ℕ) else 0)
    rw [← card_filter] at h
    simpa [A] using h
  have hs : touched u s ⊆ univ.biUnion A := by
    intro x hx
    obtain ⟨d,hd⟩ := (mem_filter.mp hx).2
    obtain ⟨j,_,he⟩ := (mem_filter.mp hd).2
    exact mem_biUnion.mpr ⟨(j,d), mem_univ _, mem_filter.mpr ⟨mem_univ _,he⟩⟩
  refine (card_le_card hs).trans (card_biUnion_le.trans ?_)
  simp [hA, Dir]

private def twice (u : Sample m n) (s : Finset (Fin m)) : Finset (Cell n) :=
  univ.filter fun x => 1 < (visible u s x).card

private theorem twice_card (hc : n.Coprime 2) (u : Sample m n) (s : Finset (Fin m)) :
    (twice u s).card ≤ (m * 4)^2 := by
  let A (p : (Fin m × Dir) × (Fin m × Dir)) : Finset (Cell n) :=
    univ.filter fun x => p.1.2 ≠ p.2.2 ∧ lab p.1.2 x = labels u p.1.2 p.1.1 ∧
      lab p.2.2 x = labels u p.2.2 p.2.1
  have hA (p) : (A p).card ≤ 1 := by
    refine card_le_one.mpr fun x hx y hy => ?_
    obtain ⟨hne,hx₁,hx₂⟩ := (mem_filter.mp hx).2
    obtain ⟨_,hy₁,hy₂⟩ := (mem_filter.mp hy).2
    exact (lab_bijective hc hne).1 (Prod.ext (hx₁.trans hy₁.symm) (hx₂.trans hy₂.symm))
  have hs : twice u s ⊆ univ.biUnion A := by
    intro x hx
    obtain ⟨d,hd,e,he,hne⟩ := one_lt_card.mp (mem_filter.mp hx).2
    obtain ⟨j,_,hj⟩ := (mem_filter.mp hd).2
    obtain ⟨k,_,hk⟩ := (mem_filter.mp he).2
    exact mem_biUnion.mpr ⟨((j,d),(k,e)), mem_univ _,
      mem_filter.mpr ⟨mem_univ _,hne,hj,hk⟩⟩
  refine (card_le_card hs).trans (card_biUnion_le.trans ((sum_le_sum fun p _ => hA p).trans ?_))
  simp [Dir, sq]

private theorem coin_majorant {q : ℝ} (hq : 1 ≤ q)
    (u : Sample m n) (s : Finset (Fin m)) (x : Cell n) :
    coin q u s x ≤ 1 + (if x ∈ touched u s then q^2 else 0) +
      (if x ∈ twice u s then q^4 else 0) +
      (if x ∈ s.image (fun i => (u i).1) then q^4 * (m : ℝ) else 0) := by
  have hq' : 0 ≤ q := by linarith
  unfold coin duplicate
  by_cases he : ∃ j ∈ s, x = (u j).1
  · have hx : x ∈ s.image (fun i => (u i).1) := by
      obtain ⟨j,hj,h⟩ := he
      exact mem_image.mpr ⟨j,hj,h.symm⟩
    rw [if_pos he, if_pos hx, pow_one]
    refine le_trans ?_ (le_add_of_nonneg_left (by split_ifs <;> positivity))
    exact mul_le_mul_of_nonneg_right (pow_le_pow_right₀ hq (by unfold seen; omega))
      (Nat.cast_nonneg _)
  rw [if_neg he, pow_zero, mul_one]
  refine le_trans ?_ (le_add_of_nonneg_right (by split_ifs <;> positivity))
  by_cases ht : 1 < (visible u s x).card
  · have hx : x ∈ twice u s := mem_filter.mpr ⟨mem_univ _,ht⟩
    have h : seen u s x = 2 := by unfold seen; omega
    rw [if_pos hx, h]
    exact le_add_of_nonneg_left (by split_ifs <;> positivity)
  refine le_trans ?_ (le_add_of_nonneg_right (by split_ifs <;> positivity))
  by_cases ht' : 0 < (visible u s x).card
  · have hx : x ∈ touched u s := mem_filter.mpr ⟨mem_univ _,card_pos.mp ht'⟩
    have h : seen u s x = 1 := by unfold seen; omega
    rw [if_pos hx, h]
    exact le_add_of_nonneg_left zero_le_one
  have h : seen u s x = 0 := by unfold seen; omega
  rw [h, mul_zero, pow_zero]
  exact le_add_of_nonneg_right (by split_ifs <;> positivity)

private theorem sum_flag (A : Finset (Cell n)) (w : ℝ) :
    (∑ x, if x ∈ A then w else 0) = (A.card : ℝ)*w := by
  rw [← sum_filter]
  simp [nsmul_eq_mul]

theorem sum_coin {q : ℝ} (hq : 1 ≤ q) (hm : (m : ℝ)*q^2 ≤ n)
    (hc : n.Coprime 2) (u : Sample m n) (s : Finset (Fin m)) :
    (∑ x : Cell n, coin q u s x) ≤ 22*(n : ℝ)^2 := by
  have hq' : 0 ≤ q := by linarith
  refine (sum_le_sum fun x _ => coin_majorant hq u s x).trans ?_
  simp only [sum_add_distrib, sum_flag, sum_const, card_univ, cell_card,
    nsmul_eq_mul, mul_one, Nat.cast_pow]
  have h₁ : ((touched u s).card : ℝ) ≤ (m : ℝ)*4*n := by
    exact_mod_cast touched_card hc u s
  have h₂ : ((twice u s).card : ℝ) ≤ ((m : ℝ)*4)^2 := by
    exact_mod_cast twice_card hc u s
  have h₃ : ((s.image (fun i => (u i).1)).card : ℝ) ≤ m := by
    exact_mod_cast card_image_le.trans (show s.card ≤ m by simpa using card_le_univ s)
  calc
    _ ≤ (n : ℝ)^2 + m*4*n*q^2 + (m*4)^2*q^4 + m*(q^4 * (m : ℝ)) := by gcongr
    _ = (n : ℝ)^2 + 4*n*(m*q^2) + 17*(m*q^2)^2 := by ring
    _ ≤ (n : ℝ)^2 + 4*n*n + 17*n^2 := by gcongr
    _ = _ := by ring

end ToroidalQueens.Local
