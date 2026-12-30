import ToroidalQueens.LocalCoin
import ToroidalQueens.LocalResample

/-!
# Product estimate for every exposure ordering

Resample the last still relevant row. Its cost has bounded conditional
average and none of the earlier costs changes.
-/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

variable {m n : ℕ} [NeZero n]

omit [NeZero n] in
private theorem coin_update (q : ℝ) (u : Sample m n) (s : Finset (Fin m))
    {i : Fin m} (hi : i ∉ s) (v : Pick n) (x : Cell n) :
    coin q (update u i v) s x = coin q u s x := by
  have h (j : Fin m) (hj : j ∈ s) : update u i v j = u j :=
    update_of_ne (ne_of_mem_of_not_mem hj hi) _ _
  have hvis : visible (update u i v) s x = visible u s x := by
    ext d
    simp only [visible,mem_filter,mem_univ,true_and,labels]
    exact exists_congr fun j => and_congr_right fun hj => by rw [h j hj]
  have hdup : duplicate (update u i v) s x = duplicate u s x := by
    have he : (∃ j ∈ s, x = (update u i v j).1) ↔ ∃ j ∈ s, x = (u j).1 :=
      exists_congr fun j => and_congr_right fun hj => by rw [h j hj]
    simp only [duplicate,he]
  rw [coin, coin, hdup, seen, seen, hvis]

private def partBill (q : ℝ) (p : Order m) (s : Finset (Fin m)) (u : Sample m n) : ℝ :=
  ∏ i ∈ s, coin q u (past p i) (u i).1

omit [NeZero n] in
private theorem part_update (q : ℝ) (p : Order m) (s : Finset (Fin m))
    (u : Sample m n) {i : Fin m} (hi : i ∈ s) (hmax : ∀ j ∈ s, p j ≤ p i) (v : Pick n) :
    partBill q p s (update u i v) = coin q u (past p i) v.1 * partBill q p (s.erase i) u := by
  have hmi : i ∉ past p i := by simp [mem_past]
  rw [partBill, ← mul_prod_erase _ _ hi, coin_update _ _ _ hmi, update_self, partBill]
  congr 1
  refine prod_congr rfl fun j hj => ?_
  obtain ⟨hne,hj⟩ := mem_erase.mp hj
  have hmj : i ∉ past p j := fun h => (not_lt_of_ge (hmax j hj)) (mem_past.mp h)
  rw [coin_update _ _ _ hmj, update_of_ne hne]

theorem pick_card_real (n : ℕ) [NeZero n] :
    (Fintype.card (Pick n) : ℝ) = (n : ℝ)^2 * 5 := by rw [pick_card]; push_cast; rfl

theorem sample_card_real (m n : ℕ) [NeZero n] :
    (Fintype.card (Sample m n) : ℝ) = ((n : ℝ)^2 * 5)^m := by
  unfold Sample
  rw [Fintype.card_fun, Fintype.card_fin, Nat.cast_pow, pick_card_real]

private theorem sum_coin_pick {q : ℝ} (hq : 1 ≤ q) (hm : (m : ℝ)*q^2 ≤ n)
    (hc : n.Coprime 2) (u : Sample m n) (s : Finset (Fin m)) :
    (∑ v : Pick n, coin q u s v.1) ≤ (Fintype.card (Pick n) : ℝ)*22 := by
  rw [Fintype.sum_prod_type, pick_card_real]
  simp only [sum_const, card_univ, mask_card, nsmul_eq_mul, Nat.cast_ofNat, ← mul_sum]
  linarith [sum_coin hq hm hc u s]

private theorem sum_part {q : ℝ} (hq : 1 ≤ q) (hm : (m : ℝ)*q^2 ≤ n)
    (hc : n.Coprime 2) (p : Order m) (s : Finset (Fin m)) :
    (∑ u : Sample m n, partBill q p s u) ≤ 22^s.card * Fintype.card (Sample m n) := by
  have hq' : 0 ≤ q := by linarith
  induction s using Finset.strongInductionOn with
  | _ s ih =>
    rcases eq_empty_or_nonempty s with h | h
    · simp [h, partBill]
    obtain ⟨i,hi,hmax⟩ := s.exists_max_image p h
    have hn := Nat.pos_of_ne_zero (NeZero.ne n)
    have hpick : (0 : ℝ) < Fintype.card (Pick n) := by rw [pick_card_real]; positivity
    apply le_of_mul_le_mul_left _ hpick
    rw [← sum_update _ i]
    calc
      _ ≤ ∑ u : Sample m n, (Fintype.card (Pick n) : ℝ) * 22 *
            partBill q p (s.erase i) u := by
        refine sum_le_sum fun u _ => ?_
        simp_rw [part_update q p s u hi hmax]
        rw [← sum_mul]
        exact mul_le_mul_of_nonneg_right (sum_coin_pick hq hm hc u _)
          (prod_nonneg fun _ _ => coin_nonneg hq' _ _ _)
      _ ≤ (Fintype.card (Pick n) : ℝ)*22 *
          (22^(s.erase i).card * Fintype.card (Sample m n)) := by
        rw [← mul_sum]
        exact mul_le_mul_of_nonneg_left (ih _ (erase_ssubset hi)) (by positivity)
      _ = _ := by
        rw [← card_erase_add_one hi, pow_succ]
        ring

theorem sum_bill {q : ℝ} (hq : 1 ≤ q) (hm : (m : ℝ)*q^2 ≤ n)
    (hc : n.Coprime 2) (p : Order m) :
    (∑ u : Sample m n, bill q u p) ≤ (110*(n : ℝ)^2)^m := by
  have h := sum_part hq hm hc p univ
  rw [card_univ, Fintype.card_fin, sample_card_real, ← mul_pow] at h
  refine h.trans_eq ?_
  congr 1
  ring

end ToroidalQueens.Local
