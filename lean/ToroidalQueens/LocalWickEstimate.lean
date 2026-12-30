import ToroidalQueens.LocalWick
import ToroidalQueens.LocalPairBound

/-!
# The fixed-degree contribution of all isolated pairs

The recurrence is triangular in the number of rows. A pair uses one of
five masks on one cell, and its sign sum is −3. Forbidding the labels of
the other pairs eliminates at most 4mn of the n² cells.
-/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

variable {m n : ℕ} [NeZero n]

private def pairScale (n : ℕ) [NeZero n] (s : Finset (Fin m)) : ℝ :=
  (Fintype.card (Pick n) : ℝ)^(m-s.card) * (n : ℝ)^s.card

private theorem rest_card {s : Finset (Fin m)} {i j : Fin m} (hi : i ∈ s)
    (hj : j ∈ s.erase i) : (rest s i j).card + 2 = s.card := by
  unfold rest
  have h₁ := card_erase_add_one hj
  have h₂ := card_erase_add_one hi
  omega

private theorem rest_scale (n : ℕ) [NeZero n] {s : Finset (Fin m)} {i j : Fin m}
    (hi : i ∈ s) (hj : j ∈ s.erase i) :
    pairScale n (rest s i j)*(n : ℝ)^2 =
      (Fintype.card (Pick n) : ℝ)^2 * pairScale n s := by
  have hcard : s.card ≤ m := by simpa using card_le_univ s
  have h := rest_card hi hj
  unfold pairScale
  rw [show m-(rest s i j).card = 2+(m-s.card) by omega, pow_add, mul_assoc,
    mul_assoc, ← pow_add, h]

private def branch (n : ℕ) [NeZero n] (t : Finset (Fin m)) (F : ℝ → ℝ) : ℝ :=
  ∑ u : Sample m n,
    ((n : ℝ)^2 - (touched u t).card) * (F (wick t u) + 4 * F (-wick t u))

private def WickEstimate (n : ℕ) [NeZero n] (s : Finset (Fin m)) : Prop :=
  (∑ u : Sample m n, |wick s u|) ≤ allowance m s.card * pairScale n s ∧
  |(∑ u : Sample m n, wick s u) - pairMain s.card * pairScale n s| * n ≤
    allowance m s.card * pairScale n s

private theorem branch_estimate (hc : n.Coprime 2) {s : Finset (Fin m)} {i j : Fin m}
    (hi : i ∈ s) (hj : j ∈ s.erase i) (ht : WickEstimate n (rest s i j)) :
    let S := (Fintype.card (Pick n) : ℝ)^2 * pairScale n s
    let B := (8+12*(m : ℝ)) * allowance m (s.card-2) * S
    let Y := (-3) * pairMain (s.card-2) * S
    branch n (rest s i j) abs ≤ B ∧
    |branch n (rest s i j) id - Y| * n ≤ B := by
  let t := rest s i j
  have hcard : s.card-2 = t.card := by
    have h := rest_card hi hj
    change s.card-2 = (rest s i j).card
    omega
  have hd (u : Sample m n) :
      (0 : ℝ) ≤ (touched u t).card ∧ ((touched u t).card : ℝ) ≤ (m : ℝ)*4*n := by
    exact ⟨by positivity,by exact_mod_cast touched_card hc u t⟩
  have ha : 0 ≤ allowance m t.card * pairScale n t := by
    exact mul_nonneg (allowance_nonneg _ _) (by unfold pairScale; positivity)
  have h := wick_step (m : ℝ) (n : ℝ) (fun u : Sample m n => wick t u)
    (fun u => (touched u t).card) (pairMain t.card * pairScale n t)
    (allowance m t.card * pairScale n t) (by positivity) (by positivity) ha hd ht.1 ht.2
  dsimp only
  rw [hcard, ← rest_scale n hi hj]
  simpa only [branch, id_eq, t, mul_assoc] using h

private theorem estimate_empty (m n : ℕ) [NeZero n] :
    WickEstimate n (∅ : Finset (Fin m)) := by
  have hp (u : Sample m n) : Paired ∅ u := by simp [Paired]
  have hw (u : Sample m n) : wick ∅ u = 1 := by
    simp [wick,hp,sign,active,pairFactor]
  simp [WickEstimate, hw, pairScale, pairMain_zero, allowance, Sample, Fintype.card_fun]
  positivity

private theorem estimate_all (hc : n.Coprime 2) (s : Finset (Fin m)) : WickEstimate n s := by
  induction s using Finset.strongInductionOn with
  | _ s ih =>
    rcases eq_empty_or_nonempty s with h | ⟨i,hi⟩
    · rw [h]
      exact estimate_empty _ _
    have hcard := card_pos.mpr ⟨i,hi⟩
    have hn := Nat.pos_of_ne_zero (NeZero.ne n)
    have hp : 0 < (Fintype.card (Pick n) : ℝ)^2 := by rw [pick_card]; positivity
    let S := (Fintype.card (Pick n) : ℝ)^2 * pairScale n s
    let B := (8+12*(m : ℝ)) * allowance m (s.card-2) * S
    let Y := (-3) * pairMain (s.card-2) * S
    have hS : 0 ≤ S := by unfold S pairScale; positivity
    have hB : ((s.erase i).card : ℝ) * B ≤
        (Fintype.card (Pick n) : ℝ)^2 * (allowance m s.card * pairScale n s) := by
      rw [card_erase_of_mem hi]
      calc
        _ = ((s.card-1 : ℕ) : ℝ)*(8+12*(m : ℝ))*allowance m (s.card-2)*S := by
          unfold B
          ring
        _ ≤ allowance m s.card * S := mul_le_mul_of_nonneg_right (allowance_step m hcard) hS
        _ = _ := by unfold S; ring
    have hY : ((s.erase i).card : ℝ) * Y =
        (Fintype.card (Pick n) : ℝ)^2 * (pairMain s.card * pairScale n s) := by
      unfold Y
      rw [card_erase_of_mem hi, ← pairMain_step hcard]
      unfold S
      ring
    have ht := wick_fold (s.erase i) (fun j => branch n (rest s i j) abs)
      (fun j => branch n (rest s i j) id) (n : ℝ) B Y (by positivity) fun j hj =>
      branch_estimate hc hi hj (ih _ (Finset.ssubset_of_subset_of_ssubset
        (erase_subset j (s.erase i)) (erase_ssubset hi)))
    constructor
    · apply le_of_mul_le_mul_left _ hp
      rw [wick_recurrence n abs abs_zero hi]
      exact ht.1.trans hB
    · apply le_of_mul_le_mul_left _ hp
      have hmul (a : ℝ) :
          (Fintype.card (Pick n) : ℝ)^2 * |a| = |(Fintype.card (Pick n) : ℝ)^2 * a| := by
        rw [abs_mul, abs_of_pos hp]
      have hr := wick_recurrence n id rfl hi
      simp only [id_eq] at hr
      rw [← mul_assoc, hmul, mul_sub, hr, ← hY]
      exact ht.2.trans hB

theorem wick_estimate (hc : n.Coprime 2) (m : ℕ) :
    |(∑ u : Sample m n, wick univ u) - pairMain m * (n : ℝ)^m| * n ≤
      allowance m m * (n : ℝ)^m := by
  simpa [pairScale] using (estimate_all hc (univ : Finset (Fin m))).2

end ToroidalQueens.Local
