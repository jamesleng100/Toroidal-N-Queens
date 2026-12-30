import ToroidalQueens.PointwiseNetDefs

/-!
# An explicit sublinear word length

Put k = ⌊n^(1/4)⌋ and m = k³. The squared error is O(1/k). The
alphabet grows like k⁸, so the ninth exponential term suffices to absorb
its size into exp(c k) for any fixed positive c.
-/

noncomputable section

namespace ToroidalQueens.PNet

def alphabet (n : ℝ) := n * ((n + 1) * 4) + 1

def count (n : ℝ) (m : ℕ) := 1 + 16 * (((alphabet n)^m)^3 + n^3)

private theorem count_le {n : ℝ} {m : ℕ} (hn : 1 ≤ n) (hm : 1 ≤ m) :
    count n m ≤ (33 * alphabet n)^(m*3) := by
  have ha : n ≤ alphabet n := by unfold alphabet; nlinarith
  have h₁ := hn.trans ha
  have h₂ : n^3 ≤ (alphabet n)^(m*3) :=
    (pow_le_pow_left₀ (zero_le_one.trans hn) ha 3).trans
      (pow_le_pow_right₀ h₁ (by omega))
  have h₃ : 1 ≤ (alphabet n)^(m*3) := one_le_pow₀ h₁
  have h₄ : (33:ℝ) ≤ 33^(m*3) := by
    simpa only [pow_one] using
      pow_le_pow_right₀ (by norm_num : (1:ℝ) ≤ 33) (by omega : 1 ≤ m*3)
  rw [count, ← pow_mul, mul_pow]
  exact le_trans (by linarith only [h₂, h₃])
    (mul_le_mul_of_nonneg_right h₄ (zero_le_one.trans h₃))

private theorem alphabet_le {n k c : ℝ} (hn : 1 ≤ n) (hn' : n ≤ 16*k^4)
    (hk : 1 ≤ k) (hc : 0 < c)
    (h : 76032 * (Nat.factorial 9:ℝ) / c^9 ≤ k) :
    33 * alphabet n ≤ Real.exp (c*k) := by
  have he := (div_le_iff₀ (pow_pos hc 9)).mp h
  have hk' : 0 ≤ k := zero_le_one.trans hk
  calc
    _ ≤ 297 * n^2 := by unfold alphabet; nlinarith only [hn]
    _ ≤ 297 * (16*k^4)^2 := mul_le_mul_of_nonneg_left
      (pow_le_pow_left₀ (zero_le_one.trans hn) hn' 2) (by norm_num)
    _ = 76032 * k^8 := by ring
    _ ≤ (c*k)^9 / (Nat.factorial 9:ℝ) := by
      rw [le_div_iff₀ (by positivity)]
      linarith only [mul_le_mul_of_nonneg_right he (pow_nonneg hk' 8)]
    _ ≤ _ := Real.pow_div_factorial_le_exp (c*k) (mul_nonneg hc.le hk') 9

private theorem approximation_le {n k α : ℝ} (hn : 0 ≤ n) (hn' : n ≤ 16*k^4)
    (hk : 0 < k) (hα : 0 < α) (h : 320 * 1056^2 / α^2 ≤ k) :
    320 * (66*n / k^3)^2 / k^3 ≤ α^2 := by
  have ht : 66*n / k^3 ≤ 1056 * k := by
    rw [div_le_iff₀ (by positivity)]
    linarith only [hn']
  calc
    _ ≤ 320 * (1056*k)^2 / k^3 := by
      exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left
        (pow_le_pow_left₀ (by positivity) ht 2) (by norm_num)) (by positivity)
    _ = 320 * 1056^2 / k := by field_simp <;> ring
    _ ≤ _ := by
      rw [div_le_iff₀ hk, mul_comm (α^2)]
      exact (div_le_iff₀ (pow_pos hα 2)).mp h

theorem schedule {α rate : ℝ} (hα : 0 < α) (hrate : 0 < rate) :
    ∃ N : ℕ, ∀ n : ℕ, N ≤ n → ∃ m : ℕ, 0 < (m:ℝ) ∧ (m:ℝ) ≤ n ∧
      320 * (66 * (n:ℝ) / m)^2 / m ≤ α^2 ∧ count n m ≤ Real.exp (rate * n) := by
  let c := rate/3
  have hc : 0 < c := by unfold c; positivity
  let A := 320 * 1056^2 / α^2
  let B := 76032 * (Nat.factorial 9:ℝ) / c^9
  obtain ⟨K,hK⟩ := exists_nat_gt (max (1:ℝ) (max A B))
  refine ⟨K^4, ?_⟩
  intro n hn
  let k := Nat.sqrt (Nat.sqrt n)
  have hroot (j : ℕ) : j ≤ k ↔ j^4 ≤ n := by
    unfold k
    rw [Nat.le_sqrt', Nat.le_sqrt', ← pow_mul]
  have hk : max (1:ℝ) (max A B) ≤ k := hK.le.trans
    (Nat.cast_le.mpr ((hroot K).mpr hn))
  obtain ⟨hk₁,hk₂⟩ := max_le_iff.mp hk
  obtain ⟨hk₃,hk₄⟩ := max_le_iff.mp hk₂
  have hk' : 0 < (k:ℝ) := zero_lt_one.trans_le hk₁
  have h₁ : (k:ℝ)^4 ≤ n := by exact_mod_cast (hroot k).mp le_rfl
  have h₂ : (n:ℝ) ≤ 16*(k:ℝ)^4 := by
    have hh : n < (k+1)^4 := lt_of_not_ge (fun h => Nat.not_succ_le_self k ((hroot _).mpr h))
    have h' : (n:ℝ) ≤ ((k:ℝ)+1)^4 := by exact_mod_cast hh.le
    exact h'.trans ((pow_le_pow_left₀ (by positivity)
      (show (k:ℝ)+1 ≤ 2*k by linarith only [hk₁]) 4).trans_eq (by ring))
  have hn' : 1 ≤ (n:ℝ) := (one_le_pow₀ hk₁).trans h₁
  have hm : (1:ℕ) ≤ k^3 := by
    exact_mod_cast (one_le_pow₀ (n := 3) hk₁)
  refine ⟨k^3, by exact_mod_cast hm, ?_, ?_, ?_⟩
  · rw [Nat.cast_pow]
    exact (pow_le_pow_right₀ hk₁ (by decide : 3 ≤ 4)).trans h₁
  · rw [Nat.cast_pow]
    exact approximation_le (Nat.cast_nonneg _) h₂ hk' hα hk₃
  · have ha := alphabet_le hn' h₂ hk₁ hc hk₄
    calc
      _ ≤ _ := count_le hn' hm
      _ ≤ Real.exp (c*k) ^ (k^3*3) :=
        pow_le_pow_left₀ (by unfold alphabet; positivity) ha _
      _ = Real.exp (rate * (k:ℝ)^4) := by
        rw [← Real.exp_nat_mul]
        congr 1
        unfold c
        push_cast
        ring
      _ ≤ _ := Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left h₁ hrate.le)

end ToroidalQueens.PNet
