import ToroidalQueens.LocalEstimates
import ToroidalQueens.LocalExpansion
import ToroidalQueens.LocalRatios

/-!
# The local limit

The local calculation works along all positive odd orders. The proof
uses that any two different directions label every cell uniquely.

* `local_identity` extracts the four permutation averages exactly.
  In degree m, each row picks a cell and one of five masks. At least
  three directions remain active, and the summand `value` is a product
  of four centered moments. Division by the fourth power of the
  permutation density has already taken place.
* With q² = n/(2m), `value_bound` saves a factor q for each active
  direction label that occurs only once. For each ordering of the rows,
  `sum_bill` bounds the cost of repetitions, charging q² per direction
  seen before, up to two directions, and m extra for a repeated cell.
  Averaging over orderings in `sum_bill_lower` gives a gain on every
  assignment except disjoint pairs. The extra charge for a repeated
  cell supplies a geometric estimate even when there are many pairs.
* For paired assignments, `value_paired` and `wick_estimate` give the
  leading contribution. A pair contributes +1 for the full mask and
  −1 for each of the four other masks, giving a signed sum of −3.
  In particular, the contributions at even degrees sum to exp(−3/2).
* For fixed positive m, `sample_error` bounds the error after scaling
  by a constant depending on m divided by r whenever n ≥ 2mr⁶ and
  r ≥ 1. For the geometric tail, `sample_tail` uses a fixed r large
  enough to dominate the exponential growth of the coarse bounds.
  `summed_limit` then permits a fixed small proportional cutoff.
-/

noncomputable section
open Function Finset Filter
open scoped Classical Topology

namespace ToroidalQueens.Local

def scaledRows (N : OddOrder) (m : ℕ) : ℝ :=
  if h : m ≤ N.val then
    (∑ u : Sample m N.val, value (rows h) u) / (N.val : ℝ)^m else 0

theorem term_factor (N : OddOrder) (m : ℕ) :
    term N.val m = chooseRatio N.val m * scaledRows N m := by
  by_cases h : m ≤ N.val
  · rw [term, chooseRatio, scaledRows, dif_pos h, dif_pos h,
      Nat.mul_comm 2 m, pow_mul, sq, div_mul_div_comm]
  · simp [term, scaledRows, h]

theorem scaledRows_zero (N : OddOrder) : scaledRows N 0 = 1 := by
  have h0 : 0 ≤ N.val := Nat.zero_le _
  have h (u : Sample 0 N.val) : value (rows h0) u = 1 := by
    have ha (d : Dir) : active u univ d = ∅ := by
      exact eq_empty_of_forall_not_mem fun i => Fin.elim0 i
    unfold value
    exact prod_eq_one fun d _ => by rw [ha, moment_empty]
  rw [scaledRows, dif_pos h0]
  simp [h, Sample, Fintype.card_fun]

private theorem scaled_error {m : ℕ} {r : ℝ} (hm : 0 < m) (hr : 1 ≤ r) (N : OddOrder)
    (h : m ≤ N.val) (hn : 2 * (m : ℝ) * r^6 ≤ (N.val : ℝ)) :
    r * |scaledRows N m - pairMain m| ≤ errConst m := by
  have hp : 0 < (N.val : ℝ)^m := pow_pos (by exact_mod_cast N.property.1) _
  have he (x : ℝ) :
      x/(N.val : ℝ)^m - pairMain m = (x - pairMain m*(N.val : ℝ)^m)/(N.val : ℝ)^m := by
    rw [sub_div, mul_div_cancel_right₀ _ hp.ne']
  rw [scaledRows, dif_pos h, he, abs_div, abs_of_pos hp, ← mul_div_assoc, div_le_iff₀ hp]
  exact sample_error N.property.2 (rows h) hm hr hn

theorem scaledRows_limit (m : ℕ) :
    Tendsto (fun N => scaledRows N m) growing (𝓝 (pairMain m)) := by
  rcases Nat.eq_zero_or_pos m with h | hm
  · simp only [h,scaledRows_zero,pairMain_zero]
    exact tendsto_const_nhds
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  obtain ⟨k,hk⟩ := exists_nat_gt (errConst m / ε)
  let r := (k : ℝ)+1
  have hr : 1 ≤ r := by unfold r; linarith [Nat.cast_nonneg (α := ℝ) k]
  have he : errConst m < r*ε := (div_lt_iff₀ hε).mp (by unfold r; linarith)
  filter_upwards [grows.eventually (eventually_ge_atTop m),
    eventually_real (2 * (m : ℝ) * r^6)] with N hN hN'
  rw [Real.dist_eq]
  have hb := (scaled_error hm hr N hN hN').trans_lt he
  exact lt_of_mul_lt_mul_left hb (by linarith)

theorem term_limit (m : ℕ) :
    Tendsto (fun N : OddOrder => term N.val m) growing (𝓝 (coefficient m)) := by
  have ht := ((chooseRatio_limit m).comp grows).mul (scaledRows_limit m)
  simp only [term_factor, coefficient, comp_def, one_div, inv_mul_eq_div] at ht ⊢
  exact ht

private theorem term_bound {m : ℕ} {r : ℝ} (N : OddOrder)
    (hm : 0 < m) (hr : 1 ≤ r) (h : m ≤ N.val)
    (hrm : r^2 ≤ (m : ℝ)) (hn : 2*(m : ℝ)*r^6 ≤ (N.val : ℝ)) :
    |term N.val m| ≤ (envelope/r)^m := by
  rw [term_factor, scaledRows, dif_pos h]
  exact normalized_bound N.property.1 (by linarith) _
    (sample_tail N.property.2 (rows h) hm hr hrm hn)

theorem term_sum {δ : ℝ} (hδ : 0 < δ) (hd : δ ≤ width) :
    Tendsto (fun N : OddOrder => ∑ m ∈ range (cut δ N + 1), term N.val m) growing
      (𝓝 (Real.exp (-(3 : ℝ)/2))) := by
  obtain ⟨R,hR⟩ := exists_nat_gt (slope^2)
  refine summed_limit R hδ envelope_nonneg (fun N k => term N.val k) term_limit ?_ ?_
  · intro N m h
    rcases Nat.eq_zero_or_pos m with rfl | hm
    · simp [term_factor, scaledRows_zero, chooseRatio]
    have hr : (1 : ℝ)^2 ≤ m := by rw [one_pow]; exact_mod_cast (show 1 ≤ m from hm)
    simpa only [div_one] using term_bound N hm le_rfl
      (cut_le hδ hd N h) hr (cut_small hδ hd N h)
  · intro N m h hm
    have hr : slope^2 ≤ (m : ℝ) := hR.le.trans (by exact_mod_cast hm)
    have hm' : 0 < m := by
      have h₁ := (one_le_pow₀ slope_ge).trans hr
      exact (show 1 ≤ m by exact_mod_cast h₁)
    simpa only [envelope_div] using term_bound N hm' slope_ge
      (cut_le hδ hd N h) hr (cut_size hδ hd N h)

theorem scaled_limit {δ : ℝ} (hδ : 0 < δ) (hd : δ ≤ width) :
    Tendsto (fun N : OddOrder =>
      (∑ m ∈ range (cut δ N + 1), term N.val m) / Real.exp (-(3 : ℝ)/2))
      growing (𝓝 1) := by
  have h := (term_sum hδ hd).div_const (Real.exp (-(3 : ℝ)/2))
  rw [div_self (Real.exp_pos _).ne'] at h
  exact h

end ToroidalQueens.Local

namespace ToroidalQueens

open Local

/-- The local polynomial contributes one copy of the local scale, with
    relative error tending to zero at each sufficiently small fixed cutoff. -/
theorem local_limit : LocalLimit := by
  refine ⟨width,width_pos,fun δ hδ hd ε hε => ?_⟩
  have he := Metric.tendsto_nhds.mp (scaled_limit hδ hd) ε hε
  rw [growing, eventually_comap] at he
  obtain ⟨M,hM⟩ := eventually_atTop.1 he
  refine ⟨M,?_⟩
  intro n inst hn hc
  let N : OddOrder := ⟨n,Nat.pos_of_ne_zero (NeZero.ne n),coprime_two hc⟩
  have hk : ⌊δ * (n : ℝ)⌋₊ ≤ n := cut_le hδ hd N le_rfl
  have h := hM n hn N rfl
  rw [Real.dist_eq] at h
  rw [local_identity (coprime_two hc) hk, ← Complex.ofReal_one, ← Complex.ofReal_sub,
    Complex.norm_real, Real.norm_eq_abs]
  exact h

end ToroidalQueens
