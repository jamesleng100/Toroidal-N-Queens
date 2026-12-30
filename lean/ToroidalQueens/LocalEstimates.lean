import ToroidalQueens.LocalAggregate
import ToroidalQueens.LocalPairMoment
import ToroidalQueens.LocalWickEstimate

/-! # The fixed-degree error and the uniform tail estimate -/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

variable {m n : ℕ} [NeZero n] {r : ℝ}

def base : ℝ := 4^4 * 220

def cap (m : ℕ) : ℝ := (base * m)^m

theorem cap_nonneg (m : ℕ) : 0 ≤ cap m := by unfold cap base; positivity

theorem cap_eq (m n : ℕ) :
    (4^4 : ℝ)^m * (220 * (m : ℝ) * n)^m = cap m * (n : ℝ)^m := by
  unfold cap base
  rw [← mul_pow, ← mul_pow]
  congr 1
  ring

theorem scale_choice (hm : 0 < m) (hr : 1 ≤ r) (hn : 2 * (m : ℝ) * r^6 ≤ n) :
    ∃ q : ℝ, r^3 ≤ q ∧ 2*(m : ℝ)*q^2 = n := by
  have hp : 0 < 2*(m : ℝ) := by positivity
  let q := Real.sqrt ((n : ℝ)/(2*m))
  have hs : q^2 = (n : ℝ)/(2*m) := Real.sq_sqrt (by positivity)
  have hs' : (r^3)^2 ≤ q^2 := by
    rw [hs, ← pow_mul, le_div_iff₀ hp, mul_comm]
    exact hn
  have hq : 0 ≤ q := Real.sqrt_nonneg _
  refine ⟨q,by nlinarith,?_⟩
  rw [hs, mul_div_cancel₀ _ hp.ne']

theorem sample_tail (hc : n.Coprime 2) (e : Fin m ↪ ZMod n) (hm : 0 < m)
    (hr : 1 ≤ r) (hrm : r^2 ≤ (m : ℝ)) (hn : 2 * (m : ℝ) * r^6 ≤ n) :
    r^m * |∑ u : Sample m n, value e u| ≤ cap m * (n : ℝ)^m := by
  obtain ⟨q,hq,hb⟩ := scale_choice hm hr hn
  have hq₁ : 1 ≤ q := (one_le_pow₀ hr).trans hq
  have hr₀ : 0 ≤ r := by linarith
  refine le_trans (mul_le_mul_of_nonneg_left (abs_sum_le_sum_abs _ _) (by positivity)) ?_
  rw [← cap_eq]
  refine aggregate (e := 2) hc hr hq hrm hb univ ?_ (value e) (by positivity)
    (fun u _ => value_bound e u hq₁ hb.le)
  intro u _
  rw [show 6*m+m = 7*m by omega]
  exact gains_sum_rep hc u

private theorem paired_error (hc : n.Coprime 2) (e : Fin m ↪ ZMod n)
    (hm : 0 < m) (hr : 1 ≤ r) {q : ℝ} (hq : r^3 ≤ q) (hb : 2*(m : ℝ)*q^2 = n) :
    r * (∑ u : Sample m n with Paired univ u, |value e u - wick univ u|) ≤
      4 * (cap m * (n : ℝ)^m) := by
  have hr₀ : 0 ≤ r := by linarith
  have hrm : r^0 ≤ (m : ℝ) := by rw [pow_zero]; exact_mod_cast hm
  have hrq : r ≤ q := by
    exact le_trans (by simpa only [pow_one] using
      (pow_le_pow_right₀ hr (show 1 ≤ 3 by decide))) hq
  have hsolos (u : Sample m n) (hu : Paired univ u) : solos u = 0 := by
    rw [solos_eq]
    exact sum_eq_zero fun d _ => by rw [couples_empty_singles (paired_couples hu d),card_empty]
  let A := univ.filter (fun u : Sample m n => Paired univ u)
  have hA (u) (_ : u ∈ A) :
      (6*m+0)*Fintype.card (Order m) ≤ 3*(∑ p, gains u p) + 0 * ∑ p, reps u p := by
    have h := gains_sum u
    rw [Nat.add_zero, Nat.zero_mul, Nat.add_zero]
    nlinarith
  let w := fun u : Sample m n => r * (value e u - wick univ u)
  have hw (u) (hu : u ∈ A) : |w u| * q^solos u ≤ 4*(4^4 : ℝ)^m := by
    have hp := (mem_filter.mp hu).2
    unfold w
    rw [hsolos u hp, pow_zero, mul_one, abs_mul, abs_of_nonneg hr₀, mul_comm]
    exact (mul_le_mul_of_nonneg_left hrq (abs_nonneg _)).trans
      (value_paired e (hr.trans hrq) hb.le hp)
  have h := aggregate (k := 0) hc hr hq hrm hb A hA w (by positivity) hw
  rw [pow_zero, one_mul, mul_assoc, cap_eq] at h
  simpa only [A, w, abs_mul, abs_of_nonneg hr₀, ← mul_sum] using h

private theorem unpaired_error (hc : n.Coprime 2) (e : Fin m ↪ ZMod n)
    (hm : 0 < m) (hr : 1 ≤ r) {q : ℝ} (hq : r^3 ≤ q) (hb : 2*(m : ℝ)*q^2 = n) :
    r * (∑ u : Sample m n with ¬Paired univ u, |value e u - wick univ u|) ≤
      cap m * (n : ℝ)^m := by
  have hq₁ : 1 ≤ q := (one_le_pow₀ hr).trans hq
  have hrm : r^0 ≤ (m : ℝ) := by rw [pow_zero]; exact_mod_cast hm
  let A := univ.filter (fun u : Sample m n => ¬Paired univ u)
  have hA (u) (hu : u ∈ A) :
      (6*m+1)*Fintype.card (Order m) ≤ 3*(∑ p, gains u p) + 0 * ∑ p, reps u p := by
    rw [zero_mul, add_zero]
    exact gains_sum_bad hc u (mem_filter.mp hu).2
  have hw (u) (hu : u ∈ A) :
      |value e u - wick univ u| * q ^ solos u ≤ (4^4 : ℝ)^m := by
    rw [wick, if_neg (mem_filter.mp hu).2, sub_zero]
    exact value_bound e u hq₁ hb.le
  have h := aggregate (k := 1) hc hr hq hrm hb A hA
    (fun u => value e u - wick univ u) (by positivity) hw
  rw [pow_one, cap_eq] at h
  exact h

def errConst (m : ℕ) : ℝ := 5 * cap m + allowance m m

theorem errConst_nonneg (m : ℕ) : 0 ≤ errConst m :=
  add_nonneg (mul_nonneg (by norm_num) (cap_nonneg m)) (allowance_nonneg _ _)

theorem sample_error (hc : n.Coprime 2) (e : Fin m ↪ ZMod n)
    (hm : 0 < m) (hr : 1 ≤ r) (hn : 2 * (m : ℝ) * r^6 ≤ n) :
    r * |(∑ u : Sample m n, value e u) - pairMain m * (n : ℝ)^m| ≤
      errConst m * (n : ℝ)^m := by
  have hr₀ : 0 ≤ r := by linarith
  have hm₁ : (1 : ℝ) ≤ m := by exact_mod_cast hm
  have hrn : r ≤ (n : ℝ) := by
    have h : r ≤ r^6 := by simpa only [pow_one] using pow_le_pow_right₀ hr
      (show 1 ≤ 6 by decide)
    nlinarith [mul_le_mul_of_nonneg_right hm₁ (show 0 ≤ r^6 by positivity)]
  obtain ⟨q,hq,hb⟩ := scale_choice hm hr hn
  have hp := paired_error hc e hm hr hq hb
  have hu := unpaired_error hc e hm hr hq hb
  have h := add_le_add hp hu
  rw [← mul_add, sum_filter_add_sum_filter_not] at h
  have hw := wick_estimate hc m
  have hw' := (mul_le_mul_of_nonneg_right hrn (abs_nonneg
    ((∑ u : Sample m n, wick univ u) - pairMain m * (n : ℝ)^m)))
  rw [mul_comm (n : ℝ)] at hw'
  refine (mul_le_mul_of_nonneg_left (abs_sub_le _ (∑ u : Sample m n, wick univ u) _) hr₀).trans ?_
  rw [mul_add, ← sum_sub_distrib]
  refine (add_le_add ((mul_le_mul_of_nonneg_left
    (abs_sum_le_sum_abs _ _) hr₀).trans h) (hw'.trans hw)).trans_eq ?_
  unfold errConst
  ring

end ToroidalQueens.Local
