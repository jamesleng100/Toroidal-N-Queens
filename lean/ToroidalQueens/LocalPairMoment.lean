import ToroidalQueens.LocalPairs
import ToroidalQueens.LocalSingleton

/-! # The error per isolated pair -/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

variable {m n : ℕ} [NeZero n] {s : Finset (Fin m)} {f : Fin m → ZMod n} {i j : Fin m}

private theorem couples_erase (h : Couples s f) (hi : i ∈ s) (hj : j ∈ s)
    (hji : j ≠ i) (he : f j = f i)
    (hu : ∀ k ∈ s, k ≠ i → f k = f i → k = j) :
    Couples ((s.erase i).erase j) f := by
  intro k hk
  obtain ⟨hkj,hk⟩ := mem_erase.mp hk
  obtain ⟨hki,hk⟩ := mem_erase.mp hk
  obtain ⟨l,hl,hlk,hl',hl''⟩ := h k hk
  have hne : f k ≠ f i := fun h' => hkj (hu k hk hki h')
  have hli : l ≠ i := fun h' => hne (hl'.symm.trans (congrArg f h'))
  have hlj : l ≠ j := fun h' => hne (hl'.symm.trans ((congrArg f h').trans he))
  exact ⟨l,mem_erase.mpr ⟨hlj,mem_erase.mpr ⟨hli,hl⟩⟩,hlk,hl',
    fun a ha => hl'' a (mem_erase.mp (mem_erase.mp ha).2).2⟩

private theorem singleton_partner (hi : i ∈ s) (hj : j ∈ s)
    (hji : j ≠ i) (he : f j = f i)
    (hu : ∀ k ∈ s, k ≠ i → f k = f i → k = j) :
    j ∈ singles (s.erase i) f ∧ i ∈ singles (s.erase j) f := by
  constructor
  · refine mem_singles.mpr ⟨mem_erase.mpr ⟨hji,hj⟩, fun k hk hjk he' => ?_⟩
    exact hjk.symm (hu k (mem_erase.mp hk).2 (mem_erase.mp hk).1 (he'.symm.trans he))
  · refine mem_singles.mpr ⟨mem_erase.mpr ⟨hji.symm,hi⟩, fun k hk hik he' => ?_⟩
    exact (mem_erase.mp hk).1 (hu k (mem_erase.mp hk).2 hik.symm he'.symm)

variable (e : Fin m ↪ ZMod n) {q : ℝ}

private theorem singleton_moment (hq : 1 ≤ q) (hm : 2 * (m : ℝ) * q^2 ≤ n)
    (hs : (singles s f).Nonempty) :
    |moment e s f| * q ≤ 4 ^ s.card := by
  have h : (s.card : ℝ) ≤ m := by
    exact_mod_cast (show s.card ≤ m by simpa using card_le_univ s)
  have h' : 2*(s.card : ℝ)*q^2 ≤ n := le_trans (by gcongr) hm
  have hq' : q ≤ q^(singles s f).card := by
    simpa only [pow_one] using pow_le_pow_right₀ hq
      (show 1 ≤ (singles s f).card from card_pos.mpr hs)
  exact (mul_le_mul_of_nonneg_left hq' (abs_nonneg _)).trans (moment_bound e _ _ hq h')

theorem couples_moment (hq : 1 ≤ q) (hm : 2 * (m : ℝ) * q^2 ≤ n)
    (h : Couples s f) :
    |moment e s f - pairFactor s.card| * q ≤ 4 ^ s.card := by
  induction s using Finset.strongInductionOn with
  | _ s ih =>
    rcases eq_empty_or_nonempty s with h0 | ⟨i,hi⟩
    · simp [h0, pairFactor]
    obtain ⟨j,hj,hji,he,hu⟩ := h i hi
    obtain ⟨hs,ht⟩ := singleton_partner hi hj hji he hu
    have ha := singleton_moment e hq hm ⟨j,hs⟩
    have hb := singleton_moment e hq hm ⟨i,ht⟩
    have hc := ih _ (Finset.ssubset_of_subset_of_ssubset (erase_subset _ _) (erase_ssubset hi))
      (couples_erase h hi hj hji he hu)
    let t := (s.erase i).erase j
    have hct : t.card + 1 = (s.erase i).card :=
      card_erase_add_one (mem_erase.mpr ⟨hji,hj⟩)
    have hci := card_erase_add_one hi
    have hcj := card_erase_add_one hj
    have hs' : s.card = t.card + 2 := by omega
    rw [← hct] at ha
    rw [show (s.erase j).card = t.card + 1 by omega] at hb
    rw [hs', pairFactor_add_two, moment_duplicate e s f hi hj hji.symm he.symm]
    change |-(moment e (s.erase i) f + moment e (s.erase j) f + moment e t f) -
      -pairFactor t.card| * q ≤ 4^(t.card+2)
    rw [show ∀ a b c d : ℝ, -(a+b+c) - -d = -(a+b+(c-d)) from
      fun a b c d => by ring, abs_neg]
    have hq' : 0 ≤ q := by linarith
    have hh (a b c : ℝ) : |a+b+c| *q ≤ |a| *q + |b| *q + |c| *q := by
      rw [← add_mul, ← add_mul]
      exact mul_le_mul_of_nonneg_right
        ((abs_add_le _ _).trans (add_le_add (abs_add_le _ _) le_rfl)) hq'
    refine (hh _ _ _).trans ((add_le_add (add_le_add ha hb) hc).trans ?_)
    change (4 : ℝ)^(t.card+1) + 4^(t.card+1) + 4^t.card ≤ 4^(t.card+2)
    rw [pow_add, pow_add]
    linarith [show (0 : ℝ) ≤ 4 ^ t.card by positivity]

private theorem prod_error {I : Type} (s : Finset I) (x y : I → ℝ)
    {K : ℝ} (hK : 1 ≤ K) (hq : 1 ≤ q)
    (hx : ∀ i, |x i| ≤ K) (hy : ∀ i, |y i| = 1)
    (hxy : ∀ i, |x i-y i| *q ≤ K) :
    |(∏ i ∈ s, x i) - (∏ i ∈ s, y i)| * q ≤ (s.card : ℝ)*K^s.card := by
  have hq' : 0 ≤ q := by linarith
  have hK' : 0 ≤ K := by linarith
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    rw [prod_insert hi, prod_insert hi, card_insert_of_not_mem hi, Nat.cast_add, Nat.cast_one]
    have h : x i * (∏ j ∈ s, x j) - y i * (∏ j ∈ s, y j) =
        x i * ((∏ j ∈ s, x j) - ∏ j ∈ s, y j) + (x i-y i) * ∏ j ∈ s, y j := by ring
    rw [h]
    refine (mul_le_mul_of_nonneg_right (abs_add_le _ _) hq').trans ?_
    have hY : |∏ j ∈ s, y j| = 1 := by rw [abs_prod]; simp [hy]
    rw [add_mul, abs_mul, abs_mul, hY, mul_one, mul_assoc, pow_succ]
    refine (add_le_add (mul_le_mul (hx i) ih (by positivity) hK') (hxy i)).trans ?_
    nlinarith [mul_le_mul_of_nonneg_right (one_le_pow₀ (n := s.card) hK) hK']

theorem value_paired (hq : 1 ≤ q) (hm : 2 * (m : ℝ) * q^2 ≤ n)
    {u : Sample m n} (h : Paired univ u) :
    |value e u - wick univ u| * q ≤ 4 * (4^4 : ℝ)^m := by
  have hd (d : Dir) : (active u univ d).card ≤ m := by
    simpa using card_le_univ (active u univ d)
  have hx (d : Dir) :
      |moment e (active u univ d) (labels u d)| ≤ 4^m := by
    have hs : ((active u univ d).card : ℝ) ≤ m := by exact_mod_cast hd d
    have hb := moment_bound e (active u univ d) (labels u d) hq (le_trans (by gcongr) hm)
    rw [couples_empty_singles (paired_couples h d), card_empty, pow_zero, mul_one] at hb
    exact hb.trans (pow_le_pow_right₀ (by norm_num) (hd d))
  rw [value, wick, if_pos h, sign]
  refine (prod_error _ _ _ (one_le_pow₀ (by norm_num : (1 : ℝ) ≤ 4)) hq hx
    (fun d => abs_pairFactor _) (fun d => ?_)).trans_eq ?_
  · exact (couples_moment e hq hm (paired_couples h d)).trans
      (pow_le_pow_right₀ (by norm_num) (hd d))
  · rw [card_univ, Fintype.card_fin, Nat.cast_ofNat, ← pow_mul, Nat.mul_comm, pow_mul]

end ToroidalQueens.Local
