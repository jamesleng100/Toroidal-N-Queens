import ToroidalQueens.Basic

/-!
# Pólya's criterion

The sum identities are kept integral until divisibility by n has been
extracted. In particular, division by 2 or 3 in a residue ring is never
used to rule out bad orders.
-/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens

section Moments
variable {R : Type*} [CommRing R] [Fintype R] {f : R → R}

theorem IsBoard.sum_eq_zero (hf : IsBoard f) : ∑ x : R, x = 0 := by
  have h := hf.2.1.sum_comp (fun x => x)
  rw [sum_add_distrib, hf.1.sum_comp (fun x => x)] at h
  exact add_left_cancel (h.trans (add_zero _).symm)

theorem IsBoard.twice_sum_sq_eq_zero (hf : IsBoard f) :
    2 * (∑ x : R, x ^ 2) = 0 := by
  have h : (∑ x, ((f x + x) ^ 2 + (f x - x) ^ 2)) =
      ∑ x, ((f x) ^ 2 + (f x) ^ 2 + (x ^ 2 + x ^ 2)) := by
    apply sum_congr rfl
    intro x _
    ring
  simp only [sum_add_distrib, hf.2.1.sum_comp (fun x => x ^ 2),
    hf.2.2.sum_comp (fun x => x ^ 2), hf.1.sum_comp (fun x => x ^ 2)] at h
  rw [two_mul]
  exact add_left_cancel (h.symm.trans (add_zero _).symm)

end Moments

variable {n : ℕ} [NeZero n]

/-- Sum over the canonical representatives without any division in ZMod. -/
theorem sum_residues {A : Type*} [AddCommMonoid A] (g : ZMod n → A) :
    ∑ x, g x = ∑ i ∈ range n, g (i : ZMod n) := by
  refine sum_bij (fun x _ => x.val) ?_ ?_ ?_ ?_
  · exact fun x _ => mem_range.mpr (ZMod.val_lt x)
  · intro x _ y _ h
    simpa only [ZMod.natCast_zmod_val] using congrArg (fun i : ℕ => (i : ZMod n)) h
  · intro i hi
    exact ⟨(i : ZMod n), mem_univ _, ZMod.val_natCast_of_lt (mem_range.mp hi)⟩
  · intro x _
    rw [ZMod.natCast_zmod_val]

private theorem first_moment_nat (m : ℕ) :
    2 * (∑ i ∈ range m, i) + m = m ^ 2 := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [sum_range_succ]
    calc
      _ = (2 * (∑ i ∈ range m, i) + m) + (2 * m + 1) := by ring
      _ = _ := by rw [ih]; ring

private theorem second_moment_nat (m : ℕ) :
    6 * (∑ i ∈ range m, i ^ 2) + 3 * m ^ 2 = 2 * m ^ 3 + m := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [sum_range_succ]
    calc
      _ = (6 * (∑ i ∈ range m, i ^ 2) + 3 * m ^ 2) + (6*m^2 + 6*m + 3) := by ring
      _ = _ := by rw [ih]; ring

theorem IsBoard.coprime_six {f : ZMod n → ZMod n} (hf : IsBoard f) :
    n.Coprime 6 := by
  have hn : 0 < n := Nat.pos_of_ne_zero (NeZero.ne n)
  have d₁ : n ∣ ∑ i ∈ range n, i := by
    rw [← ZMod.natCast_zmod_eq_zero_iff_dvd, Nat.cast_sum]
    exact (sum_residues (fun x : ZMod n => x)).symm.trans hf.sum_eq_zero
  have d₂ : n ∣ 2 * (∑ i ∈ range n, i ^ 2) := by
    rw [← ZMod.natCast_zmod_eq_zero_iff_dvd, Nat.cast_mul, Nat.cast_two, Nat.cast_sum]
    simp only [Nat.cast_pow]
    rw [← sum_residues (fun x : ZMod n => x ^ 2)]
    exact hf.twice_sum_sq_eq_zero
  obtain ⟨a, ha⟩ := d₁
  obtain ⟨b, hb⟩ := d₂
  have odd : 2 * a + 1 = n := by
    apply Nat.eq_of_mul_eq_mul_left hn
    calc
      n * (2 * a + 1) = 2 * (n * a) + n := by ring
      _ = n * n := by rw [← ha, first_moment_nat, pow_two]
  have modThree : 3 * b + 3 * n = 2 * n ^ 2 + 1 := by
    apply Nat.eq_of_mul_eq_mul_left hn
    calc
      n * (3 * b + 3 * n) = 3 * (n * b) + 3 * n ^ 2 := by ring
      _ = 6 * (∑ i ∈ range n, i ^ 2) + 3 * n ^ 2 := by rw [← hb]; ring
      _ = n * (2 * n ^ 2 + 1) := by rw [second_moment_nat]; ring
  apply Nat.Coprime.symm
  change (2 * 3 : ℕ).Coprime n
  rw [Nat.coprime_mul_iff_left, Nat.prime_two.coprime_iff_not_dvd,
    Nat.prime_three.coprime_iff_not_dvd]
  constructor
  · omega
  · rintro ⟨k, rfl⟩
    have e : 2 * (3 * k) ^ 2 + 1 = 18 * k ^ 2 + 1 := by ring
    rw [e] at modThree
    omega

omit [NeZero n] in
theorem mul_bijective (k : ℕ) (hk : k.Coprime n) :
    Bijective (fun x : ZMod n => (k : ZMod n) * x) := by
  rw [← ZMod.coe_unitOfCoprime k hk]
  exact (ZMod.unitOfCoprime k hk).mulLeft_bijective

omit [NeZero n] in
theorem double_board (h : n.Coprime 6) : IsBoard (fun x : ZMod n => 2 * x) := by
  have hc : (2 * 3 : ℕ).Coprime n := h.symm
  obtain ⟨h₂, h₃⟩ := Nat.coprime_mul_iff_left.mp hc
  refine ⟨?_, ?_, ?_⟩
  · simpa only [Nat.cast_two] using mul_bijective 2 h₂
  · have he : (fun x : ZMod n => 2*x + x) = (fun x : ZMod n => (↑(3 : ℕ)) * x) := by
      funext x
      push_cast
      ring
    rw [he]
    exact mul_bijective 3 h₃
  · simpa only [two_mul, add_sub_cancel_right] using (bijective_id : Bijective (@id (ZMod n)))

/-- Pólya's existence criterion, including order one. -/
theorem polya (n : ℕ) [NeZero n] : 0 < T n ↔ n.Coprime 6 := by
  unfold T
  rw [Fintype.card_pos_iff]
  exact ⟨fun ⟨f⟩ => f.property.coprime_six, fun h => ⟨⟨_, double_board h⟩⟩⟩

theorem inadmissible (h : ¬n.Coprime 6) : T n = 0 :=
  Nat.eq_zero_of_not_pos (mt (polya n).mp h)

end ToroidalQueens
