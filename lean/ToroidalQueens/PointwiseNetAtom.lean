import ToroidalQueens.PointwiseNetEnergy

/-!
# A finite dictionary of coordinate atoms

At a coordinate of modulus t the amplitude is 8n/(⌊nt⌋+1).
This has both t times the amplitude bounded by 8 and t divided by
the amplitude bounded by (t² + 1/n)/8.
-/

noncomputable section
open Finset
open scoped Classical

namespace ToroidalQueens.PNet

variable {I J : Type} [Fintype I] [Fintype J]

abbrev Axis := Bool × Bool

def axis (b : Axis) : ℂ :=
  (if b.1 then 1 else -1) * (if b.2 then 1 else Complex.I)

theorem axis_norm (b : Axis) : ‖axis b‖ = 1 := by
  rcases b with ⟨b,c⟩
  cases b <;> cases c <;> simp [axis]

private def sign (x : ℝ) := decide (0 ≤ x)

private theorem sign_mul (x : ℝ) :
    ((|x| : ℝ) : ℂ) * (if sign x then 1 else -1) = (x:ℂ) := by
  by_cases hx : 0 ≤ x
  · simp [sign, hx, abs_of_nonneg hx]
  · simp [sign, hx, abs_of_neg (lt_of_not_ge hx)]

omit [Fintype J] in
theorem two_axes (z : ℂ) (u : J → ℂ) :
    ∃ b c : Axis, z • u =
      ((|z.re| : ℝ) : ℂ) • (axis b • u) + ((|z.im| : ℝ) : ℂ) • (axis c • u) := by
  refine ⟨(sign z.re, true), (sign z.im, false), ?_⟩
  rw [← mul_smul, ← mul_smul, ← add_smul]
  change z • u =
    (((|z.re|:ℝ):ℂ) * ((if sign z.re then 1 else -1) * 1) +
      ((|z.im|:ℝ):ℂ) * ((if sign z.im then 1 else -1) * Complex.I)) • u
  rw [mul_one, ← mul_assoc, sign_mul, sign_mul, Complex.re_add_im]

def amp (n k : ℕ) : ℝ := 8 * (n:ℝ) / ((k:ℝ) + 1)

theorem amp_bounds {n : ℕ} (hn : 0 < (n:ℝ)) {t : ℝ} (ht : 0 ≤ t) (ht' : t ≤ 1) :
    ∃ k : Fin (n+1), 0 < amp n k.val ∧ t * amp n k.val ≤ 8 ∧
      t / amp n k.val ≤ (t^2 + (n:ℝ)⁻¹) / 8 := by
  let m := ⌊(n:ℝ) * t⌋₊
  have hm : (m:ℝ) ≤ (n:ℝ)*t := Nat.floor_le (mul_nonneg hn.le ht)
  have hm' : m ≤ n := Nat.cast_le.mp (hm.trans (mul_le_of_le_one_right hn.le ht'))
  have ht'' : (n:ℝ) * t < (m:ℝ) + 1 := Nat.lt_floor_add_one _
  refine ⟨⟨m, Nat.lt_succ_of_le hm'⟩, ?_, ?_, ?_⟩
  · unfold amp
    positivity
  · change t * (8*(n:ℝ) / ((m:ℝ)+1)) ≤ 8
    rw [← mul_div_assoc, div_le_iff₀ (by positivity)]
    linarith only [ht'']
  · change t / (8*(n:ℝ) / ((m:ℝ)+1)) ≤ _
    rw [div_div_eq_mul_div, div_le_div_iff₀ (by positivity) (by positivity)]
    have h := inv_mul_cancel₀ hn.ne'
    linarith only [mul_le_mul_of_nonneg_right hm ht, ht', h]

abbrev Letter (I : Type) [Fintype I] :=
  Option (I × Fin (Fintype.card I + 1) × Axis)

def atom : Letter I → I → ℂ
  | none => 0
  | some (i,k,b) => fun j =>
      if i = j then (amp (Fintype.card I) k.val : ℂ) * axis b else 0

omit [Fintype J] in
theorem act_atom (M : I → J → ℂ) (i : I) (k : Fin (Fintype.card I + 1)) (b : Axis) :
    act M (atom (some (i,k,b))) = (amp (Fintype.card I) k.val : ℂ) • (axis b • M i) := by
  funext j
  simp [act, atom, ite_mul, mul_assoc]

theorem card_letter :
    Fintype.card (Letter I) = Fintype.card I * ((Fintype.card I + 1) * 4) + 1 := by
  simp [Letter, Axis, Fintype.card_prod]

end ToroidalQueens.PNet
