import ToroidalQueens.PointwiseNetChoice

/-! # Approximation by averages of words over the fixed dictionary -/

noncomputable section
open Finset

namespace ToroidalQueens.PNet

variable {I J : Type} [Fintype I] [Fintype J] {m : ℕ}

abbrev Word (I : Type) [Fintype I] (m : ℕ) := Fin m → Letter I

def decode (w : Word I m) : I → ℂ := (m:ℂ)⁻¹ • (∑ j, atom (w j))

private theorem sample_sum (M : I → J → ℂ) (a : I → ℂ)
    (hn : 0 < (Fintype.card I:ℝ)) (ha : E a ≤ 1) (m : ℕ) :
    ∃ w : Word I m, E ((∑ j, act M (atom (w j))) - (m:ℂ) • act M a) ≤
      (m:ℝ) * (16 * HS M) := by
  induction m with
  | zero => exact ⟨fun _ => none, by simp⟩
  | succ m ih =>
    obtain ⟨w,hw⟩ := ih
    let r := (∑ j, act M (atom (w j))) - (m:ℂ) • act M a
    obtain ⟨l,hl⟩ := choose_atom M a r hn ha
    refine ⟨Fin.cons l w, ?_⟩
    rw [Fin.sum_univ_succ]
    simp only [Fin.cons_zero, Fin.cons_succ, Nat.cast_succ, add_smul, one_smul]
    have he : act M (atom l) + ∑ j, act M (atom (w j)) -
        ((m:ℂ) • act M a + act M a) = r - act M a + act M (atom l) := by
      unfold r
      abel
    rw [he, add_mul, one_mul]
    exact hl.trans (add_le_add hw le_rfl)

theorem sample (M : I → J → ℂ) (a : I → ℂ)
    (hn : 0 < (Fintype.card I:ℝ)) (ha : E a ≤ 1) (hm : 0 < (m:ℝ)) :
    ∃ w : Word I m, E (act M (decode w) - act M a) ≤ 16 * HS M / m := by
  obtain ⟨w,hw⟩ := sample_sum M a hn ha m
  refine ⟨w, ?_⟩
  let t := ∑ j, act M (atom (w j))
  have hn' : (m:ℂ) ≠ 0 := by exact_mod_cast hm.ne'
  have he : (m:ℂ)⁻¹ • t - act M a = (m:ℂ)⁻¹ • (t - (m:ℂ) • act M a) := by
    rw [smul_sub, ← mul_smul, inv_mul_cancel₀ hn', one_smul]
  rw [decode, act_scale, act_sum, he, E_scale, norm_inv, Complex.norm_natCast]
  apply (mul_le_mul_of_nonneg_left hw (sq_nonneg (m:ℝ)⁻¹)).trans_eq
  field_simp <;> ring

end ToroidalQueens.PNet
