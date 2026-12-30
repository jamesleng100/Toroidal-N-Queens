import ToroidalQueens.PointwiseNetStage
import ToroidalQueens.PointwiseNetDesign

/-!
# Sequential approximation of the derivative image

The column energies at the three successive steps are bounded by
1, B and B² with B = 66n/m. Consequently the final squared error
is at most 320 B²/m.
-/

noncomputable section

namespace ToroidalQueens.PNet

variable {I : Type} [Fintype I] {m : ℕ}

abbrev Triple (I : Type) [Fintype I] (m : ℕ) :=
  Word I m × Word I m × Word I m

def Design.image (D : Design I) (w : Triple I m) :=
  D.tri (decode w.1) (decode w.2.1) (decode w.2.2)

private theorem combine {f g h k : I → ℂ} {e : ℝ}
    (h₁ : E (g-f) ≤ e) (h₂ : E (h-g) ≤ e) (h₃ : E (k-h) ≤ e) :
    E (k-f) ≤ 10 * e := by
  have ha := E_add_le (k-h) (h-g)
  have hb := E_add_le (k-g) (g-f)
  rw [show k-h + (h-g) = k-g by abel] at ha
  rw [show k-g + (g-f) = k-f by abel] at hb
  linarith only [h₁, h₂, h₃, ha, hb]

theorem Design.approx (D : Design I) {a b c : I → ℂ}
    (ha : E a ≤ 1) (hb : E b ≤ 1) (hc : E c ≤ 1)
    (hm : 0 < (m:ℝ)) (hn : (m:ℝ) ≤ Fintype.card I) :
    ∃ w : Triple I m, E (D.image w - D.tri a b c) ≤
      320 * (66 * (Fintype.card I:ℝ) / m)^2 / m := by
  let B := 66 * (Fintype.card I:ℝ) / m
  have hB : 1 ≤ B := (le_div_iff₀ hm).mpr (by linarith only [hm, hn])
  have hB' : 0 < B := zero_lt_one.trans_le hB
  have hs : B ≤ B^2 := by nlinarith only [hB]
  obtain ⟨u,hu,eu⟩ := stage (D.mat b c) a zero_lt_one
    (by rw [Design.HS_mat]; exact mul_le_one₀ hb (E_nn _) hc) ha hm hn
  obtain ⟨v,hv,ev⟩ := stage (D.second.mat (decode u) c) b hB'
    (by
      rw [Design.HS_mat]
      exact (mul_le_of_le_one_right (E_nn _) hc).trans hu) hb hm hn
  obtain ⟨w,_,ew⟩ := stage (D.third.mat (decode u) (decode v)) c
    (pow_pos hB' 2) (by
      rw [Design.HS_mat, sq]
      exact mul_le_mul hu hv (E_nn _) hB'.le) hc hm hn
  let e := 32 * B^2 / m
  have h₁ : E (D.tri (decode u) b c - D.tri a b c) ≤ e :=
    eu.trans (div_le_div_of_nonneg_right
      (mul_le_mul_of_nonneg_left (hB.trans hs) (by norm_num)) hm.le)
  have h₂ : E (D.tri (decode u) (decode v) c - D.tri (decode u) b c) ≤ e := by
    rw [D.tri_second, D.tri_second]
    exact ev.trans (div_le_div_of_nonneg_right
      (mul_le_mul_of_nonneg_left hs (by norm_num)) hm.le)
  have h₃ : E (D.tri (decode u) (decode v) (decode w) - D.tri (decode u) (decode v) c) ≤ e := by
    rw [D.tri_third, D.tri_third]
    exact ew
  refine ⟨(u,v,w), (combine h₁ h₂ h₃).trans_eq ?_⟩
  unfold e B
  ring

end ToroidalQueens.PNet
