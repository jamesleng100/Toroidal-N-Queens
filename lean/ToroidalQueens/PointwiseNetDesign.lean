import ToroidalQueens.PointwiseNetEnergy

/-!
# Second moments of derivative columns

Only pairwise bijectivity of the four labels is needed. Fix the output
slot x and input slot y. Each matrix entry is a product of the values at
the remaining two labels, which also enumerate the full square.
-/

noncomputable section
open Finset Function ComplexConjugate

namespace ToroidalQueens.PNet

structure Design (I : Type) where
  x : I × I → I
  y : I × I → I
  z : I × I → I
  t : I × I → I
  xy : Bijective fun p => (x p, y p)
  xz : Bijective fun p => (x p, z p)
  xt : Bijective fun p => (x p, t p)
  yz : Bijective fun p => (y p, z p)
  yt : Bijective fun p => (y p, t p)
  zt : Bijective fun p => (z p, t p)

namespace Design

variable {I : Type} (D : Design I)

private theorem flip {f g : I × I → I} (h : Bijective fun p => (f p, g p)) :
    Bijective fun p => (g p, f p) :=
  (Equiv.prodComm I I).bijective.comp h

def cycle : Design I :=
  ⟨D.y,D.z,D.t,D.x,D.yz,D.yt,flip D.xy,D.zt,flip D.xz,flip D.xt⟩

def second : Design I :=
  ⟨D.x,D.z,D.y,D.t,D.xz,D.xy,D.xt,flip D.yz,D.zt,D.yt⟩

def third : Design I :=
  ⟨D.x,D.t,D.y,D.z,D.xt,D.xy,D.xz,flip D.yt,flip D.zt,D.yz⟩

def rows : I × I ≃ I × I := Equiv.ofBijective _ D.xy

def mat (b c : I → ℂ) (i j : I) : ℂ :=
  b (D.z (D.rows.symm (j,i))) * c (D.t (D.rows.symm (j,i)))

variable [Fintype I]

def form (u a b c : I → ℂ) :=
  ∑ p, u (D.x p) * a (D.y p) * b (D.z p) * c (D.t p)

def tri (a b c : I → ℂ) := act (D.mat b c) a

private theorem product_E {f g : I × I → I} (h : Bijective fun p => (f p,g p))
    (a b : I → ℂ) : E (fun p => a (f p) * b (g p)) = E a * E b := by
  apply (h.sum_comp (fun p => ‖a p.1 * b p.2‖^2)).trans
  rw [Fintype.sum_prod_type]
  unfold E
  simp only [norm_mul, mul_pow, ← mul_sum, ← sum_mul]

theorem HS_mat (b c : I → ℂ) : HS (D.mat b c) = E b * E c := by
  calc
    _ = ∑ p : I × I, ‖b (D.z (D.rows.symm p)) * c (D.t (D.rows.symm p))‖^2 := by
      simp only [HS, E, mat, Fintype.sum_prod_type_right]
    _ = E (fun p => b (D.z p) * c (D.t p)) :=
      D.rows.symm.bijective.sum_comp (fun p => ‖b (D.z p) * c (D.t p)‖^2)
    _ = _ := product_E D.zt _ _

theorem form_tri (u a b c : I → ℂ) : D.form u a b c = ∑ j, u j * D.tri a b c j := by
  let F (p : I × I) := u p.1 * a p.2 *
    b (D.z (D.rows.symm p)) * c (D.t (D.rows.symm p))
  calc
    _ = ∑ p, F (D.rows p) := by
      have h (p : I × I) : D.rows p = (D.x p, D.y p) := rfl
      simp only [form, F, Equiv.symm_apply_apply]
      <;> simp only [h]
    _ = ∑ p, F p := D.rows.bijective.sum_comp F
    _ = _ := by
      rw [Fintype.sum_prod_type]
      simp only [F, tri, act, mat, mul_sum, mul_assoc]

theorem form_bound (u a b c : I → ℂ) :
    ‖D.form u a b c‖^2 ≤ E u * E a * (E b * E c) := by
  rw [← product_E D.xy u a, ← product_E D.zt b c]
  simpa only [form, mul_assoc] using
    eval_le (fun p => u (D.x p) * a (D.y p)) (fun p => b (D.z p) * c (D.t p))

theorem tri_unit {a b c : I → ℂ} (ha : E a ≤ 1) (hb : E b ≤ 1) (hc : E c ≤ 1) :
    E (D.tri a b c) ≤ 1 := by
  let f := D.tri a b c
  let u (j : I) := conj (f j)
  have hu : E u = E f := by simp only [E, u, Complex.norm_conj]
  have he : D.form u a b c = (E f : ℂ) := by
    rw [D.form_tri]
    change (∑ j, conj (f j) * f j) = _
    simp only [E, ← Complex.normSq_eq_conj_mul_self, Complex.normSq_eq_norm_sq,
      Complex.ofReal_sum]
  have h := D.form_bound u a b c
  rw [he, Complex.norm_of_nonneg (E_nn _), hu] at h
  have h' : E f^2 ≤ E f := by
    calc
      _ ≤ E f * E a * (E b * E c) := h
      _ ≤ E f * 1 * (1 * 1) := by
        exact mul_le_mul (mul_le_mul_of_nonneg_left ha (E_nn _))
          (mul_le_mul hb hc (E_nn _) zero_le_one)
          (mul_nonneg (E_nn _) (E_nn _)) (mul_nonneg (E_nn _) zero_le_one)
      _ = _ := by ring
  change E f ≤ 1
  nlinarith only [h']

private theorem eq_tri {D' : Design I} {a b c a' b' c' : I → ℂ}
    (he : ∀ u, D.form u a b c = D'.form u a' b' c') :
    D.tri a b c = D'.tri a' b' c' := by
  classical
  funext j
  have h := he (fun i => if i = j then 1 else 0)
  rw [form_tri, form_tri] at h
  simpa [ite_mul] using h

theorem tri_second (a b c : I → ℂ) : D.tri a b c = D.second.tri b a c := by
  apply D.eq_tri
  intro u
  unfold form
  refine sum_congr rfl fun p _ => ?_
  simp only [second]
  ring

theorem tri_third (a b c : I → ℂ) : D.tri a b c = D.third.tri c a b := by
  apply D.eq_tri
  intro u
  unfold form
  refine sum_congr rfl fun p _ => ?_
  simp only [third]
  ring

end Design

end ToroidalQueens.PNet
