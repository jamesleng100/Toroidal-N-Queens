import ToroidalQueens.HeatMax
import ToroidalQueens.HeatCompact

/-!
# A finite-dimensional comparison principle

The list of directions may depend on the point. There is no regularity
condition on that choice. Differentiation at one maximum suffices.
-/
noncomputable section
open Finset Set ComplexConjugate
namespace ToroidalQueens.Heat

variable {I A : Type} [Fintype A]

def Step (A : Type) [Fintype A] (f : Family I) (B : Barrier I)
    (t : ℝ) (y r : I → ℂ) : Prop :=
  ∃ c : ℝ, 0 < c ∧ ∃ μ : A → ℝ, (∀ j, 0 ≤ μ j) ∧
  ∃ Y R : A → I → ℂ, ∃ u : ℂ, ∃ v : ℝ,
    HasDerivAt (fun s => f s y r) u t ∧
    HasDerivAt (fun s => Real.exp (B s y r)) v t ∧
    ∃ p q : A → ℂ, ∃ a b : A → ℝ,
    (∀ j, J (fun h => f t (line y (Y j) h) (line r (R j) h)) (p j) (q j)) ∧
    (∀ j, J (fun h => Real.exp (B t (line y (Y j) h) (line r (R j) h))) (a j) (b j)) ∧
    (∑ j, (μ j : ℂ) * q j) = (c:ℂ)*u ∧ (∑ j, μ j*b j) < c*v

private theorem trace_contradiction {c M : ℝ} {μ b : A → ℝ} {q : A → ℂ}
    {α u : ℂ} {v : ℝ} (hc : 0 < c) (hm : ∀ j, 0 ≤ μ j) (hM : 0 < M)
    (ht : 0 ≤ (α*u).re - M*v) (hs : ∀ j, (α*q j).re - M*b j ≤ 0)
    (he : (∑ j, (μ j : ℂ) * q j) = (c:ℂ)*u) (hi : (∑ j, μ j*b j) < c*v) :
    False := by
  have hf : (∑ j, μ j * (α*q j).re) = c * (α*u).re := by
    calc
      _ = (α * (∑ j, (μ j : ℂ) * q j)).re := by
        rw [mul_sum, Complex.re_sum]
        refine sum_congr rfl fun j _ => ?_
        rw [mul_left_comm]
        simp [Complex.mul_re]
      _ = _ := by rw [he, mul_left_comm]; simp [Complex.mul_re]
  have hle : (∑ j, μ j * (α*q j).re) ≤ M * (∑ j, μ j*b j) := by
    rw [mul_sum]
    exact sum_le_sum fun j _ => (mul_le_mul_of_nonneg_left
      (sub_nonpos.mp (hs j)) (hm j)).trans_eq (mul_left_comm _ _ _)
  rw [hf] at hle
  exact not_le_of_gt (hle.trans_lt (mul_lt_mul_of_pos_left hi hM))
    ((mul_left_comm _ _ _).le.trans (mul_le_mul_of_nonneg_left (sub_nonneg.mp ht) hc.le))

theorem no_max {f : Family I} {B : Barrier I} {t : ℝ} {y r : I → ℂ}
    (ht : t ∈ Ioc (0:ℝ) 1) (hs : Step A f B t y r)
    (hpos : 0 < score f B (t,y,r)) (hmax : IsMaxOn (score f B) (slab I) (t,y,r)) :
    False := by
  obtain ⟨c,hc,μ,hμ,Y,R,u,v,hu,hv,p,q,a,b,hp,hb,he,hi⟩ := hs
  let α := conj (f t y r)
  let M := ‖α‖ * score f B (t,y,r)
  have hM : 0 < M := by
    have hα : 0 < ‖α‖ := by
      unfold α
      rw [Complex.norm_conj]
      exact pos_of_mul_pos_left hpos (Real.exp_pos _).le
    exact mul_pos hα hpos
  let H (s : ℝ) (x d : I → ℂ) := (α * f s x d).re - M * Real.exp (B s x d)
  have hz : H t y r = 0 := by
    unfold H
    rw [sub_eq_zero]
    dsimp only [M, score, α]
    rw [mul_comm (conj _), Complex.mul_conj, Complex.ofReal_re, Complex.normSq_eq_norm_sq,
      Complex.norm_conj, Real.exp_neg, sq]
    field_simp
  have hle (s : ℝ) (hs : s ∈ Icc (0:ℝ) 1) (x d : I → ℂ) : H s x d ≤ H t y r := by
    rw [hz]
    apply sub_nonpos.mpr
    apply (Complex.re_le_norm _).trans
    rw [norm_mul]
    have h := hmax (show (s,x,d) ∈ slab I from hs)
    change ‖f s x d‖ * Real.exp (- B s x d) ≤ score f B (t,y,r) at h
    rw [Real.exp_neg, ← div_eq_mul_inv] at h
    exact (mul_le_mul_of_nonneg_left ((div_le_iff₀ (Real.exp_pos _)).mp h) (norm_nonneg α)).trans_eq
      (mul_assoc _ _ _).symm
  apply trace_contradiction (α := α) hc hμ hM _ _ he hi
  · exact time_nonneg ht.1 ((J.re_deriv (hu.const_mul α)).sub (hv.const_mul M))
      (fun s hs => hle s ⟨hs.1,hs.2.trans ht.2⟩ y r)
  · intro j
    apply second_nonpos (((hp j).scale α).re.sub ((hb j).scale M))
    intro h
    simp only [line_zero]
    exact hle t ⟨ht.1.le,ht.2⟩ _ _

theorem comparison [Fintype I] {f : Family I} {B : Barrier I}
    (hg : Grow f) (hB : Coercive B)
    (hcont : ContinuousOn (score f B) (slab I))
    (hs : ∀ t ∈ Ioc (0:ℝ) 1, ∀ y r, Step A f B t y r)
    {m : ℝ} (hm : 0 ≤ m) (h0 : ∀ y r, score f B (0,y,r) ≤ m) :
    score f B (1,0,0) ≤ m := by
  by_contra! h
  obtain ⟨⟨t,y,r⟩,ht,hmax⟩ := max_score hg hB hcont (hm.trans_lt h)
  have hp := h.trans_le (hmax (show (1,0,0) ∈ slab I from ⟨zero_le_one, le_rfl⟩))
  change t ∈ Icc (0:ℝ) 1 at ht
  rcases ht.1.eq_or_lt with he | he
  · subst t
    exact not_le_of_gt hp (h0 _ _)
  · have ht' : t ∈ Ioc (0:ℝ) 1 := ⟨he,ht.2⟩
    exact no_max ht' (hs _ ht' y r) (hm.trans_lt hp) hmax

end ToroidalQueens.Heat
