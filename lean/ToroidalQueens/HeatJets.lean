import Mathlib

/-!
# Second derivatives along real lines

Only one-dimensional derivatives are needed to compare a polynomial with a
positive supersolution. A jet records the first and second derivatives at zero.
-/

noncomputable section
open Finset Filter Topology

namespace ToroidalQueens.Heat

variable {K : Type*} [RCLike K]

def J (f : ℝ → K) (u v : K) : Prop :=
  ∃ g : ℝ → K, (∀ t, HasDerivAt f (g t) t) ∧ g 0 = u ∧ HasDerivAt g v 0

namespace J

variable {f g : ℝ → K} {u v a b : K}

theorem const (c : K) : J (fun _ => c) 0 0 :=
  ⟨fun _ => 0, fun t => hasDerivAt_const t c, rfl, hasDerivAt_const 0 _⟩

theorem congr (h : J f u v) (hu : u = a) (hv : v = b) : J f a b :=
  hu ▸ hv ▸ h

theorem add (h : J f u v) (k : J g a b) : J (fun t => f t + g t) (u+a) (v+b) := by
  obtain ⟨F, hF, rfl, hd⟩ := h
  obtain ⟨G, hG, rfl, he⟩ := k
  exact ⟨fun t => F t + G t, fun t => (hF t).add (hG t), rfl, hd.add he⟩

theorem sub (h : J f u v) (k : J g a b) : J (fun t => f t - g t) (u-a) (v-b) := by
  obtain ⟨F, hF, rfl, hd⟩ := h
  obtain ⟨G, hG, rfl, he⟩ := k
  exact ⟨fun t => F t - G t, fun t => (hF t).sub (hG t), rfl, hd.sub he⟩

theorem mul (h : J f u v) (k : J g a b) :
    J (fun t => f t * g t) (u * g 0 + f 0 * a) (v * g 0 + 2*u*a + f 0 * b) := by
  obtain ⟨F, hF, rfl, hd⟩ := h
  obtain ⟨G, hG, rfl, he⟩ := k
  exact ⟨fun t => F t * g t + f t * G t, fun t => (hF t).mul (hG t), rfl,
    ((hd.mul (hG 0)).add ((hF 0).mul he)).congr_deriv (by ring)⟩

theorem scale (c : K) (h : J f u v) : J (fun t => c * f t) (c*u) (c*v) := by
  obtain ⟨F, hF, rfl, hd⟩ := h
  exact ⟨fun t => c * F t, fun t => (hF t).const_mul c, rfl, hd.const_mul c⟩

theorem sum {ι : Type*} (s : Finset ι) {F : ι → ℝ → K} {U V : ι → K}
    (h : ∀ i ∈ s, J (F i) (U i) (V i)) :
    J (fun t => ∑ i ∈ s, F i t) (∑ i ∈ s, U i) (∑ i ∈ s, V i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa only [sum_empty] using (const (0 : K))
  | @insert i s hi ih =>
    simp only [sum_insert hi]
    exact (h i (mem_insert_self ..)).add (ih fun j hj => h j (mem_insert_of_mem hj))

theorem exp {f : ℝ → ℝ} {u v : ℝ} (h : J f u v) :
    J (fun t => Real.exp (f t)) (Real.exp (f 0) * u) (Real.exp (f 0) * (v + u^2)) := by
  obtain ⟨F, hF, rfl, hd⟩ := h
  exact ⟨fun t => Real.exp (f t) * F t, fun t => (hF t).exp, rfl,
    (((hF 0).exp).mul hd).congr_deriv (by ring)⟩

theorem log {f : ℝ → ℝ} {u v : ℝ} (h : J f u v) (hf : ∀ t, f t ≠ 0) :
    J (fun t => Real.log (f t)) (u / f 0) (v / f 0 - (u / f 0)^2) := by
  obtain ⟨F, hF, rfl, hd⟩ := h
  refine ⟨fun t => F t / f t, fun t => (hF t).log (hf t), rfl,
    (hd.div (hF 0) (hf 0)).congr_deriv ?_⟩
  have := hf 0
  field_simp
  ring

theorem affine (x d : ℂ) : J (fun t : ℝ => x + (t:ℂ)*d) d 0 := by
  refine ⟨fun _ => d, fun t => ?_, rfl, hasDerivAt_const _ _⟩
  simpa using (((hasDerivAt_id' t).ofReal_comp.mul_const d).const_add x)

theorem re_deriv {f : ℝ → ℂ} {v : ℂ} {t : ℝ} (h : HasDerivAt f v t) :
    HasDerivAt (fun s => (f s).re) v.re t := by
  simpa using Complex.reCLM.hasFDerivAt.comp_hasDerivAt t h

theorem re {f : ℝ → ℂ} {u v : ℂ} (h : J f u v) :
    J (fun t => (f t).re) u.re v.re := by
  obtain ⟨F, hF, rfl, hd⟩ := h
  exact ⟨fun t => (F t).re, fun t => re_deriv (hF t), rfl, re_deriv hd⟩

end J
end ToroidalQueens.Heat
