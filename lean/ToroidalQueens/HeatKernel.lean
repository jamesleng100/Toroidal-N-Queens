import ToroidalQueens.HeatFrame

/-!
# Exact polynomial evolution

An individual coordinate contributes z^m w plus its single possible
contraction. Cross terms vanish because the remaining coordinates are distinct.
-/

noncomputable section
open Finset

namespace ToroidalQueens.Heat

variable {I A : Type} [Fintype A] [DecidableEq I]

def factor (n : ℝ) (m : ℕ) (t : ℝ) (z w : ℂ) : ℂ :=
  z^m * w + ((t:ℂ) / (n:ℂ) * m) * z^(m-1)

theorem factor_deriv (n : ℝ) (m : ℕ) (t : ℝ) (z w : ℂ) :
    HasDerivAt (fun r => factor n m r z w) ((m:ℂ) * z^(m-1) / (n:ℂ)) t := by
  unfold factor
  refine (((((hasDerivAt_id' t).ofReal_comp.div_const (n:ℂ)).mul_const (m:ℂ)).mul_const
    (z^(m-1))).const_add (z^m * w)).congr_deriv ?_
  rw [Complex.ofReal_one]
  ring

theorem factor_J (n : ℝ) (m : ℕ) (t : ℝ) (z w : ℂ) :
    ∃ a b c : ℂ, ∀ x v : ℂ,
      J (fun h : ℝ => factor n m t (z + (h:ℂ)*x) (w + (h:ℂ)*v))
        (a*x + b*v) (c*x*x + 2*((m:ℂ)*z^(m-1))*x*v) := by
  obtain ⟨s,hs⟩ := J.affine_pow z m
  obtain ⟨r,hr⟩ := J.affine_pow z (m-1)
  let k := (t:ℂ) / (n:ℂ) * m
  refine ⟨(m:ℂ) * z^(m-1) * w + k * ((↑(m-1):ℂ) * z^(m-1-1)), z^m,
    s*w + k*r, fun x v => ?_⟩
  apply (((hs x).mul (J.affine w v)).add ((hr x).scale k)).congr <;>
    simp only [Complex.ofReal_zero, zero_mul, add_zero] <;> ring

namespace Frame
variable {D : Frame I A} {s : Finset I} {n t : ℝ} {z w : I → ℂ} {f : Family I}

theorem Solves.scale (c : ℂ) (hf : D.Solves s n t z w f) :
    D.Solves s n t z w (fun r x y => c * f r x y) := by
  obtain ⟨u,hu,p,q,hj,he,ho⟩ := hf
  refine ⟨c*u, hu.const_mul c, fun a => c*p a, fun a => c*q a, fun a => (hj a).scale c,
    ?_, fun i hi => ?_⟩
  · simp_rw [mul_left_comm _ c, ← mul_sum, he]
    ring
  · simp_rw [mul_left_comm _ c, ← mul_sum, (ho i hi).1, (ho i hi).2]
    simp

theorem Solves.sum {B : Type} (b : Finset B) {g : B → Family I}
    (h : ∀ i ∈ b, D.Solves s n t z w (g i)) :
    D.Solves s n t z w (fun r x y => ∑ i ∈ b, g i r x y) := by
  classical
  induction b using Finset.induction_on with
  | empty => simpa only [Finset.sum_empty] using Solves.const D s n t z w 0
  | @insert i b hi ih =>
    simp only [Finset.sum_insert hi]
    exact (h i (mem_insert_self ..)).add (ih fun j hj => h j (mem_insert_of_mem hj))

theorem Solves.step (hn : n ≠ 0) (i : I) (hi : i ∉ s) (m : ℕ)
    (hf : D.Solves s n t z w f) :
    D.Solves (insert i s) n t z w (fun r x y => factor n m r (x i) (y i) * f r x y) := by
  obtain ⟨u,hu,p,q,hj,he,ho⟩ := hf
  obtain ⟨a,b,c,hc⟩ := factor_J n m t (z i) (w i)
  let l := (m:ℂ) * (z i)^(m-1)
  let v := factor n m t (z i) (w i)
  let g := f t z w
  let F (j : A) := a * D.x j i + b * D.w j i
  let H (j : A) := c * D.x j i * D.x j i + 2*l*D.x j i*D.w j i
  refine ⟨l / n * g + v * u, (factor_deriv n m t (z i) (w i)).mul hu,
    fun j => F j * g + v * p j, fun j => H j * g + 2 * F j * p j + v * q j,
    fun j => ?_, ?_, fun k hk => ?_⟩
  · apply ((hc (D.x j i) (D.w j i)).mul (hj j)).congr <;>
      simp only [line_zero, line, Complex.ofReal_zero, zero_mul, add_zero, F, H, l, g, v]
  · calc
      _ = c*g * (∑ j, (D.μ j : ℂ) * D.x j i * D.x j i) +
          2*l*g * (∑ j, (D.μ j : ℂ) * D.x j i * D.w j i) +
          2*a * (∑ j, (D.μ j : ℂ) * D.x j i * p j) +
          2*b * (∑ j, (D.μ j : ℂ) * D.w j i * p j) +
          v * (∑ j, (D.μ j : ℂ) * q j) := by
        simp only [mul_sum, ← sum_add_distrib]
        exact sum_congr rfl fun j _ => by unfold F H; ring
      _ = _ := by
        rw [D.xx, D.xw, if_pos rfl, (ho i hi).1, (ho i hi).2, he]
        have hnc := Complex.ofReal_ne_zero.mpr hn
        field_simp
        ring
  · obtain ⟨hki,hks⟩ := not_or.mp (mt mem_insert.mpr hk)
    have aux (d : A → ℂ)
        (hx : ∑ j, (D.μ j : ℂ) * d j * D.x j i = 0)
        (hw : ∑ j, (D.μ j : ℂ) * d j * D.w j i = 0)
        (hp : ∑ j, (D.μ j : ℂ) * d j * p j = 0) :
        (∑ j, (D.μ j : ℂ) * d j * (F j * g + v * p j)) = 0 := by
      calc
        _ = a*g * (∑ j, (D.μ j : ℂ) * d j * D.x j i) +
            b*g * (∑ j, (D.μ j : ℂ) * d j * D.w j i) +
            v * (∑ j, (D.μ j : ℂ) * d j * p j) := by
          simp only [mul_sum, ← sum_add_distrib]
          exact sum_congr rfl fun j _ => by unfold F; ring
        _ = 0 := by simp [hx,hw,hp]
    exact ⟨aux (fun j => D.x j k) (D.xx k i) (by rw [D.xw, if_neg hki]) (ho k hks).1,
      aux (fun j => D.w j k) (by rw [D.wx, if_neg hki]) (D.ww k i) (ho k hks).2⟩

theorem product (D : Frame I A) (s : Finset I) (m : I → ℕ) (hn : n ≠ 0) :
    D.Solves s n t z w (fun r x y => ∏ i ∈ s, factor n (m i) r (x i) (y i)) := by
  induction s using Finset.induction_on with
  | empty => simpa using Solves.const D ∅ n t z w 1
  | @insert i s hi ih =>
    simp only [prod_insert hi]
    exact ih.step hn i hi (m i)

end Frame
end ToroidalQueens.Heat
