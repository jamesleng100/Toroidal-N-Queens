import ToroidalQueens.HeatJets

/-!
# Covariance and the heat equation

Any positive weighted list of real directions can be used, as long as the
increments in the two sets of complex variables have these covariances.
-/

noncomputable section

open Finset
namespace ToroidalQueens.Heat

variable {I A : Type} [Fintype A] [DecidableEq I]

structure Frame (I A : Type) [Fintype A] [DecidableEq I] where
  μ : A → ℝ
  nonneg : ∀ a, 0 ≤ μ a
  x : A → I → ℂ
  w : A → I → ℂ
  xx : ∀ i j, ∑ a, (μ a : ℂ) * x a i * x a j = 0
  ww : ∀ i j, ∑ a, (μ a : ℂ) * w a i * w a j = 0
  xw : ∀ i j, ∑ a, (μ a : ℂ) * x a i * w a j = if i = j then 2 else 0

def line (z d : I → ℂ) (h : ℝ) (i : I) := z i + (h:ℂ) * d i

omit [DecidableEq I] in
@[simp] theorem line_zero (z d : I → ℂ) : line z d 0 = z := by
  funext i
  simp [line]

theorem J.affine_pow (x : ℂ) (m : ℕ) :
    ∃ c : ℂ, ∀ d : ℂ, J (fun h : ℝ => (x + (h:ℂ) * d)^m)
      ((m:ℂ) * x^(m-1) * d) (c * d^2) := by
  induction m with
  | zero =>
    refine ⟨0, fun d => ?_⟩
    simpa using J.const (1 : ℂ)
  | succ m ih =>
    obtain ⟨c,hc⟩ := ih
    refine ⟨c * x + 2 * m * x^(m-1), fun d => ?_⟩
    simp only [pow_succ, Nat.succ_sub_one, Nat.cast_succ]
    apply ((hc d).mul (J.affine x d)).congr
    · cases m <;> simp [pow_succ] <;> ring
    · simp only [Complex.ofReal_zero, zero_mul, add_zero]
      ring

abbrev Family (I : Type) := ℝ → (I → ℂ) → (I → ℂ) → ℂ

namespace Frame
variable (D : Frame I A)

/-- The unused coordinates have zero covariance with the first derivative.
This invariant ensures that products of disjoint factors solve the equation. -/
def Solves (s : Finset I) (n t : ℝ) (z w : I → ℂ) (f : Family I) : Prop :=
  ∃ u : ℂ, HasDerivAt (fun r => f r z w) u t ∧
    ∃ p q : A → ℂ,
      (∀ a, J (fun h => f t (line z (D.x a) h) (line w (D.w a) h)) (p a) (q a)) ∧
      (∑ a, (D.μ a : ℂ) * q a) = 4 * (n:ℂ) * u ∧
      ∀ i ∉ s, (∑ a, (D.μ a : ℂ) * D.x a i * p a) = 0 ∧
        (∑ a, (D.μ a : ℂ) * D.w a i * p a) = 0

theorem wx (i j : I) :
    ∑ a, (D.μ a : ℂ) * D.w a i * D.x a j = if i = j then 2 else 0 := by
  calc
    _ = ∑ a, (D.μ a : ℂ) * D.x a j * D.w a i := sum_congr rfl fun a _ => by ring
    _ = _ := by simp only [D.xw, eq_comm (a:=j) (b:=i)]

variable {D} {s : Finset I} {n t : ℝ} {z w : I → ℂ} {f g : Family I}

theorem Solves.const (D : Frame I A) (s : Finset I) (n t : ℝ) (z w : I → ℂ) (c : ℂ) :
    D.Solves s n t z w (fun _ _ _ => c) := by
  exact ⟨0, hasDerivAt_const _ _, fun _ => 0, fun _ => 0, fun _ => J.const c,
    by simp, fun _ _ => by simp⟩

theorem Solves.add (hf : D.Solves s n t z w f) (hg : D.Solves s n t z w g) :
    D.Solves s n t z w (fun r x y => f r x y + g r x y) := by
  obtain ⟨u,hu,p,q,hj,he,ho⟩ := hf
  obtain ⟨v,hv,b,c,hk,hl,hm⟩ := hg
  refine ⟨u+v, hu.add hv, p+b, q+c, fun a => (hj a).add (hk a), ?_, ?_⟩
  · simp only [Pi.add_apply, mul_add, sum_add_distrib, he, hl]
  · intro i hi
    simp only [Pi.add_apply, mul_add, sum_add_distrib, (ho i hi).1, (ho i hi).2,
      (hm i hi).1, (hm i hi).2, add_zero, and_self]

end Frame
end ToroidalQueens.Heat
