import ToroidalQueens.PointwiseOverlap

/-! # Blockwise polar decomposition, including zero blocks -/

noncomputable section
open Finset MvPolynomial

namespace ToroidalQueens.Pointwise

variable {n : ℕ} [NeZero n]

/-- The direction of a zero block may be chosen arbitrarily. -/
structure Polar (y : Label (ZMod n) → ℂ) where
  r : Fin 4 → ℝ
  u : Label (ZMod n) → ℂ
  nn : ∀ d, 0 ≤ r d
  unit : UnitBlocks u
  fac : ∀ d x, y (d,x) = (r d : ℂ) * u (d,x)

private theorem polar_block (f : ZMod n → ℂ) :
    ∃ r : ℝ, ∃ u : ZMod n → ℂ,
      0 ≤ r ∧ energy u = 1 ∧ ∀ x, f x = (r : ℂ) * u x := by
  by_cases h : 0 < energy f
  · let r := Real.sqrt (energy f)
    have hr : 0 < r := Real.sqrt_pos.mpr h
    have hn : (r : ℂ) ≠ 0 := by exact_mod_cast hr.ne'
    refine ⟨r, fun x => f x / (r : ℂ), hr.le, ?_, fun x => (mul_div_cancel₀ _ hn).symm⟩
    simp only [energy, norm_div, div_pow, Complex.norm_of_nonneg hr.le, ← sum_div]
    rw [show r^2 = energy f from Real.sq_sqrt h.le]
    exact div_self h.ne'
  · refine ⟨0, fun x => if x = 0 then 1 else 0, le_rfl, ?_, ?_⟩
    · have he (x : ZMod n) : ‖if x = 0 then (1:ℂ) else 0‖^2 =
          if x = 0 then (1:ℝ) else 0 := by
        by_cases hx : x = 0 <;> simp [hx]
      simp [energy, he]
    · intro x
      have ht : ‖f x‖^2 ≤ energy f :=
        single_le_sum (f := fun t => ‖f t‖^2) (fun _ _ => sq_nonneg _) (mem_univ _)
      have hf : ‖f x‖ = 0 := by nlinarith
      rw [norm_eq_zero.mp hf, Complex.ofReal_zero, zero_mul]

theorem polar (y : Label (ZMod n) → ℂ) : Nonempty (Polar y) := by
  choose r u h using fun d => polar_block (fun x => y (d,x))
  exact ⟨⟨r, fun i => u i.1 i.2, fun d => (h d).1, fun d => (h d).2.1, fun d => (h d).2.2⟩⟩

namespace Polar

variable {y : Label (ZMod n) → ℂ} (p : Polar y)

def V (γ : ℝ) := ∏ d, (p.r d + γ)

theorem V_nonneg {γ : ℝ} (hγ : 0 ≤ γ) : 0 ≤ p.V γ :=
  prod_nonneg (fun d _ => add_nonneg (p.nn d) hγ)

theorem prod_le_V {γ : ℝ} (hγ : 0 ≤ γ) : (∏ d, p.r d) ≤ p.V γ :=
  prod_le_prod (fun d _ => p.nn d) (fun _ _ => le_add_of_nonneg_right hγ)

theorem error_le {γ : ℝ} (hγ : 0 ≤ γ) : γ^5 ≤ γ * p.V γ := by
  have h : (∏ _ : Fin 4, γ) ≤ p.V γ :=
    prod_le_prod (fun _ _ => hγ) (fun d _ => le_add_of_nonneg_left (p.nn d))
  rw [prod_const, card_univ, Fintype.card_fin] at h
  exact (show γ^5 = γ * γ^4 by ring).le.trans (mul_le_mul_of_nonneg_left h hγ)

theorem norm_fac (d : Fin 4) (x : ZMod n) : ‖y (d,x)‖ = p.r d * ‖p.u (d,x)‖ := by
  rw [p.fac, norm_mul, Complex.norm_of_nonneg (p.nn d)]

theorem energy_eq (d : Fin 4) : energy (fun x => y (d,x)) = p.r d ^ 2 := by
  calc
    _ = p.r d^2 * energy (fun x => p.u (d,x)) := by
      simp only [energy, p.norm_fac, mul_pow, mul_sum]
    _ = _ := by rw [p.unit d, mul_one]

theorem total_eq : (∑ i, ‖y i‖^2) = ∑ d, p.r d^2 := by
  rw [Fintype.sum_prod_type]
  exact sum_congr rfl (fun d _ => p.energy_eq d)

theorem B_fac : B y = ((∏ d, p.r d : ℝ) : ℂ) * B p.u := by
  simp only [B, boardPolynomial, cellMonomial, map_sum, map_mul, eval_X,
    Fin.prod_univ_four, Complex.ofReal_mul, mul_sum]
  refine sum_congr rfl fun x _ => sum_congr rfl fun t _ => ?_
  simp only [p.fac]
  ring

theorem A_fac (v : Parameters n) : A y v = ((∏ d, p.r d : ℝ) : ℂ) * A p.u v := by
  have he (d : Fin 4) : overlap v y d = (p.r d : ℂ) * overlap v p.u d := by
    unfold overlap
    rw [← mul_div_assoc, mul_sum]
    congr 1
    refine sum_congr rfl fun x _ => ?_
    rw [p.fac]
    ring
  rw [A_eq, A_eq]
  simp only [he, prod_mul_distrib, Complex.ofReal_prod]

theorem norm_B : ‖B y‖ = (∏ d, p.r d) * ‖B p.u‖ := by
  rw [p.B_fac, norm_mul, Complex.norm_of_nonneg (prod_nonneg fun d _ => p.nn d)]

theorem norm_A (v : Parameters n) : ‖A y v‖ = (∏ d, p.r d) * ‖A p.u v‖ := by
  rw [p.A_fac v, norm_mul, Complex.norm_of_nonneg (prod_nonneg fun d _ => p.nn d)]

theorem norm_sub (v : Parameters n) :
    ‖B y - A y v‖ = (∏ d, p.r d) * ‖B p.u - A p.u v‖ := by
  rw [p.B_fac, p.A_fac, ← mul_sub, norm_mul,
    Complex.norm_of_nonneg (prod_nonneg fun d _ => p.nn d)]

end Polar

end ToroidalQueens.Pointwise
