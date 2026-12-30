import ToroidalQueens.Asymptotic
import ToroidalQueens.Twist

/-!
# Reduction to two coefficient bounds

The exact splitting below is used in both asymptotic reductions. The final
conditional results in this file concern the stronger first correction.
See SharpReduction and Sharp for the proof of the relative limit.
-/

noncomputable section
open Finset MvPolynomial

namespace ToroidalQueens

abbrev Poly (n : ℕ) := MvPolynomial (Label (ZMod n)) ℂ

variable {n : ℕ} [NeZero n]

/-- The all-constant product in the four blocks. -/
def flat (n : ℕ) [NeZero n] : Poly n :=
  C (((n : ℂ) ^ 2)⁻¹) * ∏ d : Fin 4, ∑ x : ZMod n, X (d,x)

/-- The truncated expansion about the flat point. The intended m is ⌊δ n⌋. -/
def localPolynomial (n : ℕ) [NeZero n] (m : ℕ) : Poly n :=
  ∑ j ∈ range (m + 1), C (↑(n.choose j) : ℂ) * flat n ^ (n-j) *
    (boardPolynomial ℂ (ZMod n) - flat n) ^ j

def functional (P : Poly n) : ℂ :=
  coeff (squarefree (ZMod n)) P / (n : ℂ)^(2*n)

def residual (P : Poly n) : Poly n :=
  boardPolynomial ℂ (ZMod n) ^ n - phaseSum P

def localScale (n : ℕ) : ℝ := Real.exp (-(3 : ℝ) / 2) * density n ^ 4

theorem functional_board :
    functional (boardPolynomial ℂ (ZMod n) ^ n) = (normalizedCoefficient n : ℂ) := by
  simp only [functional, normalizedCoefficient, squarefree_coefficient, Complex.ofReal_div,
    Complex.ofReal_pow, Complex.ofReal_natCast]

/-- The residual and a single phase give an exact finite identity. -/
theorem split_coefficient (hc : n.Coprime 6) (P : Poly n) :
    ((normalizedCoefficient n / coefficientScale n : ℝ) : ℂ) =
      functional (residual P) / (coefficientScale n : ℂ) +
      functional P / (localScale n : ℂ) := by
  have hr : functional (residual P) =
      (normalizedCoefficient n : ℂ) - (n : ℂ)^3 * functional P := by
    rw [← functional_board]
    unfold functional residual
    have hs (V W : Poly n) :
        coeff (squarefree (ZMod n)) (V - W) =
          coeff (squarefree (ZMod n)) V - coeff (squarefree (ZMod n)) W :=
      map_sub (coeffAddMonoidHom (squarefree (ZMod n))) V W
    rw [hs, coeff_phaseSum hc, sub_div, mul_div_assoc]
  have hs : (coefficientScale n : ℂ) = (n : ℂ)^3 * (localScale n : ℂ) := by
    unfold coefficientScale localScale
    push_cast
    ring
  have hn : (n : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne n
  rw [Complex.ofReal_div, hr, sub_div, hs, mul_div_mul_left _ _ (pow_ne_zero 3 hn),
    sub_add_cancel]

def localError (n : ℕ) [NeZero n] (m : ℕ) : ℂ :=
  functional (localPolynomial n m) / (localScale n : ℂ) -
    ((1 + 2 / (n : ℝ) : ℝ) : ℂ)

def residualError (n : ℕ) [NeZero n] (m : ℕ) : ℂ :=
  functional (residual (localPolynomial n m)) / (coefficientScale n : ℂ)

/-- Uniform, normalized error bound for a chosen cutoff function. -/
def ErrorBound (err : ∀ (n : ℕ) [NeZero n], ℕ → ℂ) (cut : ℕ → ℕ) : Prop :=
  ∃ C : ℝ, 0 ≤ C ∧ ∃ N : ℕ, ∀ (n : ℕ) [NeZero n], N ≤ n → n.Coprime 6 →
    ‖err n (cut n)‖ ≤ C / (n : ℝ)^2

theorem coefficient_of_bounds {cut : ℕ → ℕ}
    (hr : ErrorBound residualError cut) (hl : ErrorBound localError cut) :
    CoefficientEstimate := by
  obtain ⟨R, hR, M, hM⟩ := hr
  obtain ⟨L, hL, N, hN⟩ := hl
  refine ⟨R + L, add_nonneg hR hL, max M N, ?_⟩
  intro n inst hn hc
  have he :
      ((normalizedCoefficient n / coefficientScale n - (1 + 2 / (n : ℝ)) : ℝ) : ℂ) =
        residualError n (cut n) + localError n (cut n) := by
    rw [Complex.ofReal_sub, split_coefficient hc (localPolynomial n (cut n)), add_sub_assoc]
    rfl
  rw [← Real.norm_eq_abs, ← Complex.norm_real, he, add_div]
  exact (norm_add_le _ _).trans (add_le_add (hM n (le_trans (le_max_left M N) hn) hc)
    (hN n (le_trans (le_max_right M N) hn) hc))

/-- Conditional endpoint of the formalization. Neither bound is postulated. -/
theorem relative_of_bounds {cut : ℕ → ℕ}
    (hr : ErrorBound residualError cut) (hl : ErrorBound localError cut) :
    RelativeAsymptotic :=
  relative_of_coefficient (coefficient_of_bounds hr hl)

end ToroidalQueens
