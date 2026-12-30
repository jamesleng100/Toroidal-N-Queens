import ToroidalQueens.Coefficient

/-!
# Normalization and the two asymptotic targets

The estimates below are *propositions*.  This file proves equivalence of the two
normalizations, and that the estimate with the first correction implies the
requested relative asymptotic. It does not assume any analytic estimate as an axiom.
-/

noncomputable section
open MvPolynomial

namespace ToroidalQueens

def density (n : ℕ) : ℝ := (n.factorial : ℝ) / (n : ℝ) ^ n

def mainTerm (n : ℕ) : ℝ :=
  Real.exp (-(3 : ℝ) / 2) * (n : ℝ)^3 * (n.factorial : ℝ)^3 / (n : ℝ)^(2*n)

def coefficientScale (n : ℕ) : ℝ :=
  Real.exp (-(3 : ℝ) / 2) * (n : ℝ)^3 * density n ^ 4

def normalizedCoefficient (n : ℕ) [NeZero n] : ℝ :=
  coeff (squarefree (ZMod n)) (boardPolynomial ℝ (ZMod n) ^ n) / (n : ℝ)^(2*n)

theorem mainTerm_pos (n : ℕ) [NeZero n] : 0 < mainTerm n := by
  have hn := Nat.pos_of_ne_zero (NeZero.ne n)
  have hf := Nat.factorial_pos n
  unfold mainTerm
  positivity

theorem coefficientScale_pos (n : ℕ) [NeZero n] : 0 < coefficientScale n := by
  have hn := Nat.pos_of_ne_zero (NeZero.ne n)
  have hf := Nat.factorial_pos n
  unfold coefficientScale density
  positivity

/-- The two relative errors coincide exactly, even at finite order. -/
theorem normalized_ratio (n : ℕ) [NeZero n] :
    normalizedCoefficient n / coefficientScale n = (T n : ℝ) / mainTerm n := by
  have hn : (n : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne n
  have hf : (n.factorial : ℝ) ≠ 0 := by exact_mod_cast (Nat.factorial_pos n).ne'
  have he := (Real.exp_pos (-(3 : ℝ) / 2)).ne'
  unfold normalizedCoefficient coefficientScale density mainTerm
  rw [squarefree_coefficient, Nat.cast_mul, Nat.mul_comm 2 n, pow_mul]
  field_simp
  <;> ring

/-- The target of the research prompt, with a single threshold for all admissible n. -/
def RelativeAsymptotic : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ N : ℕ, ∀ (n : ℕ) [NeZero n], N ≤ n → n.Coprime 6 →
    |(T n : ℝ) / mainTerm n - 1| < ε

/-- The stronger assertion in the draft, written with an explicit O-constant. -/
def FirstCorrection : Prop :=
  ∃ C : ℝ, 0 ≤ C ∧ ∃ N : ℕ, ∀ (n : ℕ) [NeZero n], N ≤ n → n.Coprime 6 →
    |(T n : ℝ) / mainTerm n - (1 + 2 / (n : ℝ))| ≤ C / (n : ℝ)^2

/-- The corresponding analytic estimate on the normalized squarefree coefficient. -/
def CoefficientEstimate : Prop :=
  ∃ C : ℝ, 0 ≤ C ∧ ∃ N : ℕ, ∀ (n : ℕ) [NeZero n], N ≤ n → n.Coprime 6 →
    |normalizedCoefficient n / coefficientScale n - (1 + 2 / (n : ℝ))| ≤ C / (n : ℝ)^2

theorem coefficient_iff_firstCorrection : CoefficientEstimate ↔ FirstCorrection := by
  simp only [CoefficientEstimate, FirstCorrection, normalized_ratio]

theorem relative_of_firstCorrection (h : FirstCorrection) : RelativeAsymptotic := by
  obtain ⟨C, hC, N, hN⟩ := h
  intro ε hε
  obtain ⟨M, hM⟩ := exists_nat_gt ((C + 2) / ε)
  refine ⟨max N M, ?_⟩
  intro n inst hn hc
  have hpos : (0 : ℝ) < n := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne n)
  have hone : (1 : ℝ) ≤ n := by
    exact_mod_cast (show 1 ≤ n from Nat.pos_of_ne_zero (NeZero.ne n))
  have hlarge : (C + 2) / ε < n :=
    hM.trans_le (by exact_mod_cast (le_trans (le_max_right N M) hn))
  have bound : (C + 2) / (n : ℝ) < ε := by
    rw [div_lt_iff₀ hpos, mul_comm]
    exact (div_lt_iff₀ hε).mp hlarge
  calc
    _ ≤ |(T n : ℝ) / mainTerm n - (1 + 2 / (n : ℝ))| +
        |(1 + 2 / (n : ℝ)) - 1| := abs_sub_le _ _ _
    _ ≤ C / (n : ℝ)^2 + 2 / (n : ℝ) := by
      rw [add_sub_cancel_left, abs_of_pos (by positivity : (0 : ℝ) < 2 / (n : ℝ))]
      exact add_le_add (hN n (le_trans (le_max_left N M) hn) hc) le_rfl
    _ ≤ C / (n : ℝ) + 2 / (n : ℝ) :=
      add_le_add (div_le_div_of_nonneg_left hC hpos (by nlinarith)) le_rfl
    _ < ε := by rw [← add_div]; exact bound

theorem relative_of_coefficient (h : CoefficientEstimate) : RelativeAsymptotic :=
  relative_of_firstCorrection (coefficient_iff_firstCorrection.mp h)

end ToroidalQueens
