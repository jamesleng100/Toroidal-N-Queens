import ToroidalQueens.HeatEnergy

/-!
# A smooth penalty for all the net correlations

The Hessian is bounded by the second moment of a probability distribution.
Taking the trace before estimating the sum removes dependence on the net size.
-/
noncomputable section
open Finset ComplexConjugate
namespace ToroidalQueens.Heat

variable {ι : Type} [Fintype ι]

def weight (L : ℝ) (r s : ι → ℂ) : ℝ := Real.exp (L * innerR r s)

def partition (S : Finset (ι → ℂ)) (L : ℝ) (r : ι → ℂ) := ∑ s ∈ S, weight L r s

def avg (S : Finset (ι → ℂ)) (L : ℝ) (r s : ι → ℂ) : ℝ :=
  weight L r s / partition S L r

def grad (S : Finset (ι → ℂ)) (b A L : ℝ) (r : ι → ℂ) (i : ι) : ℂ :=
  ((2*b:ℝ):ℂ) * r i + ((A*L:ℝ):ℂ) * ∑ s ∈ S, (avg S L r s : ℂ) * s i

def moment (S : Finset (ι → ℂ)) (L : ℝ) (r d : ι → ℂ) :=
  ∑ s ∈ S, avg S L r s * innerR d s

def spread (S : Finset (ι → ℂ)) (L : ℝ) (r d : ι → ℂ) :=
  ∑ s ∈ S, avg S L r s * (innerR d s)^2

variable {S : Finset (ι → ℂ)} {L : ℝ}

theorem partition_pos (hs : S.Nonempty) (L : ℝ) (r : ι → ℂ) : 0 < partition S L r :=
  sum_pos (fun _ _ => Real.exp_pos _) hs

theorem avg_nn (hs : S.Nonempty) (L : ℝ) (r s : ι → ℂ) : 0 ≤ avg S L r s :=
  div_nonneg (Real.exp_pos _).le (partition_pos hs L r).le

theorem avg_sum (hs : S.Nonempty) (L : ℝ) (r : ι → ℂ) : ∑ s ∈ S, avg S L r s = 1 := by
  unfold avg
  rw [← sum_div]
  exact div_self (partition_pos hs L r).ne'

theorem partition_zero (S : Finset (ι → ℂ)) (L : ℝ) :
    partition S L 0 = (S.card:ℝ) := by
  simp [partition, weight]

theorem log_lower {s : ι → ℂ} (hs : s ∈ S) (L : ℝ) (r : ι → ℂ) :
    L * innerR r s ≤ Real.log (partition S L r) := by
  rw [← Real.exp_le_exp, Real.exp_log (partition_pos ⟨s,hs⟩ _ r)]
  exact single_le_sum (f := weight L r) (fun _ _ => (Real.exp_pos _).le) hs

theorem log_nn (hs : 0 ∈ S) (L : ℝ) (r : ι → ℂ) : 0 ≤ Real.log (partition S L r) := by
  simpa [innerR, dot] using log_lower hs L r

theorem grad_inner (S : Finset (ι → ℂ)) (b A L : ℝ) (r d : ι → ℂ) :
    innerR d (grad S b A L r) =
      2*b * innerR d r + A*L * moment S L r d := by
  have h : dot d (grad S b A L r) =
      ((2*b:ℝ):ℂ) * dot d r + ((A*L:ℝ):ℂ) *
        ∑ s ∈ S, (avg S L r s : ℂ) * dot d s := by
    simp only [grad, dot, map_add, map_mul, map_sum, Complex.conj_ofReal, mul_add,
      sum_add_distrib, mul_sum]
    congr 1
    · exact sum_congr rfl fun _ _ => by ring
    · rw [sum_comm]
      exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring
  unfold innerR moment
  rw [h]
  simp [innerR, Complex.re_sum, Complex.mul_re]

theorem J.weight_line (L : ℝ) (r d s : ι → ℂ) :
    J (fun h => weight L (line r d h) s)
      (weight L r s * (L * innerR d s))
      (weight L r s * (L * innerR d s)^2) := by
  apply ((J.inner r d s).scale L).exp.congr <;> simp [weight]

theorem J.partition_log (hs : S.Nonempty) (L : ℝ) (r d : ι → ℂ) :
    J (fun h => Real.log (partition S L (line r d h)))
      (L * moment S L r d)
      (L^2 * spread S L r d - (L * moment S L r d)^2) := by
  have hj := J.sum (F := fun s h => weight L (line r d h) s)
    (U := fun s => weight L r s * (L * innerR d s))
    (V := fun s => weight L r s * (L * innerR d s)^2)
    S (fun s _ => J.weight_line L r d s)
  have h1 : (∑ s ∈ S, weight L r s * (L * innerR d s)) / partition S L r =
      L * moment S L r d := by
    unfold moment avg
    rw [sum_div, mul_sum]
    exact sum_congr rfl fun _ _ => by ring
  have h2 : (∑ s ∈ S, weight L r s * (L * innerR d s)^2) / partition S L r =
      L^2 * spread S L r d := by
    unfold spread avg
    rw [sum_div, mul_sum]
    exact sum_congr rfl fun _ _ => by ring
  apply (hj.log (fun h => (partition_pos hs L (line r d h)).ne')).congr
  · simp only [line_zero]; exact h1
  · simp only [line_zero]
    exact congrArg₂ (· - ·) h2 (congrArg (· ^ 2) h1)

@[simp] theorem spread_zero (S : Finset (ι → ℂ)) (L : ℝ) (r : ι → ℂ) :
    spread S L r 0 = 0 := by simp [spread]

theorem spread_sum [DecidableEq ι] (hs : S.Nonempty) (hu : ∀ s ∈ S, energy s ≤ 1)
    (L : ℝ) (r v : ι → ℂ) : ∑ j, spread S L r (pairs (comp v) j) ≤ 1 := by
  unfold spread
  rw [sum_comm]
  apply le_trans _ (avg_sum hs L r).le
  refine sum_le_sum fun s h => ?_
  rw [← mul_sum, sum_pair_inner]
  exact mul_le_of_le_one_right (avg_nn hs L r s) ((comp_bound v s).trans (hu s h))

end ToroidalQueens.Heat
