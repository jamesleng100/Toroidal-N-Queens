import ToroidalQueens

/-! Small specializations and an axiom audit of the main results. -/

open ToroidalQueens

example : T 1 = 1 := count_one
example : T 2 = 0 := inadmissible (by decide)
example : T 9 = 0 := inadmissible (by decide)
example : 0 < T 5 := (polya 5).mpr (by decide)
example : 0 < T 25 := (polya 25).mpr (by decide)
example : 25 ∣ T 25 := order_dvd_count 25

example : Nat.card {p : PhaseTuple 25 UnitAddCircle // Compatible p} = 15625 := by
  rw [circle_phase_count (n := 25) (by decide)]
  norm_num

example : MvPolynomial.coeff (squarefree (ZMod 1))
    (boardPolynomial ℂ (ZMod 1) ^ 1) = 1 := by
  rw [squarefree_coefficient, count_one]
  norm_num

example (h : CoefficientEstimate) : RelativeAsymptotic := relative_of_coefficient h

#print axioms ToroidalQueens.symmetric_count
#print axioms ToroidalQueens.polya
#print axioms ToroidalQueens.squarefree_coefficient
#print axioms ToroidalQueens.classify_phase
#print axioms ToroidalQueens.circle_phase_count
#print axioms ToroidalQueens.total_phase_zero
#print axioms ToroidalQueens.tensor_bound
#print axioms ToroidalQueens.count_by_origin
#print axioms ToroidalQueens.count_one
#print axioms ToroidalQueens.normalized_ratio
#print axioms ToroidalQueens.coefficient_iff_firstCorrection
#print axioms ToroidalQueens.relative_of_coefficient
#print axioms ToroidalQueens.twist_boardPolynomial
#print axioms ToroidalQueens.squarefree_twist
#print axioms ToroidalQueens.coeff_phaseSum
#print axioms ToroidalQueens.split_coefficient
#print axioms ToroidalQueens.coefficient_of_bounds
#print axioms ToroidalQueens.relative_of_bounds
