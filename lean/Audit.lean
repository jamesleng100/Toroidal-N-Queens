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

/-! Check the statement independently of all project abbreviations.
In particular, the predicate here uses column minus row. -/

open Function

theorem full_statement :
    ∀ ε : ℝ, 0 < ε → ∃ N : ℕ, ∀ (n : ℕ) [NeZero n], N ≤ n → Nat.gcd n 6 = 1 →
      |(Nat.card {f : ZMod n → ZMod n //
         Bijective f ∧ Bijective (fun x => f x + x) ∧ Bijective (fun x => f x - x)} : ℝ) /
        (Real.exp (-(3:ℝ)/2) * (n:ℝ)^3 * (n.factorial:ℝ)^3 / (n:ℝ)^(2*n)) - 1| < ε := by
  classical
  intro ε hε
  obtain ⟨N,hN⟩ := ToroidalQueens.toroidal_n_queens ε hε
  refine ⟨N, ?_⟩
  intro n inst hn hc
  change |(Nat.card (Board (ZMod n)) : ℝ) / mainTerm n - 1| < ε
  rw [Nat.card_eq_fintype_card]
  exact hN n hn hc

#print axioms ToroidalQueens.near_unique
#print axioms ToroidalQueens.stability_bound
#print axioms ToroidalQueens.stable
#print axioms ToroidalQueens.pointwise
#print axioms ToroidalQueens.pointwise_net
#print axioms ToroidalQueens.Heat.flow_solves
#print axioms ToroidalQueens.Heat.flow_final
#print axioms ToroidalQueens.Heat.comparison
#print axioms ToroidalQueens.Heat.Params.Valid.compare
#print axioms ToroidalQueens.localization
#print axioms ToroidalQueens.Local.local_identity
#print axioms ToroidalQueens.local_limit
#print axioms ToroidalQueens.admissible_neBot
#print axioms ToroidalQueens.sharp_asymptotic
#print axioms ToroidalQueens.ratio_tendsto
#print axioms ToroidalQueens.asymptotic_equivalent
#print axioms ToroidalQueens.toroidal_n_queens
#print axioms full_statement
#print axioms ToroidalQueens.exponential_asymptotic
