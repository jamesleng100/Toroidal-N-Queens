import ToroidalQueens.LocalExposure

/-! # Summing over independent replacements -/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

theorem sum_update {I J : Type} [Fintype I] [DecidableEq I] [Fintype J]
    (f : (I → J) → ℝ) (i : I) :
    (∑ u, ∑ x, f (update u i x)) = (Fintype.card J : ℝ) * ∑ u, f u := by
  let T : ((I → J) × J) → ((I → J) × J) := fun p => (update p.1 i p.2,p.1 i)
  have h : Involutive T := by
    rintro ⟨u,x⟩
    simp [T]
  have he := h.bijective.sum_comp (fun p => f p.1)
  simpa [T,Fintype.sum_prod_type,nsmul_eq_mul,← mul_sum] using he

theorem sum_update_two {I J : Type} [Fintype I] [DecidableEq I] [Fintype J]
    (f : (I → J) → ℝ) (i j : I) :
    (∑ u, ∑ x, ∑ y, f (update (update u i x) j y)) =
      (Fintype.card J : ℝ)^2 * ∑ u, f u := by
  rw [sum_update (fun v => ∑ y, f (update v j y)) i, sum_update, sq, mul_assoc]

end ToroidalQueens.Local
