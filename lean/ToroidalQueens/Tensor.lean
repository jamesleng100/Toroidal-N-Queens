import ToroidalQueens.Coefficient
import ToroidalQueens.Phases

/-! # The first analytic bound for the four-direction tensor -/

noncomputable section
open Function Finset MvPolynomial

namespace ToroidalQueens

variable {n : ℕ} [NeZero n]

def diagonals (p : ZMod n × ZMod n) := (p.1+p.2, p.1-p.2)

/-- The two diagonal labels determine the cell at every odd order. -/
theorem diagonals_bijective (hc : n.Coprime 2) : Bijective (diagonals (n := n)) := by
  apply Finite.injective_iff_bijective.mp
  rintro ⟨x,y⟩ ⟨u,v⟩ h
  have h₁ : x+y = u+v := congrArg Prod.fst h
  have h₂ : x-y = u-v := congrArg Prod.snd h
  apply Prod.ext
  · change x = u
    apply (two_bijective hc).1
    linear_combination h₁ + h₂
  · change y = v
    apply (two_bijective hc).1
    linear_combination h₁ - h₂

/-- Counting measure, without division by the group order. -/
def energy (f : ZMod n → ℂ) : ℝ := ∑ x, ‖f x‖^2

private theorem product_energy (f g : ZMod n → ℂ) :
    (∑ p : ZMod n × ZMod n, ‖f p.1 * g p.2‖^2) = energy f * energy g := by
  rw [Fintype.sum_prod_type]
  simp only [norm_mul, mul_pow, ← mul_sum, ← sum_mul, energy]

/-- Squared Cauchy–Schwarz bound for the polynomial used in coefficient extraction. -/
theorem tensor_bound (hc : n.Coprime 2) (z : Label (ZMod n) → ℂ) :
    ‖MvPolynomial.eval z (boardPolynomial ℂ (ZMod n))‖^2 ≤
      (energy (fun x => z (0,x)) * energy (fun x => z (1,x))) *
      (energy (fun x => z (2,x)) * energy (fun x => z (3,x))) := by
  let u (p : ZMod n × ZMod n) := z (0,p.1) * z (1,p.2)
  let v (p : ZMod n × ZMod n) := z (2,p.1) * z (3,p.2)
  have hx : MvPolynomial.eval z (boardPolynomial ℂ (ZMod n)) =
      ∑ p, u p * v (diagonals p) := by
    rw [Fintype.sum_prod_type]
    simp only [boardPolynomial, cellMonomial, map_sum, map_mul, eval_X, u, v,
      diagonals, mul_assoc]
  rw [hx]
  calc
    _ ≤ (∑ p, ‖u p‖ * ‖v (diagonals p)‖) ^ 2 := by
      apply pow_le_pow_left₀ (norm_nonneg _)
      simpa only [norm_mul] using norm_sum_le univ (fun p => u p * v (diagonals p))
    _ ≤ (∑ p, ‖u p‖ ^ 2) * ∑ p, ‖v (diagonals p)‖ ^ 2 :=
      sum_mul_sq_le_sq_mul_sq univ (fun p => ‖u p‖) (fun p => ‖v (diagonals p)‖)
    _ = _ := by
      rw [(diagonals_bijective hc).sum_comp (fun p => ‖v p‖ ^ 2)]
      exact congrArg₂ (· * ·) (product_energy (fun x => z (0,x)) (fun x => z (1,x)))
        (product_energy (fun x => z (2,x)) (fun x => z (3,x)))

end ToroidalQueens
