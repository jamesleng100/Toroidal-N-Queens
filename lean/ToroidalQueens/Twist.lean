import ToroidalQueens.Coefficient
import ToroidalQueens.Circle

/-! # Polynomial changes of phase and the factor n³ -/

noncomputable section
open Finset MvPolynomial
open scoped Classical

namespace ToroidalQueens

section Twist
variable {R : Type*} [CommSemiring R] {σ : Type*}

/-- The diagonal change of variables X i ↦ w i * X i. -/
def twist (w : σ → R) : MvPolynomial σ R →ₐ[R] MvPolynomial σ R :=
  bind₁ (fun i => C (w i) * X i)

theorem twist_monomial (w : σ → R) (m : σ →₀ ℕ) (a : R) :
    twist w (monomial m a) =
      C (∏ i ∈ m.support, w i ^ m i) * monomial m a := by
  rw [twist, bind₁_monomial, monomial_eq]
  simp only [Finsupp.prod, mul_pow, prod_mul_distrib, map_prod, map_pow]
  ring

theorem coeff_twist (w : σ → R) (m : σ →₀ ℕ) (P : MvPolynomial σ R) :
    coeff m (twist w P) = (∏ i ∈ m.support, w i ^ m i) * coeff m P := by
  induction P using MvPolynomial.induction_on' with
  | monomial d a =>
    rw [twist_monomial, coeff_C_mul, coeff_monomial]
    by_cases h : d = m <;> simp [h]
  | add P Q hP hQ =>
    rw [map_add, coeff_add, coeff_add, hP, hQ, mul_add]

variable {G : Type*} [AddCommGroup G] [Fintype G]

def CellCompatible (w : Label G → R) : Prop :=
  ∀ x y, w (0,x) * w (1,y) * w (2,x+y) * w (3,x-y) = 1

theorem twist_boardPolynomial {w : Label G → R} (hw : CellCompatible w) :
    twist w (boardPolynomial R G) = boardPolynomial R G := by
  unfold boardPolynomial
  rw [map_sum]
  apply sum_congr rfl
  intro x _
  rw [map_sum]
  apply sum_congr rfl
  intro y _
  unfold cellMonomial
  simp only [twist, map_mul, bind₁_X_right]
  calc
    _ = C (w (0,x) * w (1,y) * w (2,x+y) * w (3,x-y)) * cellMonomial R x y := by
      simp only [cellMonomial, map_mul]
      ring
    _ = _ := by simp only [hw x y, map_one, one_mul, cellMonomial]

/-- Multiply the cell identities along an actual board, in the order (f x, x). -/
theorem prod_labels {w : Label G → R} (hw : CellCompatible w) (f : Board G) :
    ∏ i, w i = 1 := by
  have h : ∏ x, (w (0,f.val x) * w (1,x) * w (2,f.val x+x) * w (3,f.val x-x)) = 1 :=
    prod_eq_one fun x _ => hw (f.val x) x
  rw [Fintype.prod_prod_type, Fin.prod_univ_four]
  simpa only [prod_mul_distrib, f.property.1.prod_comp (fun y => w (0,y)),
    f.property.2.1.prod_comp (fun y => w (2,y)), f.property.2.2.prod_comp (fun y => w (3,y))]
    using h

theorem squarefree_twist {w : Label G → R} (hw : CellCompatible w) (f : Board G)
    (P : MvPolynomial (Label G) R) :
    coeff (squarefree G) (twist w P) = coeff (squarefree G) P := by
  have hs : (squarefree G).support = univ := by
    ext i
    simp [Finsupp.mem_support_iff, squarefree]
  have hpow (i : Label G) : squarefree G i = 1 := rfl
  rw [coeff_twist, hs]
  simp only [hpow, pow_one, prod_labels hw f, one_mul]

end Twist

variable {n : ℕ} [NeZero n]

/-- Convert the four residue-valued phase exponents to complex multipliers. -/
def weights (p : Phase n) (i : Label (ZMod n)) : ℂ :=
  ZMod.stdAddChar (![p.row, p.col, p.plus, p.minus] i.1 i.2)

theorem weights_compatible {p : Phase n} (hp : Compatible p) : CellCompatible (weights p) := by
  intro x y
  change ZMod.stdAddChar (p.row x) * ZMod.stdAddChar (p.col y) *
    ZMod.stdAddChar (p.plus (x+y)) * ZMod.stdAddChar (p.minus (x-y)) = 1
  rw [← AddChar.map_add_eq_mul, ← AddChar.map_add_eq_mul, ← AddChar.map_add_eq_mul,
    hp.2.2.2.2, AddChar.map_zero_eq_one]

abbrev Parameters (n : ℕ) := ZMod n × ZMod n × ZMod n

/-- Sum all translates of a polynomial, indexed by the explicit phase parameters. -/
def phaseSum (P : MvPolynomial (Label (ZMod n)) ℂ) :=
  ∑ v : Parameters n, twist (weights (phasesFromParameters v).val) P

theorem coeff_phaseSum (hc : n.Coprime 6) (P : MvPolynomial (Label (ZMod n)) ℂ) :
    coeff (squarefree (ZMod n)) (phaseSum P) =
      (n : ℂ)^3 * coeff (squarefree (ZMod n)) P := by
  have h (v : Parameters n) :
      coeff (squarefree (ZMod n)) (twist (weights (phasesFromParameters v).val) P) =
        coeff (squarefree (ZMod n)) P :=
    squarefree_twist (weights_compatible (phasesFromParameters v).property)
      ⟨_, double_board hc⟩ P
  rw [phaseSum, coeff_sum]
  simp only [h, sum_const, card_univ, Parameters, Fintype.card_prod, ZMod.card,
    nsmul_eq_mul, Nat.cast_mul]
  ring

end ToroidalQueens
