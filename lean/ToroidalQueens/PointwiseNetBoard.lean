import ToroidalQueens.PointwiseNetTest
import ToroidalQueens.PointwiseNetDesign
import ToroidalQueens.PointwiseBinomial

/-! # The four cyclic derivative designs on the toroidal board -/

noncomputable section
open Finset MvPolynomial
open ToroidalQueens.Pointwise

namespace ToroidalQueens.PNet

variable {n : ℕ} [NeZero n]

def board (hc : n.Coprime 2) : Design (ZMod n) where
  x p := p.1
  y p := p.2
  z p := p.1+p.2
  t p := p.1-p.2
  xy := Function.bijective_id
  xz := by
    apply Finite.injective_iff_bijective.mp
    rintro ⟨x,y⟩ ⟨a,b⟩ h
    have h₁ : x = a := congrArg Prod.fst h
    have h₂ : x+y = a+b := congrArg Prod.snd h
    exact Prod.ext h₁ (show y = b by linear_combination h₂ - h₁)
  xt := by
    apply Finite.injective_iff_bijective.mp
    rintro ⟨x,y⟩ ⟨a,b⟩ h
    have h₁ : x = a := congrArg Prod.fst h
    have h₂ : x-y = a-b := congrArg Prod.snd h
    exact Prod.ext h₁ (show y = b by linear_combination h₁ - h₂)
  yz := by
    apply Finite.injective_iff_bijective.mp
    rintro ⟨x,y⟩ ⟨a,b⟩ h
    have h₁ : y = b := congrArg Prod.fst h
    have h₂ : x+y = a+b := congrArg Prod.snd h
    exact Prod.ext (show x = a by linear_combination h₂ - h₁) h₁
  yt := by
    apply Finite.injective_iff_bijective.mp
    rintro ⟨x,y⟩ ⟨a,b⟩ h
    have h₁ : y = b := congrArg Prod.fst h
    have h₂ : x-y = a-b := congrArg Prod.snd h
    exact Prod.ext (show x = a by linear_combination h₂ + h₁) h₁
  zt := diagonals_bijective hc

def turn (hc : n.Coprime 2) : Fin 4 → Design (ZMod n) :=
  ![board hc, (board hc).cycle, (board hc).cycle.cycle, (board hc).cycle.cycle.cycle]

theorem board_eq (hc : n.Coprime 2) (y : Label (ZMod n) → ℂ) :
    B y = (board hc).form (slot y 0) (slot y 1) (slot y 2) (slot y 3) := by
  simp only [B, boardPolynomial, cellMonomial, map_sum, map_mul, eval_X,
    Design.form, board, Fintype.sum_prod_type, slot]

private theorem inc_form {I : Type} [Fintype I] (D : Design I) (y r : Label I → ℂ) :
    D.form (slot (y+r) 0) (slot (y+r) 1) (slot (y+r) 2) (slot (y+r) 3) -
      D.form (slot y 0) (slot y 1) (slot y 2) (slot y 3) =
    D.form (slot r 0) (slot (y+r) 1) (slot (y+r) 2) (slot (y+r) 3) +
    D.cycle.form (slot r 1) (slot (y+r) 2) (slot (y+r) 3) (slot y 0) +
    D.cycle.cycle.form (slot r 2) (slot (y+r) 3) (slot y 0) (slot y 1) +
    D.cycle.cycle.cycle.form (slot r 3) (slot y 0) (slot y 1) (slot y 2) := by
  simp only [Design.form, ← sum_sub_distrib, ← sum_add_distrib]
  refine sum_congr rfl fun p _ => ?_
  simp only [slot, Pi.add_apply, Design.cycle]
  ring

theorem B_inc (hc : n.Coprime 2) (y r : Label (ZMod n) → ℂ) :
    B (y+r) - B y =
    (turn hc 0).form (slot r 0) (slot (y+r) 1) (slot (y+r) 2) (slot (y+r) 3) +
    (turn hc 1).form (slot r 1) (slot (y+r) 2) (slot (y+r) 3) (slot y 0) +
    (turn hc 2).form (slot r 2) (slot (y+r) 3) (slot y 0) (slot y 1) +
    (turn hc 3).form (slot r 3) (slot y 0) (slot y 1) (slot y 2) := by
  rw [board_eq hc, board_eq hc]
  exact inc_form (board hc) y r

theorem four_le {a b c d : ℂ} {L : ℝ}
    (ha : ‖a‖ ≤ L) (hb : ‖b‖ ≤ L) (hc : ‖c‖ ≤ L) (hd : ‖d‖ ≤ L) :
    ‖a + b + c + d‖ ≤ 4 * L := by
  have add {x y : ℂ} {s t : ℝ} (hx : ‖x‖ ≤ s) (hy : ‖y‖ ≤ t) :
      ‖x+y‖ ≤ s+t := (norm_add_le _ _).trans (add_le_add hx hy)
  exact (add (add (add ha hb) hc) hd).trans_eq (by ring)

end ToroidalQueens.PNet
