import ToroidalQueens.StabilityBoard
import ToroidalQueens.StabilityCharacter

/-! # From four quadratic approximants to one compatible tuple -/

noncomputable section
open Finset ComplexConjugate
open ToroidalQueens.Local (Cell lab)

namespace ToroidalQueens.Stability

variable {n : ℕ} [NeZero n]

def total (q r : Fin 4 → ZMod n) (p : Cell n) : ZMod n :=
  ∑ i, (q i * (lab i p)^2 + r i * lab i p)

def model (q r : Fin 4 → ZMod n) (c : Fin 4 → ℂ) : Inputs n :=
  fun i x => c i * chirp (q i) (r i) x

lemma model_uni (q r : Fin 4 → ZMod n) {c : Fin 4 → ℂ} (hc : Uni c) (i : Fin 4) :
    Uni (model q r c i) := (uni_const (hc i)).mul (chirp_uni _ _)

lemma cell_model (q r : Fin 4 → ZMod n) (c : Fin 4 → ℂ) :
    cell (model q r c) = fun p => (∏ i, c i) * wave (total q r p) := by
  funext p
  simp only [cell, model, chirp, total, Fin.sum_univ_four, Fin.prod_univ_four, wave_add]
  ring

lemma total_zero (q r : Fin 4 → ZMod n) {c : Fin 4 → ℂ} (hc : Uni c)
    {u : ℂ} (hu : ‖u‖ = 1)
    (he : err (cell (model q r c)) (fun _ => u) < 1/2) :
    ∀ p, total q r p = 0 := by
  rw [cell_model] at he
  have h₀ : total q r 0 = 0 := by
    have hz (i : Fin 4) : lab i (0 : Cell n) = 0 := by fin_cases i <;> simp [lab]
    simp [total, hz]
  have hprod : ‖∏ i, c i‖ = 1 := by
    rw [norm_prod]
    exact prod_eq_one (fun i _ => hc i)
  refine wave_rigid (total q r) h₀ ?_ hprod hu he
  intro a b
  refine ⟨∑ i, 2*q i*lab i a*lab i b, ?_⟩
  intro p
  simp only [total, lab_add, ← sum_sub_distrib]
  apply sum_congr rfl
  intro i _
  ring

/-- The minus sign matches the convention for `overlap`, which twists by
positive exponents before averaging. -/
lemma compatible_model (hc : n.Coprime 2) (q r : Fin 4 → ZMod n)
    (hz : ∀ p, total q r p = 0) :
    ∃ v : Parameters n, ∀ i x, conj (weights (phasesFromParameters v).val (i,x)) =
      chirp (q i) (r i) x := by
  let e (i : Fin 4) (x : ZMod n) := -(q i*x^2+r i*x)
  let p : Phase n := ⟨e 0,e 1,e 2,e 3⟩
  have he (i : Fin 4) : e i 0 = 0 := by simp [e]
  have hp : Compatible p := by
    refine ⟨he 0,he 1,he 2,he 3,?_⟩
    intro x y
    have h := hz (x,y)
    rw [total, Fin.sum_univ_four] at h
    change -(q 0*x^2+r 0*x) + -(q 1*y^2+r 1*y) +
      -(q 2*(x+y)^2+r 2*(x+y)) + -(q 3*(x-y)^2+r 3*(x-y)) = 0
    change q 0*x^2+r 0*x + (q 1*y^2+r 1*y) +
      (q 2*(x+y)^2+r 2*(x+y)) + (q 3*(x-y)^2+r 3*(x-y)) = 0 at h
    linear_combination -h
  obtain ⟨v, hv⟩ := (phases_bijective hc).2 ⟨p,hp⟩
  refine ⟨v,fun i x => ?_⟩
  have hv' : (phasesFromParameters v).val = p := congrArg Subtype.val hv
  have hweight : weights p (i,x) = wave (e i x) := by fin_cases i <;> rfl
  rw [hv', hweight]
  unfold e chirp
  rw [wave_neg, starRingEnd_self_apply]

end ToroidalQueens.Stability
