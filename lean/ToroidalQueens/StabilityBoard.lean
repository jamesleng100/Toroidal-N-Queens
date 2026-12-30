import ToroidalQueens.LocalGeometry
import ToroidalQueens.StabilityDifference
import ToroidalQueens.StabilityPair

/-!
# The four directions of the board

The group of translations acts on all four inputs. After one translation
difference along each of three kernels, the only surviving factor is the
third difference of the remaining input. Every triple of increments on
that input occurs this way, including when the modulus is composite.
-/

noncomputable section
open Finset ComplexConjugate
open ToroidalQueens.Local (Cell lab lab_bijective)

namespace ToroidalQueens.Stability

abbrev Inputs (n : ℕ) := Fin 4 → ZMod n → ℂ

variable {n : ℕ} [NeZero n]

def cell (V : Inputs n) (p : Cell n) : ℂ := ∏ i, V i (lab i p)

def axes (V : Inputs n) : Cell n → ℂ := pair (V 0) (V 1)

def diag (V : Inputs n) (p : Cell n) : ℂ := pair (V 2) (V 3) (diagonals p)

omit [NeZero n] in
lemma cell_eq (V : Inputs n) : cell V = fun p => axes V p * diag V p := by
  funext p
  rw [cell, Fin.prod_univ_four]
  exact mul_assoc (V 0 (lab 0 p) * V 1 (lab 1 p)) (V 2 (lab 2 p)) (V 3 (lab 3 p))

omit [NeZero n] in
lemma axes_uni {V : Inputs n} (h : ∀ i, Uni (V i)) : Uni (axes V) :=
  (h 0).pair (h 1)

omit [NeZero n] in
lemma diag_uni {V : Inputs n} (h : ∀ i, Uni (V i)) : Uni (diag V) :=
  fun p => (h 2).pair (h 3) (diagonals p)

omit [NeZero n] in
lemma cell_uni {V : Inputs n} (h : ∀ i, Uni (V i)) : Uni (cell V) := by
  rw [cell_eq]
  exact (axes_uni h).mul (diag_uni h)

lemma diag_err (hc : n.Coprime 2) (V W : Inputs n) :
    err (diag V) (diag W) = err (pair (V 2) (V 3)) (pair (W 2) (W 3)) :=
  av_bij (diagonals_bijective hc)
    (fun p => ‖pair (V 2) (V 3) p - pair (W 2) (W 3) p‖^2)

lemma cell_err (hc : n.Coprime 2) {V W : Inputs n} (hV : ∀ i, Uni (V i))
    (hW : ∀ i, Uni (W i)) {t : ℝ} (he : ∀ i, err (V i) (W i) ≤ t) :
    err (cell V) (cell W) ≤ 16*t := by
  rw [cell_eq, cell_eq]
  apply le_trans (err_mul (axes_uni hV) (diag_uni hW))
  rw [diag_err hc]
  unfold axes
  have h₁ := pair_err (f' := W 0) (g := V 1) (hV 0).av_sq (hW 1).av_sq
  have h₂ := pair_err (f' := W 2) (g := V 3) (hV 2).av_sq (hW 3).av_sq
  linarith only [h₁,h₂,he 0,he 1,he 2,he 3]

omit [NeZero n] in
lemma lab_add (i : Fin 4) (p q : Cell n) : lab i (p+q) = lab i p + lab i q := by
  fin_cases i <;> simp [lab] <;> abel

lemma av_lab (hc : n.Coprime 2) (i : Fin 4) (f : ZMod n → ℝ) :
    av (fun p => f (lab i p)) = av f := by
  obtain ⟨j,hj⟩ := exists_ne i
  have he := av_bij (lab_bijective hc hj.symm) (fun p : Cell n => f p.1)
  rw [av_prod (fun p : Cell n => f p.1)] at he
  simpa only [av_const] using he

/-- Difference on inputs induced by one board translation. -/
def step (p : Cell n) (V : Inputs n) (i : Fin 4) := dlt (lab i p) (V i)

omit [NeZero n] in
lemma dlt_cell (V : Inputs n) (p : Cell n) : dlt p (cell V) = cell (step p V) := by
  funext x
  simp only [cell, step, dlt, lab_add, map_prod, prod_mul_distrib]

omit [NeZero n] in
lemma dlt_zero {f : ZMod n → ℂ} (hf : Uni f) : dlt 0 f = fun _ => 1 := by
  funext x
  rw [dlt, add_zero, mul_cj (hf x)]

private lemma other_dirs (i : Fin 4) :
    ∃ j k l, i ≠ j ∧ i ≠ k ∧ i ≠ l ∧ ∀ m, m = i ∨ m = j ∨ m = k ∨ m = l := by
  fin_cases i
  · exact ⟨1,2,3,by decide⟩
  · exact ⟨0,2,3,by decide⟩
  · exact ⟨0,1,3,by decide⟩
  · exact ⟨0,1,2,by decide⟩

private lemma kernel_step (hc : n.Coprime 2) {i j : Fin 4} (hij : i ≠ j) (a : ZMod n) :
    ∃ p : Cell n, lab i p = a ∧ lab j p = 0 := by
  obtain ⟨p,hp⟩ := (lab_bijective hc hij).2 (a,0)
  exact ⟨p, congrArg Prod.fst hp, congrArg Prod.snd hp⟩

lemma isolate (hc : n.Coprime 2) {V : Inputs n} (hV : ∀ i, Uni (V i))
    (i : Fin 4) (a b c : ZMod n) :
    ∃ p q r : Cell n, dlt r (dlt q (dlt p (cell V))) =
      fun x => dlt c (dlt b (dlt a (V i))) (lab i x) := by
  obtain ⟨j,k,l,hj,hk,hl,hm⟩ := other_dirs i
  obtain ⟨p,ha,hp⟩ := kernel_step hc hj a
  obtain ⟨q,hb,hq⟩ := kernel_step hc hk b
  obtain ⟨r,hc',hr⟩ := kernel_step hc hl c
  refine ⟨p,q,r,?_⟩
  rw [dlt_cell, dlt_cell, dlt_cell]
  funext x
  rw [cell, prod_eq_single i]
  · simp only [step, ha, hb, hc']
  · intro m _ hne
    unfold step
    rcases hm m with hi | hj' | hk' | hl'
    · exact (hne hi).elim
    · subst m
      rw [hp, dlt_zero (hV j), dlt_const norm_one, dlt_const norm_one]
    · subst m
      rw [hq, dlt_zero ((hV k).dlt _), dlt_const norm_one]
    · subst m
      rw [hr, dlt_zero (((hV l).dlt _).dlt _)]
  · simp

lemma third_differences (hc : n.Coprime 2) {V : Inputs n} (hV : ∀ i, Uni (V i))
    {u : ℂ} (hu : ‖u‖ = 1) {t : ℝ} (he : err (cell V) (fun _ => u) ≤ t)
    (i : Fin 4) (a b c : ZMod n) :
    err (dlt c (dlt b (dlt a (V i)))) (fun _ => 1) ≤ 64*t := by
  obtain ⟨p,q,r,hs⟩ := isolate hc hV i a b c
  have hU := cell_uni hV
  have h₁ := err_dlt_const hU hu p
  have h₂ := err_dlt_const (hU.dlt p) (norm_one : ‖(1 : ℂ)‖ = 1) q
  have h₃ := err_dlt_const ((hU.dlt p).dlt q) (norm_one : ‖(1 : ℂ)‖ = 1) r
  have h : err (dlt r (dlt q (dlt p (cell V)))) (fun _ => 1) ≤ 64*t := by
    linarith only [he,h₁,h₂,h₃]
  rw [hs] at h
  exact (av_lab hc i (fun x => ‖dlt c (dlt b (dlt a (V i))) x - 1‖^2)).symm.trans_le h

end ToroidalQueens.Stability
