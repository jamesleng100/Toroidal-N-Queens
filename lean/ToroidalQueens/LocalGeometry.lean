import ToroidalQueens.Tensor
import ToroidalQueens.LocalDefs

/-!
# Cells and their labels

A mask indicates the single direction, if any, in which the constant
factor is used. Every other factor will be centered.
-/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

abbrev Dir := Fin 4
abbrev Mask := Option Dir
abbrev Cell (n : ℕ) := ZMod n × ZMod n

variable {n : ℕ} [NeZero n]

def lab (d : Dir) (x : Cell n) : ZMod n :=
  ![x.1, x.2, x.1+x.2, x.1-x.2] d

theorem cell_card (n : ℕ) [NeZero n] : Fintype.card (Cell n) = n^2 := by
  simp [Cell, ZMod.card, sq]

theorem mask_card : Fintype.card Mask = 5 := by simp [Mask, Dir]

omit [NeZero n] in
theorem coprime_two (hc : n.Coprime 6) : n.Coprime 2 :=
  (Nat.coprime_mul_iff_right.mp (show n.Coprime (2 * 3) from hc)).1

set_option maxHeartbeats 1000000 in
theorem lab_bijective (hc : n.Coprime 2) {d e : Dir} (he : d ≠ e) :
    Bijective fun p : Cell n => (lab d p, lab e p) := by
  apply Finite.injective_iff_bijective.mp
  rintro ⟨x,y⟩ ⟨u,v⟩ h
  have h₁ := congrArg Prod.fst h
  have h₂ := congrArg Prod.snd h
  fin_cases d <;> fin_cases e <;> try exact (he rfl).elim
  all_goals
    simp [lab] at h₁ h₂
    apply Prod.ext
    · change x = u
      first
      | exact h₁
      | exact h₂
      | linear_combination h₁ + h₂
      | linear_combination h₁ - h₂
      | linear_combination h₂ - h₁
      | apply (two_bijective hc).1; linear_combination h₁ + h₂
    · change y = v
      first
      | exact h₁
      | exact h₂
      | linear_combination h₁ - h₂
      | linear_combination h₂ - h₁
      | apply (two_bijective hc).1; linear_combination h₁ - h₂
      | apply (two_bijective hc).1; linear_combination h₂ - h₁

theorem lab_sum (hc : n.Coprime 2) (d : Dir) {R : Type*} [AddCommMonoid R]
    (f : ZMod n → R) :
    (∑ x : Cell n, f (lab d x)) = n • ∑ t : ZMod n, f t := by
  obtain ⟨e,he⟩ := exists_ne d
  have h := (lab_bijective hc he.symm).sum_comp (fun p : Cell n => f p.1)
  simpa [Fintype.sum_prod_type, ZMod.card, smul_sum] using h

/-- The labels of two colors are independent. -/
theorem lab_sum₂ (hc : n.Coprime 2) {d e : Dir} (he : d ≠ e)
    {R : Type*} [CommSemiring R] (f g : ZMod n → R) :
    (∑ x : Cell n, f (lab d x) * g (lab e x)) = (∑ t, f t) * (∑ u, g u) := by
  have h := (lab_bijective hc he).sum_comp (fun p : Cell n => f p.1 * g p.2)
  rw [sum_mul]
  simpa only [Fintype.sum_prod_type, mul_sum] using h

abbrev Pick (n : ℕ) := Cell n × Mask

theorem pick_card (n : ℕ) [NeZero n] : Fintype.card (Pick n) = n^2 * 5 := by
  unfold Pick
  rw [Fintype.card_prod, cell_card, mask_card]

def atom (x y : ZMod n) : ℝ := (if x = y then (n : ℝ) else 0) - 1

variable {I : Type} [DecidableEq I]

/-- The row embedding specifies the ordered sample. -/
def moment (e : I ↪ ZMod n) (s : Finset I) (f : I → ZMod n) : ℝ :=
  (∑ π : Equiv.Perm (ZMod n), ∏ i ∈ s, atom (π (e i)) (f i)) / (n.factorial : ℝ)

def singles (s : Finset I) (f : I → ZMod n) : Finset I :=
  s.filter fun i => ∀ j ∈ s, i ≠ j → f i ≠ f j

omit [NeZero n] in
theorem mem_singles {s : Finset I} {f : I → ZMod n} {i : I} :
    i ∈ singles s f ↔ i ∈ s ∧ (∀ j ∈ s, i ≠ j → f i ≠ f j) := mem_filter

def active (u : I → Pick n) (s : Finset I) (d : Dir) : Finset I :=
  s.filter fun i => (u i).2 ≠ some d

def labels (u : I → Pick n) (d : Dir) (i : I) := lab d (u i).1

def value [Fintype I] (e : I ↪ ZMod n) (u : I → Pick n) : ℝ :=
  ∏ d, moment e (active u univ d) (labels u d)

end ToroidalQueens.Local
