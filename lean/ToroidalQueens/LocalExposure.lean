import ToroidalQueens.LocalGeometry

/-!
# Sequential exposure data

For a fixed ordering, each newly exposed cell is charged for up to two
directions already seen. Full cell repetitions have a smaller choice set
and receive a separate charge.
-/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

variable {m n : ℕ} [NeZero n]

abbrev Order (m : ℕ) := Equiv.Perm (Fin m)
abbrev Sample (m n : ℕ) := Fin m → Pick n

def hits (x y : Pick n) : Prop := ∃ d, lab d x.1 = lab d y.1

omit [NeZero n] in
theorem hits_symm {x y : Pick n} (h : hits x y) : hits y x :=
  h.imp fun _ he => he.symm

omit [NeZero n] in
theorem hits_self (x : Pick n) : hits x x := ⟨0,rfl⟩

/-- Every row belongs to a pair of identical picks, and different pairs
    have disjoint direction labels. -/
def Paired (s : Finset (Fin m)) (u : Sample m n) : Prop :=
  ∀ i ∈ s, ∃ j ∈ s, j ≠ i ∧ u j = u i ∧
    ∀ k ∈ s, k ≠ i → hits (u i) (u k) → k = j

def lone (u : Sample m n) (i : Fin m) : Finset Dir :=
  univ.filter fun d => i ∈ singles (active u univ d) (labels u d)

def visible (u : Sample m n) (s : Finset (Fin m)) (x : Cell n) : Finset Dir :=
  univ.filter fun d => ∃ j ∈ s, lab d x = labels u d j

def seen (u : Sample m n) (s : Finset (Fin m)) (x : Cell n) : ℕ :=
  min 2 (visible u s x).card

def duplicate (u : Sample m n) (s : Finset (Fin m)) (x : Cell n) : ℕ :=
  if ∃ j ∈ s, x = (u j).1 then 1 else 0

def past (p : Order m) (i : Fin m) : Finset (Fin m) :=
  univ.filter fun j => p j < p i

theorem mem_past {p : Order m} {i j : Fin m} : j ∈ past p i ↔ p j < p i := by
  simp [past]

def coin (q : ℝ) (u : Sample m n) (s : Finset (Fin m)) (x : Cell n) : ℝ :=
  q^(2 * seen u s x) * (m : ℝ) ^ duplicate u s x

def bill (q : ℝ) (u : Sample m n) (p : Order m) : ℝ :=
  ∏ i, coin q u (past p i) (u i).1

omit [NeZero n] in
theorem coin_nonneg {q : ℝ} (hq : 0 ≤ q)
    (u : Sample m n) (s : Finset (Fin m)) (x : Cell n) :
    0 ≤ coin q u s x := by unfold coin; positivity

theorem bill_nonneg {q : ℝ} (hq : 0 ≤ q) (u : Sample m n) (p : Order m) :
    0 ≤ bill q u p := prod_nonneg fun _ _ => coin_nonneg hq _ _ _

end ToroidalQueens.Local
