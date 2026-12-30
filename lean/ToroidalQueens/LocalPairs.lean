import ToroidalQueens.LocalExposure

/-!
# The contribution of isolated pairs

Each active, repeated pair in one direction gives a factor −1. The
surviving factor is +1 for the mask with four active directions, and
−1 for each of the other four masks.
-/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

variable {m n : ℕ}

def Couples (s : Finset (Fin m)) (f : Fin m → ZMod n) : Prop :=
  ∀ i ∈ s, ∃ j ∈ s, j ≠ i ∧ f j = f i ∧ ∀ k ∈ s, k ≠ i → f k = f i → k = j

def pairFactor (k : ℕ) : ℝ := (-1 : ℝ)^(k/2)

theorem pairFactor_add_two (k : ℕ) : pairFactor (k+2) = -pairFactor k := by
  simp [pairFactor, show (k+2)/2 = k/2+1 by omega, pow_succ]

theorem abs_pairFactor (k : ℕ) : |pairFactor k| = 1 := by simp [pairFactor, abs_pow]

def sign (s : Finset (Fin m)) (u : Sample m n) : ℝ :=
  ∏ d, pairFactor (active u s d).card

def wick (s : Finset (Fin m)) (u : Sample m n) : ℝ :=
  if Paired s u then sign s u else 0

def pairMain : ℕ → ℝ
  | 0 => 1
  | 1 => 0
  | k+2 => (-3) * (k+1 : ℝ) * pairMain k

-- Share the equation proofs between the recurrence and the series.
theorem pairMain_zero : pairMain 0 = 1 := rfl

theorem pairMain_one : pairMain 1 = 0 := rfl

theorem pairMain_add_two (k : ℕ) :
    pairMain (k+2) = (-3) * (k+1 : ℝ) * pairMain k := by
  rw [pairMain]

theorem paired_couples {s : Finset (Fin m)} {u : Sample m n}
    (h : Paired s u) (d : Dir) : Couples (active u s d) (labels u d) := by
  intro i hi
  obtain ⟨hi,ha⟩ := mem_filter.mp hi
  obtain ⟨j,hj,hji,he,hu⟩ := h i hi
  refine ⟨j,mem_filter.mpr ⟨hj,by rw [he]; exact ha⟩,hji,?_,?_⟩
  · simp [labels, he]
  · exact fun k hk hki hk' => hu k (mem_filter.mp hk).1 hki ⟨d,hk'.symm⟩

theorem couples_empty_singles {s : Finset (Fin m)} {f : Fin m → ZMod n}
    (h : Couples s f) : singles s f = ∅ := by
  refine eq_empty_of_forall_not_mem fun i hi => ?_
  obtain ⟨hi,hu⟩ := mem_singles.mp hi
  obtain ⟨j,hj,hji,he,_⟩ := h i hi
  exact hu j hj hji.symm he.symm

end ToroidalQueens.Local
