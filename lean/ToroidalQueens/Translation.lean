import ToroidalQueens.Polya

/-! # Rooted counts and elementary bounds on the labelled count -/

noncomputable section
open Function
open scoped Classical

namespace ToroidalQueens

variable {G : Type*} [AddCommGroup G]

abbrev Rooted (G : Type*) [AddCommGroup G] := {f : Board G // f.val 0 = 0}

def shift (c : G) (f : Board G) : Board G := by
  have h : Bijective (fun x => c + x) := (Equiv.addLeft c).bijective
  refine ⟨fun x => c + f.val x, h.comp f.property.1, ?_, ?_⟩
  · simpa only [comp_def, add_assoc] using h.comp f.property.2.1
  · simpa only [comp_def, sub_eq_add_neg, add_assoc] using h.comp f.property.2.2

@[simp] theorem shift_apply (c : G) (f : Board G) (x : G) :
    (shift c f).val x = c + f.val x := rfl

/-- Record the value at zero and translate the board so that it fixes zero. -/
def originEquiv (G : Type*) [AddCommGroup G] : Board G ≃ G × Rooted G where
  toFun f := (f.val 0, ⟨shift (-(f.val 0)) f, by simp⟩)
  invFun p := shift p.1 p.2.val
  left_inv f := by
    apply Subtype.ext
    funext x
    change (shift (f.val 0) (shift (-(f.val 0)) f)).val x = f.val x
    simp
  right_inv := by
    rintro ⟨c, f, hf⟩
    apply Prod.ext
    · change (shift c f).val 0 = c
      simp [hf]
    · apply Subtype.ext
      apply Subtype.ext
      funext x
      change (shift (-((shift c f).val 0)) (shift c f)).val x = f.val x
      simp [hf]

theorem count_by_origin (n : ℕ) [NeZero n] :
    T n = n * Fintype.card (Rooted (ZMod n)) := by
  unfold T
  rw [Fintype.card_congr (originEquiv (ZMod n)), Fintype.card_prod, ZMod.card]

theorem order_dvd_count (n : ℕ) [NeZero n] : n ∣ T n :=
  ⟨_, count_by_origin n⟩

theorem count_le_factorial (n : ℕ) [NeZero n] : T n ≤ n.factorial := by
  let embed (f : Board (ZMod n)) := Equiv.ofBijective f.val f.property.1
  have hi : Injective embed := by
    intro f g h
    apply Subtype.ext
    funext x
    exact congrArg (fun e : Equiv.Perm (ZMod n) => e x) h
  simpa only [Fintype.card_perm, ZMod.card, T] using Fintype.card_le_of_injective embed hi

theorem count_one : T 1 = 1 := by
  have hl := (polya 1).mpr (by decide)
  have hu : T 1 ≤ 1 := by simpa using count_le_factorial 1
  omega

end ToroidalQueens
