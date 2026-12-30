import ToroidalQueens.StabilityScale

/-! # Product inputs and approximate alignment of the two cell factors -/

noncomputable section
open Finset ComplexConjugate

namespace ToroidalQueens.Stability

variable {A B : Type} [Fintype A] [Fintype B]

def pair (f : A → ℂ) (g : B → ℂ) (p : A × B) : ℂ := f p.1 * g p.2

omit [Fintype A] [Fintype B] in
lemma Uni.pair {f : A → ℂ} {g : B → ℂ} (hf : Uni f) (hg : Uni g) :
    Uni (pair f g) := by
  intro p
  rw [Stability.pair, norm_mul, hf _, hg _, one_mul]

lemma pair_energy (f : A → ℂ) (g : B → ℂ) :
    av (fun p => ‖pair f g p‖^2) =
      av (fun x => ‖f x‖^2) * av (fun y => ‖g y‖^2) := by
  rw [av_prod]
  simp only [pair, norm_mul, mul_pow, mul_av, av_mul]

lemma pair_err {f f' : A → ℂ} {g g' : B → ℂ}
    (hf : av (fun x => ‖f x‖^2) = 1) (hg : av (fun y => ‖g' y‖^2) = 1) :
    err (pair f g) (pair f' g') ≤ 2 * (err f f' + err g g') := by
  have h₁ : err (pair f g) (pair f g') = err g g' := by
    unfold err pair
    simp only [← mul_sub]
    exact (pair_energy f (fun y => g y - g' y)).trans (by rw [hf, one_mul])
  have h₂ : err (pair f g') (pair f' g') = err f f' := by
    unfold err pair
    simp only [← sub_mul]
    exact (pair_energy (fun x => f x - f' x) g').trans (by rw [hg, mul_one])
  have he := err_tri (pair f g) (pair f g') (pair f' g')
  rw [h₁, h₂, add_comm] at he
  exact he

lemma aligned {f g : A → ℂ} (hf : av (fun x => ‖f x‖^2) = 1)
    (hg : av (fun x => ‖g x‖^2) = 1) :
    ∃ c : ℂ, ‖c‖ = 1 ∧
      err f (fun x => c * conj (g x)) = 2 - 2 * ‖av (fun x => f x * g x)‖ := by
  let m := av (fun x => f x * g x)
  obtain ⟨c,hc,h⟩ := Complex.exists_norm_mul_eq_self m
  have h₁ : av (fun x => ‖c * conj (g x)‖^2) = 1 := by
    simp only [norm_mul, hc, Complex.norm_conj, one_mul, hg]
  have h₂ : av (fun x => f x * conj (c * conj (g x))) = (‖m‖ : ℂ) := by
    calc
      _ = av (fun x => f x * g x * conj c) := by
        apply av_congr
        intro x
        rw [map_mul, starRingEnd_self_apply]
        ring
      _ = m * conj c := av_mul _ _
      _ = c * (‖m‖ : ℂ) * conj c := congrArg (fun z => z * conj c) h.symm
      _ = _ := by rw [mul_comm c, mul_assoc, mul_cj hc, mul_one]
  refine ⟨c,hc,?_⟩
  rw [err_expand, h₁, hf, h₂, Complex.ofReal_re, one_add_one_eq_two]

end ToroidalQueens.Stability
