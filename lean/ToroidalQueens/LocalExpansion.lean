import ToroidalQueens.LocalCenter

/-!
# Expansion of the normalized local coefficient

After division by the fourth power of the permutation density, term m
is a sum of products of four centered permutation moments.
-/

noncomputable section
open Function Finset MvPolynomial
open scoped Classical

namespace ToroidalQueens.Local

variable {m n : ℕ} [NeZero n]

def decomp (h : m ≤ n) : Fin m ⊕ Fin (n-m) ≃ ZMod n :=
  Fintype.equivOfCardEq (by simp [ZMod.card, Nat.add_sub_of_le h])

def rows (h : m ≤ n) : Fin m ↪ ZMod n :=
  ⟨fun i => decomp h (Sum.inl i), (decomp h).injective.comp Sum.inl_injective⟩

def term (n m : ℕ) [NeZero n] : ℝ :=
  if h : m ≤ n then (n.choose m : ℝ) *
    (∑ u : Fin m → Pick n, value (rows h) u) / (n : ℝ)^(2*m) else 0

private def padded (h : m ≤ n) (u : Fin m → Pick n) (d : Dir)
    (i : ZMod n) : ZMod n → ℝ :=
  Sum.elim (fun k => activity (u k) d) (fun _ _ => 1) ((decomp h).symm i)

private theorem padded_product (h : m ≤ n) (u : Fin m → Pick n) :
    (∏ d, plane d (padded h u d)) =
      (∏ d, mean n d) ^ (n-m) * ∏ i, piece (u i) := by
  have hl (d : Dir) :
      plane d (padded h u d) = mean n d ^ (n-m) * ∏ i, lin d (activity (u i) d) := by
    rw [plane, ← (decomp h).prod_comp, Fintype.prod_sum_type, mul_comm]
    simp [padded, mean]
  simp only [hl, prod_mul_distrib, ← prod_pow, piece]
  congr 1
  exact prod_comm

private theorem padded_average (h : m ≤ n) (u : Fin m → Pick n) (d : Dir) :
    (∑ π : Equiv.Perm (ZMod n), ∏ i, padded h u d i (π i)) / (n : ℝ)^n =
      density n * moment (rows h) (active u univ d) (labels u d) := by
  have hp (π : Equiv.Perm (ZMod n)) :
      (∏ i, padded h u d i (π i)) =
        ∏ i ∈ active u univ d, atom (π (rows h i)) (labels u d i) := by
    rw [← (decomp h).prod_comp, Fintype.prod_sum_type]
    simp [padded, active, prod_filter, activity, rows, labels]
  have hf : (n.factorial : ℝ) ≠ 0 := by positivity
  simp only [hp, density, moment]
  field_simp
  ring

private theorem coeff_padded (h : m ≤ n) (u : Fin m → Pick n) :
    coeff (squarefree (ZMod n)) ((∏ d, mean n d) ^ (n-m) * ∏ i, piece (u i)) =
      ↑(density n ^ 4 * value (rows h) u) := by
  rw [← padded_product h u, coeff_planes]
  simp only [padded_average, value, Complex.ofReal_mul, prod_mul_distrib, prod_const,
    card_univ, Dir, Fintype.card_fin, Complex.ofReal_pow, Complex.ofReal_prod]

private theorem expansion (hc : n.Coprime 2) (m : ℕ) :
    C (↑(n.choose m) : ℂ) * flat n ^ (n-m) *
        (boardPolynomial ℂ (ZMod n) - flat n) ^ m =
      C ((n.choose m : ℂ) * (n : ℂ)^(2*(n-m))) *
        ∑ u : Fin m → Pick n, ((∏ d, mean n d) ^ (n-m) * ∏ i, piece (u i)) := by
  have he : (boardPolynomial ℂ (ZMod n) - flat n) ^ m =
      ∑ u : Fin m → Pick n, ∏ i, piece (u i) := by
    rw [board_sub_flat hc, ← Fintype.prod_sum (fun (_ : Fin m) (u : Pick n) => piece u)]
    simp
  rw [he, flat_eq, mul_pow, ← map_pow, ← pow_mul, ← mul_assoc, ← map_mul, mul_assoc,
    ← mul_sum]

theorem term_eq (hc : n.Coprime 2) (h : m ≤ n) :
    functional (C (↑(n.choose m) : ℂ) * flat n ^ (n-m) *
      (boardPolynomial ℂ (ZMod n) - flat n) ^ m) = ↑(density n ^ 4 * term n m) := by
  have hn : (n : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne n
  have hp : (n : ℂ)^(2*n) = (n : ℂ)^(2*(n-m)) * (n : ℂ)^(2*m) := by
    rw [← pow_add, ← Nat.mul_add, Nat.sub_add_cancel h]
  rw [expansion hc, functional, coeff_C_mul, coeff_sum, term, dif_pos h, hp]
  simp only [coeff_padded h, Complex.ofReal_mul, Complex.ofReal_div, Complex.ofReal_pow,
    Complex.ofReal_natCast, Complex.ofReal_sum, ← mul_sum]
  field_simp
  <;> ring

theorem local_identity (hc : n.Coprime 2) (h : m ≤ n) :
    functional (localPolynomial n m) / (localScale n : ℂ) =
      ↑((∑ k ∈ range (m+1), term n k) / Real.exp (-(3 : ℝ) / 2)) := by
  have hs (k : ℕ) (hk : k ∈ range (m+1)) :=
    term_eq hc ((Nat.le_of_lt_succ (mem_range.mp hk)).trans h)
  simp only [functional] at hs
  rw [functional, localPolynomial, coeff_sum, sum_div, sum_congr rfl hs]
  have hd : density n ≠ 0 :=
    div_ne_zero (by exact_mod_cast (Nat.factorial_pos n).ne')
      (pow_ne_zero _ (by exact_mod_cast NeZero.ne n))
  rw [← Complex.ofReal_sum, ← mul_sum, ← Complex.ofReal_div, localScale,
    mul_comm (Real.exp (-(3 : ℝ) / 2)), mul_div_mul_left _ _ (pow_ne_zero 4 hd)]

end ToroidalQueens.Local
