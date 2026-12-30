import ToroidalQueens.LocalEdge
import ToroidalQueens.LocalResample

/-! # Recurrence for the signed and absolute sums of pair weights -/

noncomputable section
open Function Finset
open scoped Classical

namespace ToroidalQueens.Local

variable {m n : ℕ} [NeZero n]
variable {s : Finset (Fin m)} {i j : Fin m} {u v : Sample m n}

omit [NeZero n] in
private theorem wick_congr (h : ∀ k ∈ s, u k = v k) : wick s u = wick s v := by
  have hp : Paired s u ↔ Paired s v := by
    simp +contextual [Paired,h]
    exact forall_congr' fun i => forall_congr' fun _ =>
      exists_congr fun j => and_congr_right fun hj => by rw [h j hj]
  have ha (d : Dir) : active u s d = active v s d := by
    ext k
    simp +contextual [active,h]
  simp only [wick,hp,sign,ha]

private theorem touched_congr (h : ∀ k ∈ s, u k = v k) : touched u s = touched v s := by
  have hv (x : Cell n) : visible u s x = visible v s x := by
    ext d
    simp only [visible,mem_filter,mem_univ,true_and,labels]
    exact exists_congr fun j => and_congr_right fun hj => by rw [h j hj]
  simp only [touched,hv]

private def part (F : ℝ → ℝ) (s : Finset (Fin m)) (i j : Fin m) (u : Sample m n) : ℝ :=
  if Edge s u i j then F (wick s u) else 0

private theorem wick_parts (F : ℝ → ℝ) (hF : F 0 = 0) (hi : i ∈ s) (u : Sample m n) :
    F (wick s u) = ∑ j ∈ s.erase i, part F s i j u := by
  by_cases h : Paired s u
  · obtain ⟨j,hj,hji,he,hu⟩ := h i hi
    rw [sum_eq_single j]
    · exact (if_pos (edge_iff.mpr ⟨he,hu⟩)).symm
    · intro k hk hkj
      apply if_neg
      intro he'
      obtain ⟨hki,hk⟩ := mem_erase.mp hk
      exact hkj (hu k hk hki (by rw [he'.1]; exact hits_self _))
    · exact fun hn => (hn (mem_erase.mpr ⟨hji,hj⟩)).elim
  simp [part,wick,h,hF]

private theorem wick_part_update (F : ℝ → ℝ) (hi : i ∈ s) (hj : j ∈ s) (hji : j ≠ i)
    (u : Sample m n) (x y : Pick n) :
    part F s i j (update (update u i x) j y) =
      if x = y then
        if x.1 ∈ touched u (rest s i j) then 0
        else F (maskSign x.2 * wick (rest s i j) u)
      else 0 := by
  let v := update (update u i x) j y
  have hu (k : Fin m) (hk : k ∈ rest s i j) : v k = u k := by
    obtain ⟨_,hki,hkj⟩ := mem_rest.mp hk
    simp [v,hki,hkj]
  have he : part F s i j v =
      if Edge s v i j then F (maskSign (v i).2 * wick (rest s i j) v) else 0 := by
    by_cases h : Edge s v i j
    · rw [part, if_pos h, if_pos h, wick_rest hi hj hji h]
    · rw [part, if_neg h, if_neg h]
  have hv : v i = x := by simp [v,hji.symm]
  have hw : v j = y := by simp [v]
  change part F s i j v = _
  rw [he]
  simp only [Edge,hv,hw,touched_congr hu,wick_congr hu]
  split_ifs <;> simp_all

private theorem mask_sum (F : ℝ → ℝ) (a : ℝ) :
    (∑ t : Mask, F (maskSign t * a)) = F a + 4 * F (-a) := by
  simp [Fintype.sum_option, maskSign_none, maskSign_some, Dir, nsmul_eq_mul]

private theorem sum_compl (A : Finset (Cell n)) (z : ℝ) :
    (∑ x : Cell n, if x ∈ A then (0 : ℝ) else z) =
      ((n : ℝ)^2 - A.card) * z := by
  have h : (∑ x, if x ∈ A then z else (0 : ℝ)) = A.card * z := by
    rw [← sum_filter]
    simp [nsmul_eq_mul]
  have he : ∑ x : Cell n, (if x ∈ A then (0 : ℝ) else z) =
      ∑ x, (z - if x ∈ A then z else 0) := by
    refine sum_congr rfl fun x _ => ?_
    split <;> simp
  rw [he, sum_sub_distrib, h, sum_const, card_univ, cell_card, nsmul_eq_mul,
    Nat.cast_pow, sub_mul]

private theorem part_average (F : ℝ → ℝ) (hi : i ∈ s) (hj : j ∈ s) (hji : j ≠ i)
    (u : Sample m n) :
    (∑ x : Pick n, ∑ y : Pick n, part F s i j (update (update u i x) j y)) =
      ((n : ℝ)^2 - (touched u (rest s i j)).card) *
        (F (wick (rest s i j) u) + 4*F (-wick (rest s i j) u)) := by
  simp only [wick_part_update F hi hj hji, sum_ite_eq, mem_univ, if_true]
  rw [Fintype.sum_prod_type, ← sum_compl]
  apply sum_congr rfl
  intro x _
  by_cases h : x ∈ touched u (rest s i j)
  · simp [h]
  · simp only [if_neg h]
    exact mask_sum _ _

theorem wick_recurrence (n : ℕ) [NeZero n] (F : ℝ → ℝ) (hF : F 0 = 0) (hi : i ∈ s) :
    (Fintype.card (Pick n) : ℝ)^2 * (∑ u : Sample m n, F (wick s u)) =
      ∑ j ∈ s.erase i, ∑ u : Sample m n,
        ((n : ℝ)^2 - (touched u (rest s i j)).card) *
          (F (wick (rest s i j) u) + 4*F (-wick (rest s i j) u)) := by
  have h (u : Sample m n) := wick_parts F hF hi u
  simp_rw [h]
  rw [sum_comm, mul_sum]
  refine sum_congr rfl fun j hj => ?_
  rw [← sum_update_two (part F s i j) i j]
  obtain ⟨hji,hj⟩ := mem_erase.mp hj
  exact sum_congr rfl fun u _ => part_average F hi hj hji u

end ToroidalQueens.Local
