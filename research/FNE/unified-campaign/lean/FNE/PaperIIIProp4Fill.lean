import FNE.PaperIIIThm3
/-!
# Paper III, Proposition 4: charge-zero filling (S066)

For aligned packet lists with `Mₑ = M_d = M` Hermitian and `Bᵀ = -B`, the price matrix
`S = [[M, B], [Bᴴ, -Mᵀ]]` anticommutes with the antiunitary swap `(x, y) ↦ (ȳ, x̄)`.
Formalized here: the anticommutation, the resulting symmetry `charpoly S = charpoly (-S)`,
the Hermitian identity `charpoly (-A) = ∏ (X + λᵢ)`, equal counts of negative and positive
eigenvalues, and the filling count: the zero-mode count is even and filling every negative
level plus half the zero levels fills exactly half of the `2n` levels, which is charge zero.

The numerical-range step replacing a neutral mixture by a neutral vector is in `JointRange`.
Not formalized: the reduction of the variational formula to identical finite packet lists,
the approximation in spin charts, and the zero-mass fixed-charge sectors.
-/

open Matrix

namespace FNE.PaperIII.Prop4

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The aligned price matrix `S = [[M, B], [Bᴴ, -Mᵀ]]` (identical packet lists in both species). -/
def priceMat (M B : Matrix ι ι ℂ) : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ := fromBlocks M B Bᴴ (-Mᵀ)

/-- The species swap `J = [[0, 1], [1, 0]]`; the map `(x, y) ↦ (ȳ, x̄)` is `v ↦ J v̄`. -/
def swapJ : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ := fromBlocks 0 1 1 0

lemma swapJ_sq : (swapJ : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ) * swapJ = 1 := by
  simp [swapJ, fromBlocks_multiply, ← fromBlocks_one]

omit [Fintype ι] [DecidableEq ι] in
lemma herm_entry {M : Matrix ι ι ℂ} (hM : Mᴴ = M) (i j : ι) : (starRingEnd ℂ) (M i j) = M j i := by
  have := congrFun (congrFun hM j) i
  rw [conjTranspose_apply] at this; exact this

omit [Fintype ι] [DecidableEq ι] in
lemma skew_entry {B : Matrix ι ι ℂ} (hB : Bᵀ = -B) (i j : ι) : B j i = -B i j := by
  have := congrFun (congrFun hB i) j
  simpa using this

omit [Fintype ι] [DecidableEq ι] in
/-- For Hermitian `M`, conjugating `S` entrywise gives its transpose. -/
lemma priceMat_conj {M B : Matrix ι ι ℂ} (hM : Mᴴ = M) :
    (priceMat M B).map star = (priceMat M B)ᵀ := by
  simp only [priceMat, fromBlocks_map, fromBlocks_transpose]
  congr 1 <;> ext i j <;> simp [conjTranspose_apply, herm_entry hM]

/-- **Anticommutation.** For Hermitian `M` and `Bᵀ = -B`, `S J = -J S̄`: the antiunitary
`(x, y) ↦ (ȳ, x̄)` anticommutes with `S`. -/
theorem anticommute {M B : Matrix ι ι ℂ} (hM : Mᴴ = M) (hB : Bᵀ = -B) :
    priceMat M B * swapJ = -(swapJ * (priceMat M B).map star) := by
  simp only [priceMat, swapJ, fromBlocks_map, fromBlocks_multiply, fromBlocks_neg]
  congr 1 <;> ext i j <;> simp [conjTranspose_apply, herm_entry hM]
  · rw [skew_entry hB i j, neg_neg]
  · rw [skew_entry hB j i, map_neg, neg_neg]

/-- `J S̄ J = -S` (from `S J = -J S̄` and `J² = 1`). -/
lemma conj_by_swap {M B : Matrix ι ι ℂ} (hM : Mᴴ = M) (hB : Bᵀ = -B) :
    swapJ * ((priceMat M B).map star) * swapJ = -priceMat M B := by
  have h := anticommute hM hB
  calc swapJ * ((priceMat M B).map star) * swapJ
      = -(-(swapJ * (priceMat M B).map star) * swapJ) := by rw [Matrix.neg_mul, neg_neg]
    _ = -(priceMat M B * swapJ * swapJ) := by rw [h]
    _ = -priceMat M B := by rw [Matrix.mul_assoc, swapJ_sq, Matrix.mul_one]

/-- **Spectral symmetry.** `S` and `-S` have the same characteristic polynomial, so every
eigenvalue `λ` of the price matrix comes with `-λ` at equal multiplicity. -/
theorem charpoly_symm {M B : Matrix ι ι ℂ} (hM : Mᴴ = M) (hB : Bᵀ = -B) :
    (priceMat M B).charpoly = (-priceMat M B).charpoly := by
  let U : (Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ)ˣ := ⟨swapJ, swapJ, swapJ_sq, swapJ_sq⟩
  have hinv : (U.val)⁻¹ = swapJ := by
    rw [Matrix.inv_eq_left_inv (B := swapJ) swapJ_sq]
  have key : U.val * (priceMat M B).map star * (U.val)⁻¹ = -priceMat M B := by
    rw [hinv]; exact conj_by_swap hM hB
  rw [← key, charpoly_units_conj, priceMat_conj hM, charpoly_transpose]

/-- **Half filling gives charge zero.** If the negative and positive eigenvalue counts agree
(as spectral symmetry gives), the zero count is even and filling all negative and half the zero
levels of a `2n`-level problem fills exactly `n` levels, so the charge `filled − n` is zero. -/
theorem half_filling (n neg nz pos : ℕ) (htot : neg + nz + pos = 2 * n) (hsym : neg = pos) :
    Even nz ∧ neg + nz / 2 = n := by
  subst hsym
  exact ⟨⟨n - neg, by omega⟩, by omega⟩

/-- A charge-`q` sector at mass `m ≥ 0` costs at least `m|q|`: with `a` electrons and `b`
positrons, each of energy at least `m`, `m(a + b) ≥ m|a − b|`. -/
theorem charge_cost (m a b : ℝ) (hm : 0 ≤ m) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    m * |a - b| ≤ m * (a + b) := by
  apply mul_le_mul_of_nonneg_left _ hm
  rw [abs_le]; constructor <;> linarith

/-- Section 7 dimension check: `U` has energy dimension `s`, `J_s` has `8 − s`, so `√(U J_s)`
has dimension four. -/
theorem dimension_check (s : ℝ) : (s + (8 - s)) / 2 = 4 := by ring


section Count
open Polynomial Unitary

variable {n : Type*} [Fintype n] [DecidableEq n]

lemma charpoly_neg_herm {A : Matrix n n ℂ} (hA : A.IsHermitian) :
    (-A).charpoly = ∏ i, (X - C (-(hA.eigenvalues i : ℂ))) := by
  conv_lhs => rw [hA.spectral_theorem, conjStarAlgAut_apply, ← neg_mul, ← mul_neg,
    charpoly_mul_comm, ← mul_assoc]
  simp
  have h := charpoly_diagonal (R := ℂ) (fun i : n => -(hA.eigenvalues i : ℂ))
  convert h using 2
  simp

lemma roots_neg_herm {A : Matrix n n ℂ} (hA : A.IsHermitian) :
    (-A).charpoly.roots = Multiset.map (fun i => -(hA.eigenvalues i : ℂ)) Finset.univ.val := by
  rw [charpoly_neg_herm hA, Polynomial.roots_prod]
  · simp
  · exact Finset.prod_ne_zero_iff.mpr fun i _ => X_sub_C_ne_zero _

/-- Charpoly symmetry `S.charpoly = (-S).charpoly` of a Hermitian matrix forces as many negative
as positive eigenvalues (counted with multiplicity). -/
lemma count_neg_eq_pos {A : Matrix n n ℂ} (hA : A.IsHermitian)
    (hsym : A.charpoly = (-A).charpoly) :
    (Finset.univ.filter fun i => hA.eigenvalues i < 0).card =
      (Finset.univ.filter fun i => 0 < hA.eigenvalues i).card := by
  have h := congrArg Polynomial.roots hsym
  rw [hA.roots_charpoly_eq_eigenvalues, roots_neg_herm hA] at h
  have h2 := congrArg (fun m : Multiset ℂ => (m.filter fun z => z.re < 0).card) h
  simp only [Multiset.filter_map, Multiset.card_map] at h2
  simpa [Finset.card_def, Finset.filter_val] using h2

end Count

omit [Fintype ι] [DecidableEq ι] in
lemma priceMat_herm {M B : Matrix ι ι ℂ} (hM : Mᴴ = M) : (priceMat M B).IsHermitian := by
  unfold IsHermitian priceMat
  rw [fromBlocks_conjTranspose, conjTranspose_conjTranspose, hM, conjTranspose_neg,
    conjTranspose_transpose_eq_transpose_conjTranspose, hM]

/-- Paper III Prop 4, counting step: the particle-hole symmetric price matrix has as many
negative as positive eigenvalues, so with `nz` zero modes the negative modes plus half the zero
modes fill exactly half of the `2n` levels (charge-zero filling). -/
theorem charge_zero_filling {M B : Matrix ι ι ℂ} (hM : Mᴴ = M) (hB : Bᵀ = -B) :
    let h := priceMat_herm (B := B) hM
    let neg := (Finset.univ.filter fun i => h.eigenvalues i < 0).card
    let nz := (Finset.univ.filter fun i => h.eigenvalues i = 0).card
    Even nz ∧ neg + nz / 2 = Fintype.card ι := by
  intro h neg nz
  have hc := count_neg_eq_pos h (charpoly_symm hM hB)
  set pos := (Finset.univ.filter fun i => 0 < h.eigenvalues i).card
  have htot : neg + nz + pos = 2 * Fintype.card ι := by
    have e1 := Finset.card_filter_add_card_filter_not
      (s := (Finset.univ : Finset (ι ⊕ ι))) (fun i => h.eigenvalues i < 0)
    have e2 := Finset.card_filter_add_card_filter_not
      (s := (Finset.univ.filter fun i => ¬ h.eigenvalues i < 0)) (fun i => h.eigenvalues i = 0)
    rw [Finset.filter_filter, Finset.filter_filter] at e2
    have f1 : (Finset.univ.filter fun i => ¬ h.eigenvalues i < 0 ∧ h.eigenvalues i = 0) =
        Finset.univ.filter fun i => h.eigenvalues i = 0 := by
      ext i; simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      constructor
      · exact fun hh => hh.2
      · intro hh; exact ⟨by rw [hh]; exact lt_irrefl 0, hh⟩
    have f2 : (Finset.univ.filter fun i => ¬ h.eigenvalues i < 0 ∧ ¬ h.eigenvalues i = 0) =
        Finset.univ.filter fun i => 0 < h.eigenvalues i := by
      ext i; simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      constructor
      · rintro ⟨a, b⟩; exact lt_of_le_of_ne (not_lt.mp a) (Ne.symm b)
      · intro hh; exact ⟨not_lt.mpr hh.le, hh.ne'⟩
    rw [f1, f2] at e2
    rw [Finset.card_univ, Fintype.card_sum] at e1
    omega
  exact half_filling _ neg nz pos htot hc

end FNE.PaperIII.Prop4
