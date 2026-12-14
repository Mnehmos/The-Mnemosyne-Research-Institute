/-
Paper II (draft 2.5), Proposition 2, finite-dimensional core: spectral pairing.

In a common orthonormal list of n packets with A_e = A_d = A (Hermitian) and Bᵀ = -B,
the one-body stress matrix S = [[A, B], [Bᴴ, -Aᵀ]] on ℂⁿ ⊕ ℂⁿ satisfies
* the antilinear isometry J(x, y) = (ȳ, x̄) anticommutes with S;
* eigenvectors of λ map to eigenvectors of -λ;
* the eigenvalues (with multiplicity) are symmetric under λ ↦ -λ;
* so #negative = #positive, the zero count is even, and
  #negative + (#zero)/2 = n (filling every negative level and half the zero levels
  occupies exactly n levels, the count that gives charge zero).
-/
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.LinearAlgebra.Matrix.Charpoly.Basic
import Mathlib.Algebra.Polynomial.Roots

open Matrix Polynomial
open scoped ComplexOrder

set_option linter.unusedSectionVars false

namespace FNE.PaperIIPairing

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The one-body stress matrix in the aligned frame. -/
def Sp (A B : Matrix ι ι ℂ) : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ := fromBlocks A B Bᴴ (-Aᵀ)

/-- The antilinear map J(x, y) = (ȳ, x̄). -/
def J (v : ι ⊕ ι → ℂ) : ι ⊕ ι → ℂ := fun k => star (v k.swap)

@[simp] lemma J_inl (v : ι ⊕ ι → ℂ) (i : ι) : J v (.inl i) = star (v (.inr i)) := rfl
@[simp] lemma J_inr (v : ι ⊕ ι → ℂ) (i : ι) : J v (.inr i) = star (v (.inl i)) := rfl

lemma J_J (v : ι ⊕ ι → ℂ) : J (J v) = v := by
  ext k; simp [J]

lemma J_add (v w : ι ⊕ ι → ℂ) : J (v + w) = J v + J w := by
  ext k; simp [J]

lemma J_smul (c : ℂ) (v : ι ⊕ ι → ℂ) : J (c • v) = star c • J v := by
  ext k; simp [J]

/-- J is antiunitary: ⟨Jv, Jw⟩ = conj ⟨v, w⟩. -/
lemma J_dot (v w : ι ⊕ ι → ℂ) : star (J v) ⬝ᵥ J w = star (star v ⬝ᵥ w) := by
  simp only [dotProduct, Fintype.sum_sum_type, J_inl, J_inr, Pi.star_apply, star_star, star_sum,
    star_add]
  simp only [star_mul', star_star]
  ring

lemma Sp_isHermitian {A B : Matrix ι ι ℂ} (hA : A.IsHermitian) : (Sp A B).IsHermitian := by
  unfold Sp
  refine IsHermitian.fromBlocks hA (by simp) ?_
  unfold IsHermitian
  rw [conjTranspose_neg]
  congr 1
  ext i j
  simp only [conjTranspose_apply, transpose_apply]
  exact congrFun (congrFun hA.eq j) i

/-- J anticommutes with S. -/
theorem anticomm {A B : Matrix ι ι ℂ} (hA : A.IsHermitian) (hB : Bᵀ = -B)
    (v : ι ⊕ ι → ℂ) : Sp A B *ᵥ J v = -J (Sp A B *ᵥ v) := by
  have hAe : ∀ i j, star (A j i) = A i j := fun i j => by
    simpa using congrFun (congrFun hA.eq i) j
  have hBe : ∀ i j, B j i = -B i j := fun i j => by
    simpa using congrFun (congrFun hB i) j
  ext (i | i)
  · simp only [Sp, mulVec, dotProduct, Fintype.sum_sum_type, fromBlocks_apply₁₁,
      fromBlocks_apply₁₂, fromBlocks_apply₂₁, fromBlocks_apply₂₂, J_inl, J_inr, Pi.neg_apply,
      star_add, star_sum, star_mul', star_star, conjTranspose_apply]
    have e1 : ∑ x, B x i * star (v (.inl x)) = -∑ x, B i x * star (v (.inl x)) := by
      rw [← Finset.sum_neg_distrib]
      exact Finset.sum_congr rfl fun x _ => by rw [hBe i x]; ring
    have e2 : ∑ x, star ((-Aᵀ) i x) * star (v (.inr x)) = -∑ x, A i x * star (v (.inr x)) := by
      rw [← Finset.sum_neg_distrib]
      exact Finset.sum_congr rfl fun x _ => by
        simp [hAe i x]
    rw [e1, e2]; ring
  · simp only [Sp, mulVec, dotProduct, Fintype.sum_sum_type, fromBlocks_apply₁₁,
      fromBlocks_apply₁₂, fromBlocks_apply₂₁, fromBlocks_apply₂₂, J_inl, J_inr, Pi.neg_apply,
      star_add, star_sum, star_mul', star_star, conjTranspose_apply]
    have e1 : ∑ x, star (B x i) * star (v (.inr x)) = -∑ x, star (B i x) * star (v (.inr x)) := by
      rw [← Finset.sum_neg_distrib]
      exact Finset.sum_congr rfl fun x _ => by rw [hBe i x, star_neg]; ring
    have e2 : ∑ x, (-Aᵀ) i x * star (v (.inl x)) = -∑ x, star (A i x) * star (v (.inl x)) := by
      rw [← Finset.sum_neg_distrib]
      exact Finset.sum_congr rfl fun x _ => by simp [hAe x i]
    rw [e1, e2]; ring

/-- Eigenvectors of λ (real) go to eigenvectors of -λ. -/
theorem eigen_pair {A B : Matrix ι ι ℂ} (hA : A.IsHermitian) (hB : Bᵀ = -B)
    (v : ι ⊕ ι → ℂ) (lam : ℝ) (hv : Sp A B *ᵥ v = (lam : ℂ) • v) :
    Sp A B *ᵥ J v = ((-lam : ℝ) : ℂ) • J v := by
  rw [anticomm hA hB, hv, J_smul]
  simp [Complex.conj_ofReal]

/-- Sᵀ is minus S conjugated by the swap of the two copies. -/
lemma transpose_eq {A B : Matrix ι ι ℂ} (hB : Bᵀ = -B) :
    (Sp A B)ᵀ = -((Sp A B).submatrix (Equiv.sumComm ι ι) (Equiv.sumComm ι ι)) := by
  have hBe : ∀ i j, B j i = -B i j := fun i j => by
    simpa using congrFun (congrFun hB i) j
  ext (i | i) (j | j)
  · simp [Sp]
  · simp [Sp, hBe j i]
  · simp [Sp, hBe i j]
  · simp [Sp]

/-- det(z - S) = det(-z - S): the characteristic polynomial is even. -/
lemma det_sym {A B : Matrix ι ι ℂ} (hB : Bᵀ = -B) (z : ℂ) :
    det (z • (1 : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ) - Sp A B)
      = det ((-z) • (1 : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ) - Sp A B) := by
  set σ := Equiv.sumComm ι ι
  have h1 : det (z • (1 : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ) - Sp A B)
      = det ((z • (1 : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ) + Sp A B).submatrix σ σ) := by
    rw [← det_transpose, transpose_sub, transpose_smul, transpose_one, transpose_eq hB,
      sub_neg_eq_add]
    congr 1
    ext k l
    rcases k with k | k <;> rcases l with l | l <;> simp only [Matrix.sub_apply, Matrix.smul_apply,
      Matrix.add_apply, Matrix.submatrix_apply, σ, Equiv.sumComm_apply, Sum.swap_inl, Sum.swap_inr,
      Matrix.one_apply, Sum.inl.injEq, Sum.inr.injEq, reduceCtorEq, ite_false, smul_eq_mul]
  rw [h1, det_submatrix_equiv_self]
  have h2 : z • (1 : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ) + Sp A B
      = -((-z) • (1 : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ) - Sp A B) := by
    rw [neg_sub, neg_smul, sub_neg_eq_add, add_comm]
  rw [h2, det_neg, Fintype.card_sum, ← two_mul, pow_mul]
  norm_num

lemma eval_charpoly (M : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ) (z : ℂ) :
    M.charpoly.eval z = det (z • (1 : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ) - M) := by
  rw [charpoly, ← coe_evalRingHom, RingHom.map_det]
  congr 1
  ext k l
  by_cases h : k = l
  · subst h; simp [charmatrix_apply]
  · simp [charmatrix_apply, h, one_apply_ne h]

/-- The eigenvalues of S, with multiplicity, are symmetric under λ ↦ -λ. -/
theorem eigenvalues_symm {A B : Matrix ι ι ℂ} (hA : A.IsHermitian) (hB : Bᵀ = -B) :
    Multiset.map (fun k => -(Sp_isHermitian (B := B) hA).eigenvalues k) Finset.univ.val
      = Multiset.map (Sp_isHermitian (B := B) hA).eigenvalues Finset.univ.val := by
  set hS := Sp_isHermitian (B := B) hA
  set lams := hS.eigenvalues
  -- the polynomial with roots -λ equals the characteristic polynomial
  have hq : (Multiset.map (fun a : ℂ => X - C a)
      (Multiset.map (fun k => -((lams k : ℝ) : ℂ)) Finset.univ.val)).prod = (Sp A B).charpoly := by
    apply Polynomial.funext
    intro z
    rw [eval_multiset_prod, Multiset.map_map, eval_charpoly, det_sym hB, ← eval_charpoly,
      hS.charpoly_eq, eval_prod]
    simp only [Function.comp_apply, eval_sub, eval_X, eval_C, Multiset.map_map]
    rw [Finset.prod_eq_multiset_prod]
    have : ∀ k, z - -((lams k : ℝ) : ℂ) = (-1) * (-z - ((lams k : ℝ) : ℂ)) := fun k => by ring
    simp only [this, Multiset.prod_map_mul, Multiset.map_const', Multiset.prod_replicate,
      Finset.card_val, Fintype.card_sum, ← two_mul, pow_mul]
    norm_num
    rfl
  have hr := congrArg Polynomial.roots hq
  rw [roots_multiset_prod_X_sub_C, hS.roots_charpoly_eq_eigenvalues] at hr
  have := congrArg (Multiset.map Complex.re) hr
  simp only [Multiset.map_map, Function.comp_def, Complex.neg_re, Complex.ofReal_re] at this
  exact this

/-- #negative eigenvalues = #positive eigenvalues. -/
theorem card_neg_eq_card_pos {A B : Matrix ι ι ℂ} (hA : A.IsHermitian) (hB : Bᵀ = -B) :
    (Finset.univ.filter fun k => (Sp_isHermitian (B := B) hA).eigenvalues k < 0).card
      = (Finset.univ.filter fun k => 0 < (Sp_isHermitian (B := B) hA).eigenvalues k).card := by
  set hS := Sp_isHermitian (B := B) hA
  have h := congrArg (fun s => Multiset.card (Multiset.filter (fun x : ℝ => x < 0) s))
    (eigenvalues_symm (B := B) hA hB)
  simp only [Multiset.filter_map, Multiset.card_map, Function.comp_def, neg_lt_zero] at h
  simpa [Finset.card, Finset.filter_val] using h.symm

lemma tri_count (e : ι ⊕ ι → ℝ) :
    (Finset.univ.filter fun k => e k < 0).card + (Finset.univ.filter fun k => e k = 0).card
      + (Finset.univ.filter fun k => 0 < e k).card = 2 * Fintype.card ι := by
  have h1 := Finset.card_filter_add_card_filter_not (s := (Finset.univ : Finset (ι ⊕ ι)))
    (fun k => e k < 0)
  have h2 := Finset.card_filter_add_card_filter_not
    (s := Finset.univ.filter fun k : ι ⊕ ι => ¬ e k < 0) (fun k => e k = 0)
  rw [Finset.filter_filter, Finset.filter_filter] at h2
  have hz : (Finset.univ.filter fun k : ι ⊕ ι => ¬ e k < 0 ∧ e k = 0)
      = Finset.univ.filter fun k => e k = 0 := by
    ext k; simp only [Finset.mem_filter, Finset.mem_univ, true_and]
    constructor
    · exact fun h => h.2
    · intro h; exact ⟨by rw [h]; exact lt_irrefl 0, h⟩
  have hp : (Finset.univ.filter fun k : ι ⊕ ι => ¬ e k < 0 ∧ ¬ e k = 0)
      = Finset.univ.filter fun k => 0 < e k := by
    ext k; simp only [Finset.mem_filter, Finset.mem_univ, true_and, not_lt]
    constructor
    · rintro ⟨h1, h2⟩; exact lt_of_le_of_ne h1 (Ne.symm h2)
    · intro h; exact ⟨h.le, h.ne'⟩
  rw [hz, hp] at h2
  rw [Finset.card_univ, Fintype.card_sum] at h1
  omega

/-- Filling every negative level and half the zero levels occupies exactly n levels. -/
theorem fill_count {A B : Matrix ι ι ℂ} (hA : A.IsHermitian) (hB : Bᵀ = -B) :
    Even (Finset.univ.filter fun k => (Sp_isHermitian (B := B) hA).eigenvalues k = 0).card ∧
    (Finset.univ.filter fun k => (Sp_isHermitian (B := B) hA).eigenvalues k < 0).card
      + (Finset.univ.filter fun k => (Sp_isHermitian (B := B) hA).eigenvalues k = 0).card / 2
      = Fintype.card ι := by
  have hnp := card_neg_eq_card_pos (B := B) hA hB
  have ht := tri_count (Sp_isHermitian (B := B) hA).eigenvalues
  refine ⟨⟨Fintype.card ι - (Finset.univ.filter fun k =>
    (Sp_isHermitian (B := B) hA).eigenvalues k < 0).card, by omega⟩, by omega⟩

end FNE.PaperIIPairing
