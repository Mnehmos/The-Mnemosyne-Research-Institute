import Mathlib.Analysis.InnerProductSpace.Spectrum
import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.ProdL2
import Mathlib.Analysis.InnerProductSpace.Projection.FiniteDimensional
import FNE.PaperIVCrossing

/-
# Paper IV (draft 2.5), Proposition 6 on finite compressions, and the massive case of Theorem 3

Proposition 6 says the trace test of Theorem 3 at level L is equivalent to a decomposition
C_L = V E^{1/2} + K with V bounded and K Hilbert-Schmidt. On a finite-dimensional low space with a
symmetric energy H (the compression of E) this file proves both directions with explicit constants:

* `factor`: a map C with ‖C x‖ ≤ ‖T x‖ factors as C = W T with ‖W‖ ≤ 1 (quotient by ker T, then the
  orthogonal projection onto range T); the paper's "well-defined contraction".
* `rootPos`: the square root of the positive part of a symmetric operator, built in its eigenbasis;
  `form_le` (⟨f, T f⟩ ≤ ‖R f‖²), `hs_rootPos` (its Hilbert-Schmidt sum is the positive trace),
  `rootPos_symm`, `rootPos_sq` (it squares to T when T ≥ 0), `hs_indep` (Hilbert-Schmidt sums do not
  depend on the orthonormal basis).
* `prop6_decomp`: C = V H^{1/2} + K with ‖V‖ ≤ √c and Σ‖K b_j‖² ≤ tr[C†C - cH]_+ in every basis.
* `prop6_converse`: if C = V H^{1/2} + K with ‖V‖ ≤ a, then tr[C†C - 2a²H]_+ ≤ 2 Σ‖K b_j‖².
* `massive_trace`: if H ≥ m > 0 and ‖C‖ ≤ K, then tr[C†C - (K²/m)H]_+ = 0 (the paper's remark that
  for m > 0 the test reduces to a uniform norm bound).
The continuum statement (orthogonal exhaustion, extension by continuity, R → ∞) is not formalized.
-/

noncomputable section
namespace FNE.PaperIV.Prop6

variable {E F G : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [FiniteDimensional ℂ E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [FiniteDimensional ℂ F]
  [NormedAddCommGroup G] [InnerProductSpace ℂ G] [FiniteDimensional ℂ G]

local notation "⟪" x ", " y "⟫" => @inner ℂ _ _ x y

/-- Douglas-type factorization in finite dimension: a map dominated in norm by T factors through T
by a contraction. -/
theorem factor (T : E →ₗ[ℂ] G) (C : E →ₗ[ℂ] F) (h : ∀ x, ‖C x‖ ≤ ‖T x‖) :
    ∃ W : G →ₗ[ℂ] F, W ∘ₗ T = C ∧ ∀ y, ‖W y‖ ≤ ‖y‖ := by
  have hker : LinearMap.ker T ≤ LinearMap.ker C := by
    intro x hx
    rw [LinearMap.mem_ker] at hx ⊢
    have := h x
    rw [hx, norm_zero] at this
    exact norm_le_zero_iff.1 this
  set K := LinearMap.range T
  let W : G →ₗ[ℂ] F := (LinearMap.ker T).liftQ C hker ∘ₗ
    (LinearMap.quotKerEquivRange T).symm.toLinearMap ∘ₗ K.orthogonalProjectionOnto.toLinearMap
  have hW : ∀ x, (LinearMap.quotKerEquivRange T).symm ⟨T x, LinearMap.mem_range_self T x⟩
      = Submodule.Quotient.mk x := by
    intro x
    rw [LinearEquiv.symm_apply_eq]
    rfl
  refine ⟨W, ?_, ?_⟩
  · ext x
    simp only [W, LinearMap.coe_comp, Function.comp_apply, ContinuousLinearMap.coe_coe,
      LinearEquiv.coe_coe]
    rw [Submodule.orthogonalProjectionOnto_mem_subspace_eq_self
      (⟨T x, LinearMap.mem_range_self T x⟩ : K), hW, Submodule.liftQ_apply]
  · intro y
    obtain ⟨x, hx⟩ := (K.orthogonalProjectionOnto y).2
    have hP : K.orthogonalProjectionOnto y = ⟨T x, LinearMap.mem_range_self T x⟩ := Subtype.ext hx.symm
    have hWy : W y = C x := by
      simp only [W, LinearMap.coe_comp, Function.comp_apply, ContinuousLinearMap.coe_coe,
        LinearEquiv.coe_coe]
      rw [hP, hW, Submodule.liftQ_apply]
    rw [hWy]
    calc ‖C x‖ ≤ ‖T x‖ := h x
      _ = ‖K.orthogonalProjectionOnto y‖ := by rw [hP]; rfl
      _ ≤ ‖y‖ := Submodule.norm_orthogonalProjectionOnto_apply_le K y


open FNE.PaperIV.Crossing

/-- The square root of the positive part of a symmetric operator, in its eigenbasis:
R f = Σᵢ √(max λᵢ 0) ⟪bᵢ, f⟫ bᵢ. -/
def rootPos {T : E →ₗ[ℂ] E} (hT : T.IsSymmetric) {n : ℕ} (hn : Module.finrank ℂ E = n) :
    E →ₗ[ℂ] E where
  toFun f := ∑ i, (((√(max (hT.eigenvalues hn i) 0) : ℝ) : ℂ) * ⟪hT.eigenvectorBasis hn i, f⟫)
    • hT.eigenvectorBasis hn i
  map_add' x y := by
    simp only [inner_add_right, mul_add, add_smul, Finset.sum_add_distrib]
  map_smul' a x := by
    simp only [inner_smul_right, Finset.smul_sum, smul_smul, RingHom.id_apply]
    refine Finset.sum_congr rfl fun i _ => ?_
    ring_nf

section Root

variable {T : E →ₗ[ℂ] E} (hT : T.IsSymmetric) {n : ℕ} (hn : Module.finrank ℂ E = n)

lemma inner_rootPos (j : Fin n) (f : E) :
    ⟪hT.eigenvectorBasis hn j, rootPos hT hn f⟫
      = ((√(max (hT.eigenvalues hn j) 0) : ℝ) : ℂ) * ⟪hT.eigenvectorBasis hn j, f⟫ := by
  simp only [rootPos, LinearMap.coe_mk, AddHom.coe_mk, inner_sum, inner_smul_right,
    orthonormal_iff_ite.1 (hT.eigenvectorBasis hn).orthonormal]
  simp

lemma rootPos_basis (j : Fin n) :
    rootPos hT hn (hT.eigenvectorBasis hn j)
      = ((√(max (hT.eigenvalues hn j) 0) : ℝ) : ℂ) • hT.eigenvectorBasis hn j := by
  simp only [rootPos, LinearMap.coe_mk, AddHom.coe_mk,
    orthonormal_iff_ite.1 (hT.eigenvectorBasis hn).orthonormal]
  simp [mul_ite]

lemma norm_rootPos_sq (f : E) :
    ‖rootPos hT hn f‖ ^ 2 = ∑ i, max (hT.eigenvalues hn i) 0 * ‖⟪hT.eigenvectorBasis hn i, f⟫‖ ^ 2 := by
  rw [← (hT.eigenvectorBasis hn).sum_sq_norm_inner_right]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [inner_rootPos, norm_mul, mul_pow, Complex.norm_real, Real.norm_eq_abs,
    abs_of_nonneg (Real.sqrt_nonneg _), Real.sq_sqrt (le_max_right _ _)]

lemma form_eq (f : E) :
    (⟪f, T f⟫).re = ∑ i, hT.eigenvalues hn i * ‖⟪hT.eigenvectorBasis hn i, f⟫‖ ^ 2 := by
  set b := hT.eigenvectorBasis hn
  set lam := hT.eigenvalues hn
  have hf : f = ∑ i, ⟪b i, f⟫ • b i := (b.sum_repr' f).symm
  have hTf : T f = ∑ i, (⟪b i, f⟫ * lam i) • b i := by
    conv_lhs => rw [hf]
    rw [map_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [map_smul, hT.apply_eigenvectorBasis, smul_smul]
    rfl
  rw [hTf, inner_sum, Complex.re_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [inner_smul_right, ← inner_conj_symm f (b i)]
  rw [show ⟪b i, f⟫ * (lam i : ℂ) * (starRingEnd ℂ) ⟪b i, f⟫
      = (lam i : ℂ) * (⟪b i, f⟫ * (starRingEnd ℂ) ⟪b i, f⟫) by ring, Complex.mul_conj,
    Complex.normSq_eq_norm_sq]
  norm_cast

/-- The form of T is dominated by the squared norm of the root of its positive part. -/
lemma form_le (f : E) : (⟪f, T f⟫).re ≤ ‖rootPos hT hn f‖ ^ 2 := by
  rw [form_eq hT hn, norm_rootPos_sq]
  exact Finset.sum_le_sum fun i _ =>
    mul_le_mul_of_nonneg_right (le_max_left _ _) (by positivity)

lemma hs_rootPos : ∑ j, ‖rootPos hT hn (hT.eigenvectorBasis hn j)‖ ^ 2
    = ∑ j, max (hT.eigenvalues hn j) 0 := by
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [rootPos_basis, norm_smul, (hT.eigenvectorBasis hn).orthonormal.1 j, mul_one,
    Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (Real.sqrt_nonneg _),
    Real.sq_sqrt (le_max_right _ _)]

lemma rootPos_symm : (rootPos hT hn).IsSymmetric := by
  intro x y
  set b := hT.eigenvectorBasis hn
  rw [← b.sum_inner_mul_inner, ← b.sum_inner_mul_inner x (rootPos hT hn y)]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [inner_rootPos, ← inner_conj_symm (rootPos hT hn x), inner_rootPos, map_mul,
    Complex.conj_ofReal, inner_conj_symm]
  ring

/-- For a symmetric operator with nonnegative form, the root squares back to it. -/
lemma rootPos_sq (hpos : ∀ f, 0 ≤ (⟪f, T f⟫).re) : rootPos hT hn ∘ₗ rootPos hT hn = T := by
  set b := hT.eigenvectorBasis hn
  set lam := hT.eigenvalues hn
  have hl : ∀ i, 0 ≤ lam i := by
    intro i
    have h := hpos (b i)
    rw [hT.apply_eigenvectorBasis, inner_smul_right,
      orthonormal_iff_ite.1 (hT.eigenvectorBasis hn).orthonormal] at h
    simpa using h
  apply b.toBasis.ext
  intro j
  simp only [OrthonormalBasis.coe_toBasis, LinearMap.coe_comp, Function.comp_apply]
  rw [rootPos_basis, map_smul, rootPos_basis, smul_smul, hT.apply_eigenvectorBasis]
  congr 1
  rw [← Complex.ofReal_mul, Real.mul_self_sqrt (le_max_right _ _), max_eq_left (hl j)]
  rfl

end Root

/-- Hilbert-Schmidt sums do not depend on the orthonormal basis. -/
lemma hs_indep (A : E →ₗ[ℂ] G) {n : ℕ} (b b' : OrthonormalBasis (Fin n) ℂ E) :
    ∑ j, ‖A (b j)‖ ^ 2 = ∑ j, ‖A (b' j)‖ ^ 2 := by
  set g := stdOrthonormalBasis ℂ G
  have key : ∀ b0 : OrthonormalBasis (Fin n) ℂ E,
      ∑ j, ‖A (b0 j)‖ ^ 2 = ∑ k, ‖LinearMap.adjoint A (g k)‖ ^ 2 := by
    intro b0
    simp_rw [← g.sum_sq_norm_inner_right (A _), ← LinearMap.adjoint_inner_left]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun k _ => ?_
    exact b0.sum_sq_norm_inner_left _
  rw [key b, key b']


lemma norm_toLp_sq (p : E × E) :
    ‖(WithLp.linearEquiv 2 ℂ (E × E)).symm p‖ ^ 2 = ‖p.1‖ ^ 2 + ‖p.2‖ ^ 2 := by
  rw [WithLp.prod_norm_sq_eq_of_L2]
  rfl

/-- **Paper IV Proposition 6, the trace test gives the decomposition (finite dimension).** For a
symmetric one-particle energy H, S = `rootPos` of H (equal to H^{1/2} when H ≥ 0, `rootPos_sq`),
any crossing map C and any c ≥ 0,
C = V S + K with ‖V‖ ≤ √c and the Hilbert-Schmidt sum of K, in every orthonormal basis, at most the
positive trace of C†C - cH. -/
theorem prop6_decomp (C : E →ₗ[ℂ] F) {H : E →ₗ[ℂ] E} (hH : H.IsSymmetric) {c : ℝ} (hc : 0 ≤ c)
    {n : ℕ} (hn : Module.finrank ℂ E = n) :
    ∃ V K : E →ₗ[ℂ] F, C = V ∘ₗ rootPos hH hn + K ∧ (∀ x, ‖V x‖ ≤ √c * ‖x‖) ∧
      ∀ b : OrthonormalBasis (Fin n) ℂ E,
        ∑ j, ‖K (b j)‖ ^ 2 ≤ ∑ i, max ((Mop_symm C hH c).eigenvalues hn i) 0 := by
  set S := rootPos hH hn
  set hM := Mop_symm C hH c
  set R := rootPos hM hn
  set T : E →ₗ[ℂ] WithLp 2 (E × E) := (WithLp.linearEquiv 2 ℂ (E × E)).symm.toLinearMap ∘ₗ ((((√c : ℝ) : ℂ) • S).prod R) with hTd
  have hTn : ∀ x, ‖T x‖ ^ 2 = c * ‖S x‖ ^ 2 + ‖R x‖ ^ 2 := by
    intro x
    rw [hTd, LinearMap.comp_apply, LinearEquiv.coe_toLinearMap, norm_toLp_sq]
    show ‖(((√c : ℝ) : ℂ) • S) x‖ ^ 2 + ‖R x‖ ^ 2 = _
    simp only [LinearMap.smul_apply, norm_smul, Complex.norm_real,
      Real.norm_eq_abs, abs_of_nonneg (Real.sqrt_nonneg c), mul_pow, Real.sq_sqrt hc]
  have hCT : ∀ x, ‖C x‖ ≤ ‖T x‖ := by
    intro x
    have h1 := form_le hM hn x
    rw [re_inner_Mop] at h1
    have h2 := form_le hH hn x
    have h3 := mul_le_mul_of_nonneg_left h2 hc
    have h4 : ‖C x‖ ^ 2 ≤ ‖T x‖ ^ 2 := by rw [hTn]; unfold cost at h1; linarith
    exact (pow_le_pow_iff_left₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).1 h4
  obtain ⟨W, hWT, hW⟩ := factor T C hCT
  refine ⟨W ∘ₗ (WithLp.linearEquiv 2 ℂ (E × E)).symm.toLinearMap ∘ₗ (((√c : ℝ) : ℂ) • LinearMap.inl ℂ E E),
    W ∘ₗ (WithLp.linearEquiv 2 ℂ (E × E)).symm.toLinearMap ∘ₗ LinearMap.inr ℂ E E ∘ₗ R, ?_, ?_, ?_⟩
  · rw [← hWT]
    ext x
    simp only [hTd, LinearMap.comp_apply, LinearMap.add_apply, LinearMap.smul_apply,
      LinearMap.prod_apply, LinearMap.inl_apply, LinearMap.inr_apply, ← map_add]
    congr 2
    ext <;> simp
  · intro x
    refine (hW _).trans (le_of_eq ?_)
    rw [LinearMap.comp_apply, LinearEquiv.coe_toLinearMap]
    have h : ‖(WithLp.linearEquiv 2 ℂ (E × E)).symm ((((√c : ℝ) : ℂ) • LinearMap.inl ℂ E E) x)‖ ^ 2
        = (√c * ‖x‖) ^ 2 := by
      rw [norm_toLp_sq]
      simp [norm_smul, mul_pow, abs_of_nonneg (Real.sqrt_nonneg c)]
    exact (pow_left_inj₀ (norm_nonneg _) (by positivity) two_ne_zero).1 h
  · intro b
    calc ∑ j, ‖(W ∘ₗ (WithLp.linearEquiv 2 ℂ (E × E)).symm.toLinearMap ∘ₗ LinearMap.inr ℂ E E ∘ₗ R) (b j)‖ ^ 2
        ≤ ∑ j, ‖R (b j)‖ ^ 2 := by
          refine Finset.sum_le_sum fun j _ => ?_
          refine pow_le_pow_left₀ (norm_nonneg _) ((hW _).trans (le_of_eq ?_)) 2
          rw [LinearMap.comp_apply, LinearEquiv.coe_toLinearMap]
          have h : ‖(WithLp.linearEquiv 2 ℂ (E × E)).symm ((LinearMap.inr ℂ E E ∘ₗ R) (b j))‖ ^ 2
              = ‖R (b j)‖ ^ 2 := by
            rw [norm_toLp_sq]; simp
          exact (pow_left_inj₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).1 h
      _ = ∑ j, ‖R (hM.eigenvectorBasis hn j)‖ ^ 2 := hs_indep R b _
      _ = _ := hs_rootPos hM hn


lemma eig_Mop (C : E →ₗ[ℂ] F) {H : E →ₗ[ℂ] E} (hH : H.IsSymmetric) (c : ℝ) {n : ℕ}
    (hn : Module.finrank ℂ E = n) (i : Fin n) :
    (Mop_symm C hH c).eigenvalues hn i
      = ‖C ((Mop_symm C hH c).eigenvectorBasis hn i)‖ ^ 2
        - c * cost H ((Mop_symm C hH c).eigenvectorBasis hn i) := by
  rw [← re_inner_Mop, (Mop_symm C hH c).apply_eigenvectorBasis, inner_smul_right,
    orthonormal_iff_ite.1 ((Mop_symm C hH c).eigenvectorBasis hn).orthonormal]
  simp

/-- **Paper IV Proposition 6, the decomposition gives the trace test (finite dimension).** If
C = V H^{1/2} + K with ‖V‖ ≤ a, then the positive trace of C†C - 2a²H is at most twice the
Hilbert-Schmidt sum of K. -/
theorem prop6_converse (C V K : E →ₗ[ℂ] F) {H : E →ₗ[ℂ] E} (hH : H.IsSymmetric)
    (hpos : ∀ f, 0 ≤ cost H f) {n : ℕ} (hn : Module.finrank ℂ E = n) {a : ℝ}
    (hC : C = V ∘ₗ rootPos hH hn + K) (hV : ∀ x, ‖V x‖ ≤ a * ‖x‖)
    (b : OrthonormalBasis (Fin n) ℂ E) :
    ∑ i, max ((Mop_symm C hH (2 * a ^ 2)).eigenvalues hn i) 0 ≤ 2 * ∑ j, ‖K (b j)‖ ^ 2 := by
  set S := rootPos hH hn
  have hS : ∀ x, ‖S x‖ ^ 2 = cost H x := by
    intro x
    have h : ⟪H x, x⟫ = ⟪S x, S x⟫ := by
      have h0 := rootPos_symm hH hn (S x) x
      rw [← LinearMap.comp_apply S S, rootPos_sq hH hn hpos] at h0
      exact h0
    have h' : (⟪x, H x⟫).re = (⟪S x, S x⟫).re := by
      rw [← h, ← inner_conj_symm, Complex.conj_re]
    unfold cost
    rw [h', inner_self_eq_norm_sq_to_K]
    norm_cast
  have hCx : ∀ x, ‖C x‖ ^ 2 ≤ 2 * a ^ 2 * cost H x + 2 * ‖K x‖ ^ 2 := by
    intro x
    have h1 : ‖C x‖ ≤ ‖V (S x)‖ + ‖K x‖ := by
      rw [hC]; exact norm_add_le _ _
    have h2 : ‖V (S x)‖ ^ 2 ≤ a ^ 2 * ‖S x‖ ^ 2 := by
      have := pow_le_pow_left₀ (norm_nonneg _) (hV (S x)) 2
      rwa [mul_pow] at this
    have h3 := pow_le_pow_left₀ (norm_nonneg _) h1 2
    rw [hS] at h2
    nlinarith [sq_nonneg (‖V (S x)‖ - ‖K x‖)]
  set b' := (Mop_symm C hH (2 * a ^ 2)).eigenvectorBasis hn
  calc ∑ i, max ((Mop_symm C hH (2 * a ^ 2)).eigenvalues hn i) 0
      ≤ ∑ i, 2 * ‖K (b' i)‖ ^ 2 := by
        refine Finset.sum_le_sum fun i _ => max_le ?_ (by positivity)
        rw [eig_Mop C hH]
        linarith [hCx (b' i)]
    _ = 2 * ∑ j, ‖K (b j)‖ ^ 2 := by rw [← Finset.mul_sum, hs_indep K b' b]

/-- **Paper IV Theorem 3, the massive case.** If H ≥ m > 0 and ‖C‖ ≤ K, the trace test holds with
c = K²/m and positive trace 0: a uniform norm bound is absorbed into c H. -/
theorem massive_trace (C : E →ₗ[ℂ] F) {H : E →ₗ[ℂ] E} (hH : H.IsSymmetric) {m K : ℝ} (hm : 0 < m)
    (hmass : ∀ f, m * ‖f‖ ^ 2 ≤ cost H f) (hK : ∀ f, ‖C f‖ ≤ K * ‖f‖) {n : ℕ}
    (hn : Module.finrank ℂ E = n) :
    ∑ i, max ((Mop_symm C hH (K ^ 2 / m)).eigenvalues hn i) 0 = 0 := by
  refine Finset.sum_eq_zero fun i _ => max_eq_right ?_
  rw [eig_Mop C hH]
  set b := (Mop_symm C hH (K ^ 2 / m)).eigenvectorBasis hn
  have hb : ‖b i‖ = 1 := b.orthonormal.1 i
  have h1 := hK (b i)
  rw [hb, mul_one] at h1
  have h2 := pow_le_pow_left₀ (norm_nonneg _) h1 2
  have h3 := hmass (b i)
  rw [hb, one_pow, mul_one] at h3
  have h4 : K ^ 2 / m * m ≤ K ^ 2 / m * cost H (b i) :=
    mul_le_mul_of_nonneg_left h3 (by positivity)
  rw [div_mul_cancel₀ _ hm.ne'] at h4
  linarith

end FNE.PaperIV.Prop6
