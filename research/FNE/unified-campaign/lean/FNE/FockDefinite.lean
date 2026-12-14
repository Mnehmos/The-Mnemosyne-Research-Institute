import FNE.FockInfinite
import Mathlib.LinearAlgebra.ExteriorAlgebra.Basis
/-!
# Fock space from scratch: the Fock form is definite (S078)

S015 built the Fock form `G` on `⋀E` (any complex inner-product space `E`, any dimension) and
proved it Hermitian and positive semidefinite. Here it is shown definite, so `⋀E` with `G` is a
genuine pre-Hilbert space.

* `G_bl` : for an orthonormal family `v` and strictly increasing index lists `l, m`, the ordered
  wedge products satisfy `G (v_l) (v_m) = if l = m then 1 else 0` (proved only from the CAR,
  `G(a†(f)x, y) = G(x, a(f)y)` and Hermiticity).
* `exists_preimage`, `Ls`, `map_basis` : each finitely generated piece is the image of `⋀W`
  (`W` finite dimensional), whose Mathlib basis maps to these ordered wedge products.
* `G_definite`, `G_nondegenerate` : `G x x = 0 → x = 0`; `fockCore` packages `G` as an
  `InnerProductSpace.Core ℂ (⋀E)`.
* `car_norm`, `cre_bound`, `ann_bound` : `‖a†(f)x‖² + ‖a(f)x‖² = ‖f‖²‖x‖²`, so creation and
  annihilation are bounded by `‖f‖` on the algebraic Fock space.

Not here: completion of `⋀E` to the Hilbert Fock space and extension of the operators to it.
-/

open scoped InnerProductSpace ComplexConjugate ComplexOrder

namespace FNE.FockDefinite

open FNE.FockInfinite

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

lemma vac_ι_mul (f : E) (x : V E) : vac (ExteriorAlgebra.ι ℂ f * x) = 0 := by
  simp [vac, ExteriorAlgebra.algebraMapInv]

lemma vac_one : vac (1 : V E) = 1 := by simp [vac]

lemma G_zero_right (x : V E) : G x 0 = 0 := by simp [G, vac]

lemma G_zero_left (y : V E) : G 0 y = 0 := by
  have h := G_smul_left (0 : ℂ) (0 : V E) y
  simpa using h

lemma G_one_left (y : V E) : G 1 y = vac y := by simp [G, Γ_one]

lemma G_sum_left {ι : Type*} (s : Finset ι) (f : ι → V E) (y : V E) :
    G (∑ i ∈ s, f i) y = ∑ i ∈ s, G (f i) y := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [G_zero_left]
  | insert a s ha ih => rw [Finset.sum_insert ha, Finset.sum_insert ha, G_add_left, ih]

lemma G_sum_right {ι : Type*} (s : Finset ι) (x : V E) (f : ι → V E) :
    G x (∑ i ∈ s, f i) = ∑ i ∈ s, G x (f i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [G_zero_right]
  | insert a s ha ih => rw [Finset.sum_insert ha, Finset.sum_insert ha, G_add_right, ih]

section Ortho

variable {ι : Type*} {v : ι → E}

/-- The ordered wedge product of the vectors `v i`, `i ∈ l`. -/
noncomputable def bl (v : ι → E) (l : List ι) : V E :=
  (l.map fun i => ExteriorAlgebra.ι ℂ (v i)).prod

@[simp] lemma bl_nil : bl v [] = 1 := rfl

lemma bl_cons (i : ι) (l : List ι) :
    bl v (i :: l) = ExteriorAlgebra.ι ℂ (v i) * bl v l := by
  simp [bl]

variable [LinearOrder ι] (hv : Orthonormal ℂ v)
include hv

omit [LinearOrder ι] in
lemma ann_bl_of_notMem {i : ι} : ∀ {l : List ι}, i ∉ l → ann (v i) (bl v l) = 0
  | [], _ => by simp [ann_one]
  | j :: l, h => by
    simp only [List.mem_cons, not_or] at h
    rw [bl_cons, ann_ι_mul, hv.inner_eq_zero h.1, ann_bl_of_notMem h.2]
    simp

lemma ann_bl_cons {i : ι} {l : List ι} (h : i ∉ l) :
    ann (v i) (bl v (i :: l)) = bl v l := by
  have h1 : ⟪v i, v i⟫_ℂ = 1 := by
    have := (orthonormal_iff_ite.mp hv) i i
    simpa using this
  rw [bl_cons, ann_ι_mul, h1, ann_bl_of_notMem hv h]
  simp

/-- Orthonormality of the ordered wedge products of an orthonormal family. -/
theorem G_bl : ∀ (l m : List ι), l.Pairwise (· < ·) → m.Pairwise (· < ·) →
    G (bl v l) (bl v m) = if l = m then 1 else 0
  | [], [], _, _ => by simp [G_one_left, vac_one]
  | [], j :: m, _, _ => by simp [G_one_left, bl_cons, vac_ι_mul]
  | i :: l, [], _, _ => by
    rw [bl_cons, show ExteriorAlgebra.ι ℂ (v i) * bl v l = cre (v i) (bl v l) from rfl, G_cre]
    simp [ann_one, G_zero_right]
  | i :: l, j :: m, hl, hm => by
    rw [List.pairwise_cons] at hl hm
    rcases lt_trichotomy i j with hij | rfl | hij
    · have hnot : i ∉ j :: m := by
        simp only [List.mem_cons, not_or]
        exact ⟨hij.ne, fun h => (lt_asymm hij (hm.1 i h))⟩
      rw [bl_cons (v := v) i, show ExteriorAlgebra.ι ℂ (v i) * bl v l = cre (v i) (bl v l) from rfl,
        G_cre, ann_bl_of_notMem hv hnot, G_zero_right]
      simp [hij.ne]
    · have hnot : i ∉ m := fun h => lt_irrefl _ (hm.1 i h)
      rw [bl_cons (v := v) i, show ExteriorAlgebra.ι ℂ (v i) * bl v l = cre (v i) (bl v l) from rfl,
        G_cre, ann_bl_cons hv hnot, G_bl l m hl.2 hm.2]
      simp
    · have hnot : j ∉ i :: l := by
        simp only [List.mem_cons, not_or]
        exact ⟨hij.ne, fun h => (lt_asymm hij (hl.1 j h))⟩
      rw [G_conj (bl v (j :: m)) (bl v (i :: l)), bl_cons (v := v) j,
        show ExteriorAlgebra.ι ℂ (v j) * bl v m = cre (v j) (bl v m) from rfl,
        G_cre, ann_bl_of_notMem hv hnot, G_zero_right]
      simp [hij.ne']

end Ortho

section Definite

variable (W : Submodule ℂ E)

lemma exists_preimage {x : V E} (hx : x ∈ MW W) :
    ∃ z : ExteriorAlgebra ℂ W, ExteriorAlgebra.map W.subtype z = x := by
  have hle : Algebra.adjoin ℂ (gens W) ≤ (ExteriorAlgebra.map (R := ℂ) W.subtype).range := by
    apply Algebra.adjoin_le
    rintro _ ⟨w, rfl⟩
    exact ⟨ExteriorAlgebra.ι ℂ w, by simp [ExteriorAlgebra.map_apply_ι]⟩
  obtain ⟨z, hz⟩ := hle (mem_MW.mp hx)
  exact ⟨z, hz⟩

/-- The increasing enumeration of a finite set of indices, as a list. -/
noncomputable def Ls {n : ℕ} (s : Finset (Fin n)) : List (Fin n) := List.ofFn (s.orderEmbOfFin rfl)

lemma Ls_pairwise {n : ℕ} (s : Finset (Fin n)) : (Ls s).Pairwise (· < ·) :=
  List.pairwise_ofFn.mpr fun _ _ h => (s.orderEmbOfFin rfl).strictMono h

lemma mem_Ls {n : ℕ} (s : Finset (Fin n)) (i : Fin n) : i ∈ Ls s ↔ i ∈ s := by
  rw [Ls, List.mem_ofFn', Finset.range_orderEmbOfFin]; simp

lemma Ls_inj {n : ℕ} (s t : Finset (Fin n)) : Ls s = Ls t ↔ s = t :=
  ⟨fun h => Finset.ext fun i => by rw [← mem_Ls, h, mem_Ls], fun h => h ▸ rfl⟩

lemma map_basis {n : ℕ} (e : OrthonormalBasis (Fin n) ℂ W) (s : Finset (Fin n)) :
    ExteriorAlgebra.map W.subtype (e.toBasis.ExteriorAlgebra s) = bl (fun i => (e i : E)) (Ls s) := by
  rw [ExteriorAlgebra.basis_apply_ofCard e.toBasis rfl]
  simp [ExteriorAlgebra.ιMulti_family, ExteriorAlgebra.ιMulti_apply,
    bl, Ls, List.map_ofFn, Set.powersetCard.ofFinEmbEquiv_symm_apply, map_list_prod,
    Function.comp_def, ExteriorAlgebra.map_apply_ι]

/-- **Definiteness of the Fock form**: `G x x = 0` forces `x = 0`. -/
theorem G_definite (x : V E) (h : G x x = 0) : x = 0 := by
  obtain ⟨W, hW, hx⟩ := exists_MW x
  obtain ⟨z, rfl⟩ := exists_preimage W hx
  let e := stdOrthonormalBasis ℂ W
  let B := e.toBasis.ExteriorAlgebra
  let c : Finset (Fin _) → ℂ := fun s => B.repr z s
  have hv : Orthonormal ℂ (fun i => (e i : E)) := e.orthonormal.comp_linearIsometry W.subtypeₗᵢ
  have hx' : ExteriorAlgebra.map W.subtype z = ∑ s, c s • bl (fun i => (e i : E)) (Ls s) := by
    conv_lhs => rw [← B.sum_repr z]
    simp only [map_sum, map_smul]
    exact Finset.sum_congr rfl fun s _ => by rw [map_basis]
  rw [hx', G_sum_left] at h
  simp_rw [G_smul_left, G_sum_right, G_smul_right, G_bl hv _ _ (Ls_pairwise _) (Ls_pairwise _),
    Ls_inj] at h
  simp only [mul_ite, mul_one, mul_zero, Finset.sum_ite_eq, Finset.mem_univ, ite_true] at h
  have h2 : ∀ s, c s = 0 := by
    have h3 : ((∑ s, Complex.normSq (c s) : ℝ) : ℂ) = 0 := by
      rw [← h]; push_cast
      refine Finset.sum_congr rfl fun s _ => ?_
      rw [mul_comm, Complex.mul_conj]
    have h4 : ∑ s, Complex.normSq (c s) = 0 := by exact_mod_cast h3
    rw [Finset.sum_eq_zero_iff_of_nonneg (fun s _ => Complex.normSq_nonneg _)] at h4
    exact fun s => Complex.normSq_eq_zero.mp (h4 s (Finset.mem_univ _))
  have hz : z = 0 := B.ext_elem fun s => by simpa using h2 s
  simp [hz]

/-- Nondegeneracy: a vector orthogonal to everything is zero. -/
theorem G_nondegenerate (x : V E) (h : ∀ y, G x y = 0) : x = 0 := G_definite x (h x)

/-- Creation is adjoint to annihilation on the right slot as well. -/
lemma G_cre_right (f : E) (x y : V E) : G x (cre f y) = G (ann f x) y := by
  rw [G_conj (cre f y) x, G_cre, ← G_conj y (ann f x)]

lemma ann_cre (f : E) (x : V E) : ann f (cre f x) = ⟪f, f⟫_ℂ • x - cre f (ann f x) :=
  ann_ι_mul f f x

/-- The CAR norm identity: `‖a†(f)x‖² + ‖a(f)x‖² = ‖f‖² ‖x‖²` in the Fock form. -/
theorem car_norm (f : E) (x : V E) :
    G (cre f x) (cre f x) + G (ann f x) (ann f x) = ⟪f, f⟫_ℂ * G x x := by
  rw [G_cre, ann_cre, sub_eq_add_neg, G_add_right, G_smul_right, ← neg_one_smul ℂ (cre f (ann f x)),
    G_smul_right, G_cre_right]
  ring

/-- Creation operators are bounded by `‖f‖` on the Fock space. -/
theorem cre_bound (f : E) (x : V E) : G (cre f x) (cre f x) ≤ ⟪f, f⟫_ℂ * G x x := by
  rw [← car_norm]
  exact le_add_of_nonneg_right (G_self_nonneg _)

/-- Annihilation operators are bounded by `‖f‖` on the Fock space. -/
theorem ann_bound (f : E) (x : V E) : G (ann f x) (ann f x) ≤ ⟪f, f⟫_ℂ * G x x := by
  rw [← car_norm]
  exact le_add_of_nonneg_left (G_self_nonneg _)

/-- The Fock form makes `⋀E` a genuine (pre-Hilbert) inner-product space. -/
@[instance_reducible]
noncomputable def fockCore : InnerProductSpace.Core ℂ (V E) where
  inner x y := G x y
  conj_inner_symm x y := by
    show conj (G y x) = G x y
    rw [G_conj x y, Complex.conj_conj]
  re_inner_nonneg x := (Complex.nonneg_iff.mp (G_self_nonneg x)).1
  add_left x y z := G_add_left x y z
  smul_left x y r := G_smul_left r x y
  definite x h := G_definite x h

end Definite

end FNE.FockDefinite
