/-
# Fock space over any complex inner-product space

V = ⋀E (Mathlib's exterior algebra, the algebraic antisymmetric Fock space). Creation a†(f) = left
multiplication by ι f; annihilation a(f) = contraction with ⟪f, ·⟫. The Fock inner product is
G(x, y) = scalar part of Γ(x) y, where Γ is the conjugate-linear antihomomorphism ⋀E → End V with
Γ(ι f) = a(f). Positivity of G is proved by comparing, on each finitely generated piece, with the
Jordan-Wigner Fock space of FNE/Fock.lean.
-/
import Mathlib.LinearAlgebra.ExteriorAlgebra.Basic
import Mathlib.LinearAlgebra.CliffordAlgebra.Contraction
import FNE.FockField
import Mathlib.Analysis.InnerProductSpace.Projection.FiniteDimensional
import Mathlib.RingTheory.Adjoin.Basic

open scoped InnerProductSpace ComplexConjugate ComplexOrder

noncomputable section

universe u

set_option linter.unusedSectionVars false

namespace FNE.FockInfinite

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

/-- The algebraic Fock space. -/
abbrev V (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℂ E] := ExteriorAlgebra ℂ E

/-- ⟪f, ·⟫ as a dual vector. -/
def dual (f : E) : Module.Dual ℂ E := innerₛₗ ℂ f

/-- Annihilation operator a(f) = contraction with ⟪f, ·⟫. -/
def ann (f : E) : V E →ₗ[ℂ] V E := CliffordAlgebra.contractLeft (dual f)

/-- Creation operator a†(f) = left multiplication by ι f. -/
def cre (f : E) : V E →ₗ[ℂ] V E := LinearMap.mulLeft ℂ (ExteriorAlgebra.ι ℂ f)

lemma ann_ι_mul (f g : E) (x : V E) :
    ann f (ExteriorAlgebra.ι ℂ g * x) = ⟪f, g⟫_ℂ • x - ExteriorAlgebra.ι ℂ g * ann f x := by
  simp [ann, dual, CliffordAlgebra.contractLeft_ι_mul]

lemma ann_one (f : E) : ann f (1 : V E) = 0 := CliffordAlgebra.contractLeft_one _ _

lemma ann_algebraMap (f : E) (r : ℂ) : ann f (algebraMap ℂ (V E) r) = 0 :=
  CliffordAlgebra.contractLeft_algebraMap _ _ _

lemma ann_smul (c : ℂ) (f : E) : ann (c • f) = conj c • ann f := by
  simp [ann, dual, map_smulₛₗ]

lemma ann_add (f g : E) : ann (f + g) = ann f + ann g := by
  simp [ann, dual]

lemma ann_ann (f : E) (x : V E) : ann f (ann f x) = 0 :=
  CliffordAlgebra.contractLeft_contractLeft _ _

lemma ann_comm (f g : E) (x : V E) : ann f (ann g x) = -ann g (ann f x) :=
  CliffordAlgebra.contractLeft_comm _ _ _

lemma car_mixed_op (f g : E) (x : V E) :
    ann f (cre g x) + cre g (ann f x) = ⟪f, g⟫_ℂ • x := by
  simp [cre, ann_ι_mul]

lemma car_cre (f g : E) (x : V E) : cre f (cre g x) + cre g (cre f x) = 0 := by
  simp only [cre, LinearMap.mulLeft_apply, ← mul_assoc, ← add_mul,
    ExteriorAlgebra.ι_add_mul_swap, zero_mul]

/-! ## The conjugate-opposite endomorphism algebra and Γ -/

/-- (End V)ᵐᵒᵖ with the conjugated ℂ-algebra structure. -/
def CEnd (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℂ E] := (Module.End ℂ (V E))ᵐᵒᵖ

instance : Ring (CEnd E) := inferInstanceAs (Ring (Module.End ℂ (V E))ᵐᵒᵖ)

def toC (T : Module.End ℂ (V E)) : CEnd E := MulOpposite.op T
def ofC (x : CEnd E) : Module.End ℂ (V E) := MulOpposite.unop x

@[simp] lemma ofC_toC (T : Module.End ℂ (V E)) : ofC (toC T) = T := rfl
@[simp] lemma toC_ofC (x : CEnd E) : toC (ofC x) = x := rfl
lemma ofC_mul (x y : CEnd E) : ofC (x * y) = ofC y * ofC x := rfl
lemma ofC_one : ofC (1 : CEnd E) = 1 := rfl
lemma ofC_add (x y : CEnd E) : ofC (x + y) = ofC x + ofC y := rfl
lemma ofC_injective : Function.Injective (ofC : CEnd E → _) := MulOpposite.unop_injective

def cmap : ℂ →+* CEnd E :=
  (algebraMap ℂ (Module.End ℂ (V E))ᵐᵒᵖ).comp (starRingEnd ℂ)

lemma ofC_cmap (c : ℂ) : ofC (cmap c : CEnd E) = conj c • (1 : Module.End ℂ (V E)) := by
  show MulOpposite.unop (algebraMap ℂ (Module.End ℂ (V E))ᵐᵒᵖ (conj c)) = _
  rw [MulOpposite.algebraMap_apply, MulOpposite.unop_op, Algebra.algebraMap_eq_smul_one]

instance : Algebra ℂ (CEnd E) :=
  RingHom.toAlgebra' cmap fun c x => by
    apply ofC_injective
    rw [ofC_mul, ofC_mul, ofC_cmap, smul_mul_assoc, mul_smul_comm, one_mul, mul_one]

lemma ofC_smul (c : ℂ) (x : CEnd E) : ofC (c • x) = conj c • ofC x := by
  rw [Algebra.smul_def, ofC_mul]
  show ofC x * ofC (cmap c) = _
  rw [ofC_cmap, mul_smul_comm, mul_one]

/-- f ↦ a(f), linear into the conjugate-opposite algebra. -/
def annOp : E →ₗ[ℂ] CEnd E where
  toFun f := toC (ann f)
  map_add' f g := by rw [ann_add]; rfl
  map_smul' c f := by
    apply ofC_injective
    rw [RingHom.id_apply, ofC_smul, ofC_toC, ofC_toC, ann_smul]

/-- Γ : ⋀E → End V, conjugate-linear, antimultiplicative, Γ(ι f) = a(f). -/
def Γa : V E →ₐ[ℂ] CEnd E :=
  ExteriorAlgebra.lift ℂ ⟨annOp, fun f => by
    apply ofC_injective
    ext x
    show ofC (annOp f) (ofC (annOp f) x) = 0
    exact ann_ann f x⟩

def Γ (x : V E) : Module.End ℂ (V E) := ofC (Γa x)

lemma Γ_ι (f : E) : Γ (ExteriorAlgebra.ι ℂ f) = ann f := by
  simp [Γ, Γa, ExteriorAlgebra.lift_ι_apply, annOp]

lemma Γ_mul (x y : V E) : Γ (x * y) = Γ y * Γ x := by
  simp [Γ, map_mul, ofC_mul]

lemma Γ_one : Γ (1 : V E) = 1 := by simp [Γ, map_one, ofC_one]

lemma Γ_add (x y : V E) : Γ (x + y) = Γ x + Γ y := by simp [Γ, map_add, ofC_add]

lemma Γ_smul (c : ℂ) (x : V E) : Γ (c • x) = conj c • Γ x := by
  simp [Γ, map_smul, ofC_smul]

lemma Γ_algebraMap (r : ℂ) : Γ (algebraMap ℂ (V E) r) = conj r • 1 := by
  rw [Algebra.algebraMap_eq_smul_one, Γ_smul, Γ_one]

/-! ## The Fock form -/

/-- Vacuum component of a Fock vector. -/
def vac (x : V E) : ℂ := ExteriorAlgebra.algebraMapInv x

/-- G(x, y) = ⟨Ω, Γ(x) y⟩. -/
def G (x y : V E) : ℂ := vac (Γ x y)

lemma G_add_left (x x' y : V E) : G (x + x') y = G x y + G x' y := by
  simp [G, vac, Γ_add]
lemma G_add_right (x y y' : V E) : G x (y + y') = G x y + G x y' := by
  simp [G, vac]
lemma G_smul_left (c : ℂ) (x y : V E) : G (c • x) y = conj c * G x y := by
  simp [G, vac, Γ_smul]
lemma G_smul_right (c : ℂ) (x y : V E) : G x (c • y) = c * G x y := by
  simp [G, vac]

/-- **Creation and annihilation are adjoint** for the Fock form. -/
lemma G_cre (f : E) (x y : V E) : G (cre f x) y = G x (ann f y) := by
  simp [G, cre, Γ_mul, Γ_ι]

/-! ## Comparison with the Jordan-Wigner Fock space on a finite-dimensional W ⊆ E -/

section compare

open FNE.CAR FNE.ContinuumCAR Matrix

variable (W : Submodule ℂ E) [FiniteDimensional ℂ W]
variable {X : Type} [Fintype X] [DecidableEq X]
variable (S : CARSystem (Fin (Module.finrank ℂ W)) (Matrix X X ℂ)) (x₀ : X)

/-- Vectors built from W: span of products ι w₁ ⋯ ι w_k, w_i ∈ W. -/
def gens : Set (V E) := Set.range fun w : W => ExteriorAlgebra.ι ℂ (w : E)

def MW : Submodule ℂ (V E) := Submodule.span ℂ (Submonoid.closure (gens W) : Set (V E))

/-- Orthogonal projection onto W. -/
def P : E →ₗ[ℂ] W := W.orthogonalProjectionOnto.toLinearMap

lemma inner_P (f : E) (w : W) : ⟪P W f, w⟫_ℂ = ⟪f, (w : E)⟫_ℂ := by
  rw [Submodule.coe_inner, P, ContinuousLinearMap.coe_coe, Submodule.coe_orthogonalProjectionOnto_apply]
  have h := W.starProjection_inner_eq_zero f w w.2
  rw [inner_sub_left, sub_eq_zero] at h
  exact h.symm

lemma P_self (w : W) : P W (w : E) = w := W.orthogonalProjectionOnto_mem_subspace_eq_self w

/-- The finite CAR field on W. -/
def FW : CARField W (Matrix X X ℂ) := FNE.FockField.field (stdOrthonormalBasis ℂ W) S

/-- Creation on the finite Fock space, a†_W(P f). -/
def crW : E →ₗ[ℂ] Matrix X X ℂ := (FW W S).ad ∘ₗ P W

lemma crW_sq (f : E) : crW W S f * crW W S f = 0 := by
  have h := (FW W S).car_cc (P W f) (P W f)
  have : (2 : ℂ) • (crW W S f * crW W S f) = 0 := by
    rw [two_smul]; simpa [crW] using h
  exact (smul_eq_zero.1 this).resolve_left two_ne_zero

/-- ρ : ⋀E → matrices, ι f ↦ a†_W(P f). -/
def ρ : V E →ₐ[ℂ] Matrix X X ℂ := ExteriorAlgebra.lift ℂ ⟨crW W S, crW_sq W S⟩

lemma ρ_ι (f : E) : ρ W S (ExteriorAlgebra.ι ℂ f) = crW W S f := by
  simp [ρ, ExteriorAlgebra.lift_ι_apply]

/-- Vacuum vector of the finite Fock space. -/
def Ω : X → ℂ := Pi.single x₀ 1

/-- θ(x) = ρ(x) Ω. -/
def θ (x : V E) : X → ℂ := ρ W S x *ᵥ Ω x₀

omit [FiniteDimensional ℂ W] in
lemma gen_mem {w : W} : ExteriorAlgebra.ι ℂ (w : E) ∈ Submonoid.closure (gens W) :=
  Submonoid.subset_closure ⟨w, rfl⟩

variable {x₀}
variable (hS : ∀ i U, S.c i U x₀ = 0)
include hS

lemma ann_vac (f : E) : star (crW W S f) *ᵥ Ω x₀ = 0 := by
  show star ((FW W S).ad (P W f)) *ᵥ Ω x₀ = 0
  rw [FW, FNE.FockField.field]
  simp only
  rw [FNE.FockField.star_adMap, Matrix.sum_mulVec]
  refine Finset.sum_eq_zero fun i _ => ?_
  rw [Matrix.smul_mulVec]
  have : S.c i *ᵥ Ω x₀ = 0 := by
    funext U; simp [Ω, Matrix.mulVec_single, hS]
  rw [this, smul_zero]

omit hS in
lemma car_W (f g : E) :
    star (crW W S f) * crW W S g + crW W S g * star (crW W S f) = ⟪P W f, P W g⟫_ℂ • 1 :=
  (FW W S).car_mixed (P W f) (P W g)

omit hS in
/-- Annihilators preserve M_W. -/
lemma ann_MW (f : E) {y : V E} (hy : y ∈ MW W) : ann f y ∈ MW W := by
  induction hy using Submodule.span_induction with
  | mem y hy =>
    induction hy using Submonoid.closure_induction_left with
    | one => rw [ann_one]; exact zero_mem _
    | mul_left x hx y hy ih =>
      obtain ⟨w, rfl⟩ := hx
      rw [ann_ι_mul]
      refine sub_mem (Submodule.smul_mem _ _ (Submodule.subset_span hy)) ?_
      refine Submodule.span_induction (p := fun z _ => ExteriorAlgebra.ι ℂ (w : E) * z ∈ MW W)
        (fun z hz => Submodule.subset_span (mul_mem (gen_mem W) hz)) (by simp)
        (fun a b _ _ ha hb => by rw [mul_add]; exact add_mem ha hb)
        (fun c a _ ha => by rw [mul_smul_comm]; exact Submodule.smul_mem _ _ ha) ih
  | zero => simp
  | add a b _ _ ha hb => rw [map_add]; exact add_mem ha hb
  | smul c a _ ha => rw [map_smul]; exact Submodule.smul_mem _ _ ha

/-- **Intertwining**: on M_W, θ(a(f) y) = a_W(P f) θ(y). -/
lemma θ_ann (f : E) {y : V E} (hy : y ∈ MW W) :
    θ W S x₀ (ann f y) = star (crW W S f) *ᵥ θ W S x₀ y := by
  induction hy using Submodule.span_induction with
  | mem y hy =>
    induction hy using Submonoid.closure_induction_left with
    | one => rw [ann_one]; simp [θ, ann_vac W S hS]
    | mul_left x hx y hy ih =>
      obtain ⟨w, rfl⟩ := hx
      have h := car_W W S f w
      rw [P_self, inner_P] at h
      have e1 : θ W S x₀ (ann f (ExteriorAlgebra.ι ℂ (w : E) * y))
          = (⟪f, (w : E)⟫_ℂ • 1 - crW W S w * star (crW W S f)) *ᵥ θ W S x₀ y := by
        rw [ann_ι_mul]
        simp only [θ, map_sub, map_smul, map_mul, ρ_ι] at ih ⊢
        rw [Matrix.sub_mulVec, Matrix.sub_mulVec, ← Matrix.mulVec_mulVec, ih, Matrix.mulVec_mulVec,
          Matrix.smul_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec]
      have e2 : θ W S x₀ (ExteriorAlgebra.ι ℂ (w : E) * y) = crW W S w *ᵥ θ W S x₀ y := by
        simp only [θ, map_mul, ρ_ι, Matrix.mulVec_mulVec]
      rw [e1, e2, Matrix.mulVec_mulVec, ← h]
      congr 1; abel
  | zero => simp [θ]
  | add a b _ _ ha hb => simp only [θ, map_add, Matrix.add_mulVec, Matrix.mulVec_add] at ha hb ⊢; rw [ha, hb]
  | smul c a _ ha =>
    simp only [θ, map_smul, Matrix.smul_mulVec, Matrix.mulVec_smul] at ha ⊢; rw [ha]

omit hS in
lemma θ_add (a b : V E) : θ W S x₀ (a + b) = θ W S x₀ a + θ W S x₀ b := by
  simp [θ, map_add, Matrix.add_mulVec]

omit hS in
lemma θ_smul (c : ℂ) (a : V E) : θ W S x₀ (c • a) = c • θ W S x₀ a := by
  simp [θ, map_smul, Matrix.smul_mulVec]

omit hS in
/-- Γ(x) preserves M_W. -/
lemma Γ_MW (x : V E) {y : V E} (hy : y ∈ MW W) : Γ x y ∈ MW W := by
  induction x using ExteriorAlgebra.induction generalizing y with
  | algebraMap r =>
    rw [Γ_algebraMap, LinearMap.smul_apply, Module.End.one_apply]; exact Submodule.smul_mem _ _ hy
  | ι f => rw [Γ_ι]; exact ann_MW W f hy
  | mul a b ha hb => rw [Γ_mul, Module.End.mul_apply]; exact hb (ha hy)
  | add a b ha hb => rw [Γ_add, LinearMap.add_apply]; exact add_mem (ha hy) (hb hy)

/-- θ(Γ(x) y) = ρ(x)ᴴ θ(y) on M_W. -/
lemma θ_Γ (x : V E) {y : V E} (hy : y ∈ MW W) :
    θ W S x₀ (Γ x y) = (ρ W S x)ᴴ *ᵥ θ W S x₀ y := by
  induction x using ExteriorAlgebra.induction generalizing y with
  | algebraMap r =>
    rw [Γ_algebraMap, LinearMap.smul_apply, Module.End.one_apply, θ_smul, AlgHom.commutes,
      Algebra.algebraMap_eq_smul_one, Matrix.conjTranspose_smul, Matrix.conjTranspose_one,
      Matrix.smul_mulVec, Matrix.one_mulVec]
    rfl
  | ι f => rw [Γ_ι, ρ_ι]; exact θ_ann W S hS f hy
  | mul a b ha hb =>
    rw [Γ_mul, Module.End.mul_apply, hb (Γ_MW W a hy), ha hy, map_mul, Matrix.conjTranspose_mul,
      Matrix.mulVec_mulVec]
  | add a b ha hb =>
    rw [Γ_add, LinearMap.add_apply, θ_add, ha hy, hb hy, map_add, Matrix.conjTranspose_add,
      Matrix.add_mulVec]

lemma vac_eq {y : V E} (hy : y ∈ MW W) : vac y = star (Ω x₀) ⬝ᵥ θ W S x₀ y := by
  induction hy using Submodule.span_induction with
  | mem y hy =>
    induction hy using Submonoid.closure_induction_left with
    | one => simp [vac, θ, Ω]
    | mul_left x hx y hy ih =>
      obtain ⟨w, rfl⟩ := hx
      have h1 : vac (ExteriorAlgebra.ι ℂ (w : E) * y) = 0 := by
        simp [vac, ExteriorAlgebra.algebraMapInv, ExteriorAlgebra.lift_ι_apply]
      have h2 : star (Ω x₀) ᵥ* crW W S w = 0 := by
        rw [← Matrix.conjTranspose_conjTranspose (crW W S w), ← Matrix.star_mulVec]
        have := ann_vac W S hS w
        rw [Matrix.star_eq_conjTranspose] at this
        rw [this, star_zero]
      rw [h1, θ, map_mul, ρ_ι, ← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec, h2,
        zero_dotProduct]
  | zero => simp [vac, θ]
  | add a b _ _ ha hb => rw [θ_add, dotProduct_add, ← ha, ← hb]; simp [vac]
  | smul c a _ ha => rw [θ_smul, dotProduct_smul, ← ha]; simp [vac]

/-- **Comparison**: G(x, y) = ⟨θ x, θ y⟩ whenever y ∈ M_W. -/
lemma G_eq (x : V E) {y : V E} (hy : y ∈ MW W) :
    G x y = star (θ W S x₀ x) ⬝ᵥ θ W S x₀ y := by
  rw [G, vac_eq W S hS (Γ_MW W x hy), θ_Γ W S hS x hy, Matrix.dotProduct_mulVec]
  show _ = star (ρ W S x *ᵥ Ω x₀) ⬝ᵥ _
  rw [Matrix.star_mulVec]

end compare

/-! ## Every Fock vector lives over a finite-dimensional subspace -/

lemma MW_eq (W : Submodule ℂ E) :
    MW W = Subalgebra.toSubmodule (Algebra.adjoin ℂ (gens W)) := (Algebra.adjoin_eq_span _ _).symm

lemma mem_MW {W : Submodule ℂ E} {x : V E} : x ∈ MW W ↔ x ∈ Algebra.adjoin ℂ (gens W) := by
  rw [MW_eq]; rfl

lemma MW_mono {W W' : Submodule ℂ E} (h : W ≤ W') {x : V E} (hx : x ∈ MW W) : x ∈ MW W' := by
  rw [mem_MW] at hx ⊢
  refine Algebra.adjoin_mono ?_ hx
  rintro _ ⟨w, rfl⟩
  exact ⟨⟨w, h w.2⟩, rfl⟩

lemma exists_MW (x : V E) : ∃ W : Submodule ℂ E, FiniteDimensional ℂ W ∧ x ∈ MW W := by
  induction x using ExteriorAlgebra.induction with
  | algebraMap r =>
    exact ⟨⊥, inferInstance, mem_MW.2 (Subalgebra.algebraMap_mem _ r)⟩
  | ι f =>
    refine ⟨ℂ ∙ f, inferInstance, mem_MW.2 (Algebra.subset_adjoin ?_)⟩
    exact ⟨⟨f, Submodule.mem_span_singleton_self f⟩, rfl⟩
  | mul a b ha hb =>
    obtain ⟨W1, h1, ha⟩ := ha
    obtain ⟨W2, h2, hb⟩ := hb
    refine ⟨W1 ⊔ W2, inferInstance, mem_MW.2 (Subalgebra.mul_mem _ ?_ ?_)⟩
    · exact mem_MW.1 (MW_mono le_sup_left ha)
    · exact mem_MW.1 (MW_mono le_sup_right hb)
  | add a b ha hb =>
    obtain ⟨W1, h1, ha⟩ := ha
    obtain ⟨W2, h2, hb⟩ := hb
    exact ⟨W1 ⊔ W2, inferInstance, add_mem (MW_mono le_sup_left ha) (MW_mono le_sup_right hb)⟩

lemma exists_MW₂ (x y : V E) :
    ∃ W : Submodule ℂ E, FiniteDimensional ℂ W ∧ x ∈ MW W ∧ y ∈ MW W := by
  obtain ⟨W1, h1, hx⟩ := exists_MW x
  obtain ⟨W2, h2, hy⟩ := exists_MW y
  exact ⟨W1 ⊔ W2, inferInstance, MW_mono le_sup_left hx, MW_mono le_sup_right hy⟩

/-! ## The Fock form is a positive Hermitian form -/

/-- **Positivity** of the Fock inner product. -/
theorem G_self_nonneg (x : V E) : 0 ≤ G x x := by
  obtain ⟨W, _, hx⟩ := exists_MW x
  obtain ⟨X, _, _, S, x₀, hS⟩ := FNE.Fock.fock (Module.finrank ℂ W)
  rw [G_eq W S hS x hx]
  exact dotProduct_star_self_nonneg _

/-- **Conjugate symmetry** of the Fock inner product. -/
theorem G_conj (x y : V E) : G y x = conj (G x y) := by
  obtain ⟨W, _, hx, hy⟩ := exists_MW₂ x y
  obtain ⟨X, _, _, S, x₀, hS⟩ := FNE.Fock.fock (Module.finrank ℂ W)
  rw [G_eq W S hS y hx, G_eq W S hS x hy, Matrix.star_dotProduct]
  rfl

/-! ## The *-algebra of adjointable operators on the Fock space -/

open FNE.CAR FNE.ContinuumCAR

/-- Ambient algebra: pairs (T, T') with T' composed in reverse order and scaled by conj. -/
abbrev Amb (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℂ E] :=
  Module.End ℂ (V E) × CEnd E

/-- Operators T with a Fock adjoint T': G(T x, y) = G(x, T' y). -/
def adjAlg (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℂ E] : Subalgebra ℂ (Amb E) where
  carrier := {p | ∀ x y, G (p.1 x) y = G x (ofC p.2 y)}
  mul_mem' {p q} hp hq x y := by
    show G ((p.1 * q.1) x) y = G x (ofC (p.2 * q.2) y)
    rw [ofC_mul, Module.End.mul_apply, Module.End.mul_apply, hp, hq]
  add_mem' {p q} hp hq x y := by
    show G ((p.1 + q.1) x) y = G x (ofC (p.2 + q.2) y)
    rw [ofC_add, LinearMap.add_apply, LinearMap.add_apply, G_add_left, G_add_right, hp, hq]
  algebraMap_mem' c x y := by
    change G ((algebraMap ℂ (Module.End ℂ (V E)) c) x) y = G x (ofC (cmap c) y)
    rw [Module.algebraMap_end_apply, ofC_cmap, LinearMap.smul_apply, Module.End.one_apply,
      G_smul_left, G_smul_right]

/-- The Fock *-algebra. -/
abbrev Alg (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℂ E] := ↥(adjAlg E)

lemma adj_symm {p : Amb E} (hp : p ∈ adjAlg E) (x y : V E) : G (ofC p.2 x) y = G x (p.1 y) := by
  rw [G_conj y, ← hp y x, ← G_conj]

instance : Star (Alg E) := ⟨fun p => ⟨(ofC p.1.2, toC p.1.1), fun x y => adj_symm p.2 x y⟩⟩

lemma star_val (p : Alg E) : (star p).1 = (ofC p.1.2, toC p.1.1) := rfl

instance : StarRing (Alg E) where
  star_involutive p := Subtype.ext rfl
  star_mul p q := Subtype.ext rfl
  star_add p q := Subtype.ext rfl

instance : StarModule ℂ (Alg E) where
  star_smul r p := by
    apply Subtype.ext
    refine Prod.ext ?_ ?_
    · show ofC (r • p.1.2) = star r • ofC p.1.2
      rw [ofC_smul]; rfl
    · show toC (r • p.1.1) = star r • toC p.1.1
      apply ofC_injective
      rw [ofC_smul, ofC_toC, ofC_toC, Complex.star_def, Complex.conj_conj]

/-! ## The Fock CAR field and its vacuum -/

/-- a†(f) with its Fock adjoint a(f). -/
def adF : E →ₗ[ℂ] Alg E where
  toFun f := ⟨(cre f, toC (ann f)), fun x y => G_cre f x y⟩
  map_add' f g := by
    apply Subtype.ext
    refine Prod.ext ?_ ?_
    · ext x; simp [cre, add_mul]
    · show toC (ann (f + g)) = toC (ann f) + toC (ann g)
      rw [ann_add]; rfl
  map_smul' c f := by
    apply Subtype.ext
    refine Prod.ext ?_ ?_
    · ext x; simp [cre]
    · exact annOp.map_smul c f

/-- **The Fock CAR field** over any complex inner-product space. -/
def fockField : CARField E (Alg E) where
  ad := adF
  car_mixed f g := by
    apply Subtype.ext
    refine Prod.ext ?_ ?_
    · show ann f * cre g + cre g * ann f = ⟪f, g⟫_ℂ • (1 : Module.End ℂ (V E))
      ext x
      simpa using car_mixed_op f g x
    · show toC (cre f) * toC (ann g) + toC (ann g) * toC (cre f) = ⟪f, g⟫_ℂ • (1 : CEnd E)
      apply ofC_injective
      rw [ofC_add, ofC_mul, ofC_mul, ofC_smul, ofC_one]
      ext x
      simp only [ofC_toC, LinearMap.add_apply, Module.End.mul_apply, LinearMap.smul_apply,
        Module.End.one_apply, inner_conj_symm]
      exact car_mixed_op g f x
  car_cc f g := by
    apply Subtype.ext
    refine Prod.ext ?_ ?_
    · show cre f * cre g + cre g * cre f = 0
      ext x
      exact car_cre f g x
    · show toC (ann f) * toC (ann g) + toC (ann g) * toC (ann f) = 0
      apply ofC_injective
      rw [ofC_add, ofC_mul, ofC_mul]
      ext x
      simp only [ofC_toC, LinearMap.add_apply, Module.End.mul_apply]
      rw [ann_comm g f, neg_add_cancel]
      rfl

/-- The vacuum expectation ⟨Ω, T Ω⟩. -/
def ωF : Alg E →ₗ[ℂ] ℂ where
  toFun p := G 1 (p.1.1 1)
  map_add' p q := by
    show G 1 ((p.1.1 + q.1.1) 1) = _
    rw [LinearMap.add_apply, G_add_right]
  map_smul' c p := by
    show G 1 ((c • p.1.1) 1) = c • G 1 (p.1.1 1)
    rw [LinearMap.smul_apply, G_smul_right]; rfl

/-- **The Fock vacuum state.** -/
def vacState : State (Alg E) where
  ω := ωF
  map_one := by
    show G 1 ((1 : Module.End ℂ (V E)) 1) = 1
    simp [G, vac, Γ_one]
  map_star p := by
    show G 1 (ofC p.1.2 1) = star (G 1 (p.1.1 1))
    rw [← p.2 1 1, G_conj]; rfl
  pos p := by
    show 0 ≤ G 1 ((ofC p.1.2 * p.1.1) 1)
    rw [Module.End.mul_apply, ← p.2 1 (p.1.1 1)]
    exact G_self_nonneg _

theorem fock_vacuum : (fockField (E := E)).IsVacuum vacState := by
  intro X g
  show G 1 ((X.1.1 * ann g) 1) = 0
  rw [Module.End.mul_apply, ann_one, map_zero]
  simp [G, vac]

/-- **Every complex inner-product space carries a CAR field with a vacuum state**, realized on
the antisymmetric Fock space ⋀E with its positive Fock inner product. -/
theorem exists_fock (E : Type u) [NormedAddCommGroup E] [InnerProductSpace ℂ E] :
    ∃ (𝒜 : Type u) (_ : Ring 𝒜) (_ : StarRing 𝒜) (_ : Algebra ℂ 𝒜) (_ : StarModule ℂ 𝒜)
      (F : CARField E 𝒜) (ρ₀ : State 𝒜), F.IsVacuum ρ₀ :=
  ⟨Alg E, inferInstance, inferInstance, inferInstance, inferInstance, fockField, vacState,
    fock_vacuum⟩

end FNE.FockInfinite
