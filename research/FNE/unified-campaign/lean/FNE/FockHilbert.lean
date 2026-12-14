import FNE.FockDefinite
import Mathlib.Analysis.InnerProductSpace.Completion
import Mathlib.Topology.Algebra.LinearMapCompletion
import Mathlib.Analysis.InnerProductSpace.Adjoint
/-!
# Fock space from scratch: the Hilbert Fock space and the CAR field on it (S079)

The algebraic Fock space `⋀E` with the definite Fock form (S078) is completed to a Hilbert space,
and creation and annihilation extend to bounded operators satisfying the CAR there.

* `Pre`, `norm_sq_pre`, `bound_of_G` : `⋀E` as a normed inner-product space; the CAR norm
  identity (S078) gives `‖a†(f)x‖, ‖a(f)x‖ ≤ ‖f‖‖x‖`.
* `H`, `creH`, `annH`, `creH_coe`, `annH_coe`, `ext_H` : the Hilbert Fock space (Mathlib's
  completion) and the continuous extensions of `a†(f)`, `a(f)`.
* `annH_eq_adjoint` : `a(f)` is the Hilbert-space adjoint of `a†(f)`.
* `car_mixed_H`, `car_cc_H` : `a(f)a†(g) + a†(g)a(f) = ⟪f, g⟫` and `a†(f)a†(g) + a†(g)a†(f) = 0`
  on the whole Hilbert space, by density.
* `cstar_ring`, `fockFieldH`, `vacH`, `fockH_vacuum`, `exists_fock_hilbert` : the CAR field takes
  values in the C*-algebra `B(H)`, with the vacuum vector state `T ↦ ⟪Ω, TΩ⟫`. Every complex
  inner-product space carries such a field.

Not here: the operator-norm equality `‖a(f)‖ = ‖f‖` and the identification with the abstract CAR
C*-algebra (uniqueness).
-/

open scoped InnerProductSpace ComplexConjugate ComplexOrder

universe u

namespace FNE.FockHilbert

open FNE.FockInfinite FNE.FockDefinite FNE.ContinuumCAR FNE.CAR UniformSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

/-- The algebraic Fock space `⋀E` carrying its Fock norm. -/
def Pre (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℂ E] : Type _ := V E

instance : AddCommGroup (Pre E) := inferInstanceAs (AddCommGroup (V E))
instance : Module ℂ (Pre E) := inferInstanceAs (Module ℂ (V E))
noncomputable instance instCore : InnerProductSpace.Core ℂ (Pre E) := fockCore (E := E)
noncomputable instance : NormedAddCommGroup (Pre E) :=
  InnerProductSpace.Core.toNormedAddCommGroup (𝕜 := ℂ)
noncomputable instance : InnerProductSpace ℂ (Pre E) := InnerProductSpace.ofCore _

/-- View an element of `⋀E` in the normed Fock space. -/
def toPre (x : V E) : Pre E := x

/-- View a linear map on `⋀E` as one on the normed Fock space. -/
def toPreL (T : V E →ₗ[ℂ] V E) : Pre E →ₗ[ℂ] Pre E := T

lemma inner_pre (x y : Pre E) : ⟪x, y⟫_ℂ = G (E := E) x y := rfl

lemma norm_sq_pre (x : Pre E) : ‖x‖ ^ 2 = (G (E := E) x x).re := by
  rw [@norm_sq_eq_re_inner ℂ]; rfl

lemma bound_of_G {T : V E →ₗ[ℂ] V E} (f : E) (h : ∀ x, G (T x) (T x) ≤ ⟪f, f⟫_ℂ * G x x)
    (x : Pre E) : ‖toPreL T x‖ ≤ ‖f‖ * ‖x‖ := by
  have h1 : ‖toPreL T x‖ ^ 2 ≤ (‖f‖ * ‖x‖) ^ 2 := by
    have h3 : ∀ y : V E, (G (T y) (T y)).re ≤ ‖f‖ ^ 2 * (G y y).re := fun y => by
      have h2 := (Complex.le_def.mp (h y)).1
      rw [inner_self_eq_norm_sq_to_K] at h2
      simpa [← Complex.ofReal_pow, Complex.re_ofReal_mul] using h2
    rw [mul_pow, norm_sq_pre, norm_sq_pre]
    exact h3 x
  exact (pow_le_pow_iff_left₀ (norm_nonneg _) (mul_nonneg (norm_nonneg _) (norm_nonneg _)) two_ne_zero).mp h1

/-- Creation operator, bounded by `‖f‖`, on the normed Fock space. -/
noncomputable def creP (f : E) : Pre E →L[ℂ] Pre E :=
  LinearMap.mkContinuous (toPreL (cre f)) ‖f‖ (bound_of_G f (cre_bound f))

/-- Annihilation operator, bounded by `‖f‖`, on the normed Fock space. -/
noncomputable def annP (f : E) : Pre E →L[ℂ] Pre E :=
  LinearMap.mkContinuous (toPreL (ann f)) ‖f‖ (bound_of_G f (ann_bound f))

/-- The Hilbert Fock space: the completion of `⋀E` in the Fock norm. -/
abbrev H (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℂ E] := Completion (Pre E)

/-- Creation operator on the Hilbert Fock space. -/
noncomputable def creH (f : E) : H E →L[ℂ] H E := (creP f).completion

/-- Annihilation operator on the Hilbert Fock space. -/
noncomputable def annH (f : E) : H E →L[ℂ] H E := (annP f).completion

lemma creH_coe (f : E) (x : Pre E) : creH f (x : H E) = (toPre (cre f x) : H E) :=
  ContinuousLinearMap.completion_apply_coe _ _

lemma annH_coe (f : E) (x : Pre E) : annH f (x : H E) = (toPre (ann f x) : H E) :=
  ContinuousLinearMap.completion_apply_coe _ _

/-- Two continuous linear maps on the Hilbert Fock space agreeing on `⋀E` are equal. -/
lemma ext_H {A B : H E →L[ℂ] H E} (h : ∀ x : Pre E, A x = B x) : A = B := by
  ext y
  induction y using Completion.induction_on with
  | hp => exact isClosed_eq A.continuous B.continuous
  | ih a => exact h a

/-- `a(f)` is the Hilbert-space adjoint of `a†(f)`. -/
theorem annH_eq_adjoint (f : E) : annH f = ContinuousLinearMap.adjoint (creH f) := by
  rw [ContinuousLinearMap.eq_adjoint_iff]
  intro x y
  refine Completion.induction_on₂ x y (isClosed_eq (by fun_prop) (by fun_prop)) fun a b => ?_
  rw [annH_coe, creH_coe, Completion.inner_coe, Completion.inner_coe]
  exact (G_cre_right f a b).symm

lemma coe_add' (x y : Pre E) : ((x + y : Pre E) : H E) = (x : H E) + y := Completion.coe_add x y

/-- CAR, mixed: `a(f) a†(g) + a†(g) a(f) = ⟪f, g⟫`. -/
theorem car_mixed_H (f g : E) :
    annH f * creH g + creH g * annH f = ⟪f, g⟫_ℂ • (1 : H E →L[ℂ] H E) := by
  apply ext_H; intro x
  simp only [add_apply, mul_apply_eq_comp, smul_apply, one_apply_eq_self,
    creH_coe, annH_coe]
  rw [← Completion.coe_add, ← Completion.coe_smul]
  congr 1
  have key : ∀ y : V E, ann f (cre g y) + cre g (ann f y) = ⟪f, g⟫_ℂ • y := fun y => by
    rw [show cre g y = ExteriorAlgebra.ι ℂ g * y from rfl, ann_ι_mul]
    simp [cre]
  exact key x

/-- CAR, creation: `a†(f) a†(g) + a†(g) a†(f) = 0`. -/
theorem car_cc_H (f g : E) : creH f * creH g + creH g * creH f = 0 := by
  apply ext_H; intro x
  simp only [add_apply, mul_apply_eq_comp, zero_apply, creH_coe]
  rw [← Completion.coe_add]
  rw [show toPre (cre f (toPre (cre g x))) + toPre (cre g (toPre (cre f x))) = (0 : Pre E) from
    car_cre f g x]
  exact Completion.coe_zero

lemma cre_add (f g : E) (x : V E) : cre (f + g) x = cre f x + cre g x := by
  simp [cre, add_mul]

lemma cre_smul (c : ℂ) (f : E) (x : V E) : cre (c • f) x = c • cre f x := by
  simp [cre]

/-- Creation on the Hilbert Fock space, linear in the one-particle vector. -/
noncomputable def adH : E →ₗ[ℂ] (H E →L[ℂ] H E) where
  toFun := creH
  map_add' f g := by
    apply ext_H; intro x
    rw [add_apply, creH_coe, creH_coe, creH_coe, ← Completion.coe_add]
    exact congrArg _ (cre_add f g x)
  map_smul' c f := by
    apply ext_H; intro x
    rw [smul_apply, creH_coe, creH_coe, RingHom.id_apply, ← Completion.coe_smul]
    exact congrArg _ (cre_smul c f x)

/-- The operators on the Hilbert Fock space form a C*-algebra. -/
theorem cstar_ring : CStarRing (H E →L[ℂ] H E) := inferInstance

lemma complete_H : CompleteSpace (H E) := inferInstance

/-- **The CAR field on the Hilbert Fock space**, valued in the C*-algebra `B(H)`. -/
noncomputable def fockFieldH : CARField E (H E →L[ℂ] H E) where
  ad := adH
  car_mixed f g := by
    show star (creH f) * creH g + creH g * star (creH f) = _
    rw [ContinuousLinearMap.star_eq_adjoint, ← annH_eq_adjoint]
    exact car_mixed_H f g
  car_cc f g := car_cc_H f g

/-- The vacuum vector `Ω = 1 ∈ ⋀⁰E`. -/
noncomputable def Ω : H E := (toPre (1 : V E) : H E)

lemma inner_Ω : ⟪(Ω : H E), Ω⟫_ℂ = 1 := by
  rw [Ω, Completion.inner_coe]
  show G (1 : V E) 1 = 1
  rw [G_one_left, vac_one]

lemma annH_Ω (f : E) : annH f (Ω : H E) = 0 := by
  rw [Ω, annH_coe]
  show ((toPre (ann f (1 : V E))) : H E) = 0
  rw [ann_one]; exact Completion.coe_zero

/-- The vacuum expectation `T ↦ ⟪Ω, TΩ⟫`. -/
noncomputable def vacω : (H E →L[ℂ] H E) →ₗ[ℂ] ℂ where
  toFun T := ⟪(Ω : H E), T Ω⟫_ℂ
  map_add' S T := by simp [inner_add_right]
  map_smul' c T := by simp [inner_smul_right]

lemma vacω_apply (T : H E →L[ℂ] H E) : vacω T = ⟪(Ω : H E), T Ω⟫_ℂ := rfl

lemma vacω_pos (T : H E →L[ℂ] H E) : 0 ≤ vacω (star T * T) := by
  rw [vacω_apply, ContinuousLinearMap.star_eq_adjoint, mul_apply_eq_comp,
    ContinuousLinearMap.adjoint_inner_right]
  exact Complex.nonneg_iff.mpr ⟨inner_self_nonneg (𝕜 := ℂ) (x := T Ω), (inner_self_im (𝕜 := ℂ) (T Ω)).symm⟩

lemma vacω_star (T : H E →L[ℂ] H E) : vacω (star T) = star (vacω T) := by
  rw [vacω_apply, vacω_apply, ContinuousLinearMap.star_eq_adjoint,
    ContinuousLinearMap.adjoint_inner_right, ← inner_conj_symm]
  rfl

/-- The vacuum vector state `T ↦ ⟪Ω, TΩ⟫`. -/
noncomputable def vacH : State (H E →L[ℂ] H E) where
  ω := vacω
  map_one := by rw [vacω_apply, one_apply_eq_self, inner_Ω]
  map_star := vacω_star
  pos := vacω_pos

theorem fockH_vacuum : (fockFieldH (E := E)).IsVacuum vacH := by
  intro X g
  show vacω (X * star (creH g)) = 0
  rw [vacω_apply]
  rw [ContinuousLinearMap.star_eq_adjoint, ← annH_eq_adjoint, mul_apply_eq_comp,
    annH_Ω, map_zero, inner_zero_right]

/-- Every complex inner-product space carries a CAR field by bounded operators on a Hilbert
space (a C*-algebra), with a vacuum vector state. -/
theorem exists_fock_hilbert (E : Type u) [NormedAddCommGroup E] [InnerProductSpace ℂ E] :
    ∃ (K : Type u) (_ : NormedAddCommGroup K) (_ : InnerProductSpace ℂ K) (_ : CompleteSpace K)
      (F : CARField E (K →L[ℂ] K)) (ρ : State (K →L[ℂ] K)), F.IsVacuum ρ :=
  ⟨H E, inferInstance, inferInstance, inferInstance, fockFieldH, vacH, fockH_vacuum (E := E)⟩

end FNE.FockHilbert
