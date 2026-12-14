import FNE.PaperIIThm4Finite
import FNE.CARNorm
/-!
# Second quantization dΓ on the Hilbert Fock space (S082)

For a finite-dimensional one-particle space with orthonormal basis `b`, `dΓ(D) = Σ a†(b_i) a(D b_i)`
(`dGop`, Paper II Thm 4 layer).

Generic CAR field:
* `dGop_eq_std` : `dGop b D = Σ a†(D† b_i) a(b_i)`, so `dGop b D` is the standard `dΓ(D†)`
  (the same for self-adjoint `D`, the only case the papers use).
* `dGop_mul_ad` : `dΓ(D) a†(f) = a†(f) dΓ(D) + a†(D† f)`.
* `numOp`, `numOp_mul_ad`, `numOp_mul_adProd` : the number operator `N = dΓ(1)` raises by one
  per creator: `N a†(f₁)⋯a†(fₙ) = a†(f₁)⋯a†(fₙ) N + n a†(f₁)⋯a†(fₙ)`.

Hilbert Fock space (S079):
* `dGop_fockH`, `dGop_Ω` : `dΓ(D)` by bounded operators, and `dΓ(D)Ω = 0`.
* `dGop_one_particle` : `dΓ(D) a†(f)Ω = a†(D† f)Ω`.
* `numOp_slater` : `N a†(f₁)⋯a†(fₙ)Ω = n a†(f₁)⋯a†(fₙ)Ω`.
* `dGop_TT_pos` : `⟪x, dΓ(T†T)x⟫ ≥ 0` for every vector `x` (operator positivity).

Not here: `dΓ` for infinite-dimensional one-particle spaces (unbounded operators).
-/


open scoped InnerProductSpace ComplexConjugate

noncomputable section
open FNE.CAR

namespace FNE.ContinuumCAR.CARField

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [FiniteDimensional ℂ E]
  [CompleteSpace E]
variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
variable (F : CARField E 𝒜) {ι : Type*} [Fintype ι] (b : OrthonormalBasis ι ℂ E)

/-- The convention: `Σ a†(b_i) a(D b_i) = Σ a†(D† b_i) a(b_i)`, the standard `dΓ(D†)`. -/
theorem dGop_eq_std (D : E →L[ℂ] E) :
    F.dGop b D = ∑ i, F.ad (ContinuousLinearMap.adjoint D (b i)) * F.a (b i) := by
  set Dd := ContinuousLinearMap.adjoint D
  have h1 : ∀ i, F.a (D (b i)) = ∑ j, star ⟪b j, D (b i)⟫_ℂ • F.a (b j) := fun i => by
    conv_lhs => rw [← b.sum_repr' (D (b i))]
    rw [F.a_sum]; simp only [F.a_smul]
  have h2 : ∀ i, F.ad (Dd (b i)) = ∑ j, ⟪b j, Dd (b i)⟫_ℂ • F.ad (b j) := fun i => by
    conv_lhs => rw [← b.sum_repr' (Dd (b i))]
    rw [map_sum]; simp only [map_smul]
  have h3 : ∀ i j, star ⟪b j, D (b i)⟫_ℂ = ⟪b i, Dd (b j)⟫_ℂ := fun i j => by
    rw [ContinuousLinearMap.adjoint_inner_right]
    exact inner_conj_symm _ _
  simp only [dGop, h1, h2, h3, Finset.mul_sum, Finset.sum_mul, mul_smul_comm, smul_mul_assoc]
  exact Finset.sum_comm

/-- `[dΓ(D), a†(f)] = a†(D† f)`. -/
theorem dGop_mul_ad (D : E →L[ℂ] E) (f : E) :
    F.dGop b D * F.ad f = F.ad f * F.dGop b D + F.ad (ContinuousLinearMap.adjoint D f) := by
  have key : ∀ i, F.ad (b i) * F.a (D (b i)) * F.ad f =
      ⟪b i, ContinuousLinearMap.adjoint D f⟫_ℂ • F.ad (b i) + F.ad f * (F.ad (b i) * F.a (D (b i))) := by
    intro i
    rw [mul_assoc, F.a_ad_eq, mul_sub, mul_smul_comm, mul_one, ← mul_assoc (F.ad (b i)),
      eq_neg_of_add_eq_zero_left (F.car_cc (b i) f), neg_mul, sub_neg_eq_add, mul_assoc,
      ContinuousLinearMap.adjoint_inner_right]
  simp only [dGop, Finset.sum_mul, key, Finset.sum_add_distrib, Finset.mul_sum]
  rw [add_comm]
  congr 1
  conv_rhs => rw [← b.sum_repr' (ContinuousLinearMap.adjoint D f)]
  rw [map_sum]; simp only [map_smul]

/-- The ordered product `a†(f₁)⋯a†(fₙ)`. -/
def adProd (l : List E) : 𝒜 := (l.map F.ad).prod

/-- The number operator `N = dΓ(1)`. -/
def numOp : 𝒜 := F.dGop b (ContinuousLinearMap.id ℂ E)

theorem numOp_mul_ad (f : E) : F.numOp b * F.ad f = F.ad f * F.numOp b + F.ad f := by
  rw [numOp, dGop_mul_ad, ContinuousLinearMap.adjoint_id]; rfl

/-- `N a†(f₁)⋯a†(fₙ) = a†(f₁)⋯a†(fₙ) N + n a†(f₁)⋯a†(fₙ)`. -/
theorem numOp_mul_adProd (l : List E) :
    F.numOp b * F.adProd l = F.adProd l * F.numOp b + (l.length : ℂ) • F.adProd l := by
  induction l with
  | nil => simp [adProd]
  | cons f t ih =>
    simp only [adProd, List.map_cons, List.prod_cons] at ih ⊢
    rw [← mul_assoc, numOp_mul_ad, add_mul, mul_assoc, ih, mul_add, ← mul_assoc, mul_smul_comm,
      List.length_cons]
    push_cast
    rw [add_smul, one_smul]; abel

end FNE.ContinuumCAR.CARField

namespace FNE.FockHilbert

open FNE.ContinuumCAR FNE.ContinuumCAR.CARField

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [FiniteDimensional ℂ E]
  [CompleteSpace E]
variable {ι : Type*} [Fintype ι] (b : OrthonormalBasis ι ℂ E)

lemma fockH_ad (f : E) : (fockFieldH (E := E)).ad f = creH f := rfl

lemma fockH_a (f : E) : (fockFieldH (E := E)).a f = annH f := by
  show star (creH f) = _
  rw [ContinuousLinearMap.star_eq_adjoint, ← annH_eq_adjoint]

/-- `dΓ(D)` on the Hilbert Fock space is `Σ a†(b_i) a(D b_i)` with the bounded operators. -/
lemma dGop_fockH (D : E →L[ℂ] E) :
    (fockFieldH (E := E)).dGop b D = ∑ i, creH (b i) * annH (D (b i)) := by
  simp only [dGop, fockH_ad, fockH_a]

/-- `dΓ(D)Ω = 0`. -/
theorem dGop_Ω (D : E →L[ℂ] E) : (fockFieldH (E := E)).dGop b D (Ω : H E) = 0 := by
  rw [dGop_fockH]
  simp [mul_apply_eq_comp, annH_Ω]

/-- `dΓ(D) a†(f)Ω = a†(D† f)Ω`: on one-particle vectors `dΓ(D)` acts as `D†`. -/
theorem dGop_one_particle (D : E →L[ℂ] E) (f : E) :
    (fockFieldH (E := E)).dGop b D (creH f (Ω : H E)) =
      creH (ContinuousLinearMap.adjoint D f) (Ω : H E) := by
  have h := congrArg (fun T : H E →L[ℂ] H E => T Ω) ((fockFieldH (E := E)).dGop_mul_ad b D f)
  simp only [mul_apply_eq_comp, add_apply, fockH_ad, dGop_Ω, map_zero, zero_add] at h
  exact h

/-- **Particle number on the Hilbert Fock space**: `N a†(f₁)⋯a†(fₙ)Ω = n a†(f₁)⋯a†(fₙ)Ω`. -/
theorem numOp_slater (l : List E) :
    (fockFieldH (E := E)).numOp b ((fockFieldH (E := E)).adProd l (Ω : H E)) =
      (l.length : ℂ) • (fockFieldH (E := E)).adProd l (Ω : H E) := by
  have h := congrArg (fun T : H E →L[ℂ] H E => T Ω) ((fockFieldH (E := E)).numOp_mul_adProd b l)
  simp only [mul_apply_eq_comp, add_apply, smul_apply] at h
  rw [h, numOp, dGop_Ω, map_zero, zero_add]

/-- **Operator positivity**: `⟪x, dΓ(T†T)x⟫ ≥ 0` for every vector of the Hilbert Fock space. -/
theorem dGop_TT_pos (T : E →L[ℂ] E) (x : H E) :
    0 ≤ (⟪x, (fockFieldH (E := E)).dGop b (ContinuousLinearMap.adjoint T ∘L T) x⟫_ℂ).re := by
  rw [(fockFieldH (E := E)).dGop_TT b b T]
  simp only [fockH_ad, fockH_a, sum_apply, mul_apply_eq_comp, inner_sum, Complex.re_sum]
  refine Finset.sum_nonneg fun j _ => ?_
  rw [show creH (ContinuousLinearMap.adjoint T (b j)) =
      ContinuousLinearMap.adjoint (annH (ContinuousLinearMap.adjoint T (b j))) by
    rw [annH_eq_adjoint, ContinuousLinearMap.adjoint_adjoint],
    ContinuousLinearMap.adjoint_inner_right]
  exact inner_self_nonneg (𝕜 := ℂ)

end FNE.FockHilbert
