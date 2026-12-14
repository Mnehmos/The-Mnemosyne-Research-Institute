/-
# A concrete CAR field over every finite-dimensional inner-product space

Given an orthonormal basis b of E and a finite CAR system (cᵢ) with vacuum (the Jordan-Wigner Fock
space of FNE/Fock.lean), a†(f) = Σᵢ ⟪bᵢ, f⟫ cᵢ* is a `CARField E` and the Fock vacuum is a vacuum for it.
So every statement about continuum CAR fields is non-vacuous on finite-dimensional subspaces, for
example the span of finitely many orbitals.
-/
import Mathlib.Analysis.InnerProductSpace.PiL2
import FNE.ContinuumCAR
import FNE.Fock

open scoped InnerProductSpace ComplexConjugate

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.FockField

open FNE.CAR FNE.ContinuumCAR

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
variable {ι : Type*} [Fintype ι] [DecidableEq ι]
variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]

/-- Creation map a†(f) = Σᵢ ⟪bᵢ, f⟫ cᵢ*. -/
def adMap (b : OrthonormalBasis ι ℂ E) (S : CARSystem ι 𝒜) : E →ₗ[ℂ] 𝒜 where
  toFun f := ∑ i, ⟪b i, f⟫_ℂ • star (S.c i)
  map_add' f g := by simp [inner_add_right, add_smul, Finset.sum_add_distrib]
  map_smul' c f := by simp [inner_smul_right, mul_smul, Finset.smul_sum]

lemma star_adMap (b : OrthonormalBasis ι ℂ E) (S : CARSystem ι 𝒜) (f : E) :
    star (adMap b S f) = ∑ i, ⟪f, b i⟫_ℂ • S.c i := by
  simp [adMap, star_sum, star_smul, inner_conj_symm]

/-- **The CAR field over E** built from an orthonormal basis and a finite CAR system. -/
def field (b : OrthonormalBasis ι ℂ E) (S : CARSystem ι 𝒜) : CARField E 𝒜 where
  ad := adMap b S
  car_mixed f g := by
    rw [star_adMap]
    simp only [adMap, LinearMap.coe_mk, AddHom.coe_mk, Finset.sum_mul, Finset.mul_sum,
      smul_mul_smul_comm]
    conv_lhs => arg 2; rw [Finset.sum_comm]
    rw [← Finset.sum_add_distrib]
    simp_rw [← Finset.sum_add_distrib]
    rw [Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => by
      rw [mul_comm ⟪b x, g⟫_ℂ, ← smul_add, S.car_mixed y x]]
    simp_rw [smul_ite, smul_zero]
    simp only [Finset.sum_ite_eq', Finset.mem_univ, if_true]
    rw [← Finset.sum_smul, b.sum_inner_mul_inner]
  car_cc f g := by
    simp only [adMap, LinearMap.coe_mk, AddHom.coe_mk, Finset.sum_mul, Finset.mul_sum,
      smul_mul_smul_comm]
    conv_lhs => arg 2; rw [Finset.sum_comm]
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_eq_zero fun i _ => ?_
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_eq_zero fun j _ => ?_
    have h := congrArg star (S.car_aa i j)
    rw [star_add, star_mul, star_mul, star_zero] at h
    rw [mul_comm ⟪b i, g⟫_ℂ, ← smul_add, h, smul_zero]

lemma vac_c (S : CARSystem ι 𝒜) (ρ₀ : State 𝒜) (h : S.IsVacuum ρ₀) (X : 𝒜) (i : ι) :
    ρ₀.ω (X * S.c i) = 0 := by
  have := h X (Pi.single i 1)
  simpa [CARSystem.a, Pi.single_apply] using this

theorem field_vacuum (b : OrthonormalBasis ι ℂ E) (S : CARSystem ι 𝒜) (ρ₀ : State 𝒜)
    (h : S.IsVacuum ρ₀) : (field b S).IsVacuum ρ₀ := by
  intro X g
  show ρ₀.ω (X * star (adMap b S g)) = 0
  rw [star_adMap, Finset.mul_sum, map_sum]
  refine Finset.sum_eq_zero fun i _ => ?_
  rw [mul_smul_comm, map_smul, vac_c S ρ₀ h, smul_zero]

/-- **Every finite-dimensional complex inner-product space carries a CAR field with a vacuum**,
realized on a finite matrix algebra (Jordan-Wigner Fock space). -/
theorem exists_field (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    [FiniteDimensional ℂ E] :
    ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X) (F : CARField E (Matrix X X ℂ))
      (ρ₀ : State (Matrix X X ℂ)), F.IsVacuum ρ₀ := by
  let b := stdOrthonormalBasis ℂ E
  obtain ⟨X, i1, i2, S, ρ₀, h⟩ := FNE.Fock.fock_exists (Fin (Module.finrank ℂ E))
  exact ⟨X, i1, i2, field b S, ρ₀, field_vacuum b S ρ₀ h⟩

end FNE.FockField
