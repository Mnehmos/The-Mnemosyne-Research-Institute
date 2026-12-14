import FNE.PaperIIRatesBoost
import Mathlib.Probability.Distributions.Gaussian.Multivariate

/-!
# Spacetime Gaussian measures (S038)

`gaussM S` is the centred Gaussian on spacetime with covariance `S` in the coordinates `jvE`,
pushed forward from Mathlib's `multivariateGaussian` so that the Minkowski phase becomes the
Euclidean one. Its Fourier transform is `exp(-⟨S P, P⟩/2)` (`Fhat_gaussM`), and any nonnegative
symmetric bilinear form on spacetime is the covariance of such a measure (`exists_gauss`).
-/

open MeasureTheory Real ProbabilityTheory Matrix
open scoped RealInnerProductSpace
noncomputable section

namespace FNE.Gauss

open FNE.PaperIIKernel FNE.PaperIIThm1Link FNE.Boost

/-- Coordinates of a spacetime vector. -/
def jvE : (ℝ × V3) ≃ₗ[ℝ] (Fin 4 → ℝ) where
  toFun P := ![P.1, P.2 0, P.2 1, P.2 2]
  invFun w := (w 0, !₂[w 1, w 2, w 3])
  map_add' P Q := by ext i; fin_cases i <;> simp
  map_smul' t P := by ext i; fin_cases i <;> simp
  left_inv P := by
    ext <;> simp
    · rename_i i; fin_cases i <;> simp
  right_inv w := by ext i; fin_cases i <;> simp

/-- The coordinate basis of spacetime. -/
def bS : Module.Basis (Fin 4) ℝ (ℝ × V3) := Module.Basis.ofEquivFun jvE

lemma bS_repr (P : ℝ × V3) (i : Fin 4) : bS.repr P i = jvE P i := by
  simp [bS]

/-- Embedding used to push a Gaussian on `ℝ⁴` to spacetime; the sign makes the Minkowski phase
Euclidean. -/
def ιv (w : V4) : ℝ × V3 := (w 0, -!₂[w 1, w 2, w 3])

lemma continuous_ιv : Continuous ιv := by unfold ιv; fun_prop

lemma phase_ιv (P : ℝ × V3) (w : V4) :
    P.1 * (ιv w).1 - ⟪P.2, (ιv w).2⟫ = ⟪w, WithLp.toLp 2 (jvE P)⟫ := by
  simp only [ιv, inner_neg_right, PiLp.inner_apply, Fin.sum_univ_four, Fin.sum_univ_three,
    RCLike.inner_apply, conj_trivial]
  simp [jvE]; ring

/-- Centred Gaussian measure on spacetime with covariance matrix `S` in the coordinates `jvE`. -/
def gaussM (S : Matrix (Fin 4) (Fin 4) ℝ) : Measure (ℝ × V3) :=
  (multivariateGaussian 0 S).map ιv

instance (S : Matrix (Fin 4) (Fin 4) ℝ) : IsProbabilityMeasure (gaussM S) := by
  unfold gaussM; infer_instance

/-- **Fourier transform of a spacetime Gaussian.** -/
theorem Fhat_gaussM {S : Matrix (Fin 4) (Fin 4) ℝ} (hS : S.PosSemidef) (P : ℝ × V3) :
    Fhat (gaussM S) P = Complex.exp (-((jvE P ⬝ᵥ S *ᵥ jvE P : ℝ) : ℂ) / 2) := by
  unfold Fhat gaussM
  rw [integral_map continuous_ιv.aemeasurable
    (by exact (by fun_prop : Continuous fun x : ℝ × V3 =>
      Complex.exp (((P.1 * x.1 - ⟪P.2, x.2⟫ : ℝ) : ℂ) * Complex.I)).aestronglyMeasurable)]
  simp_rw [phase_ιv]
  have := charFun_multivariateGaussian (μ := 0) hS (WithLp.toLp 2 (jvE P))
  rw [charFun_apply] at this
  rw [this]
  congr 1; simp; ring

/-- **Gaussian from a nonnegative symmetric bilinear form.** -/
theorem exists_gauss (B : (ℝ × V3) →ₗ[ℝ] (ℝ × V3) →ₗ[ℝ] ℝ) (hsym : ∀ x y, B x y = B y x)
    (hpos : ∀ x, 0 ≤ B x x) :
    ∃ S : Matrix (Fin 4) (Fin 4) ℝ, S.PosSemidef ∧
      ∀ P, Fhat (gaussM S) P = Complex.exp (-((B P P : ℝ) : ℂ) / 2) := by
  set S := LinearMap.toMatrix₂ bS bS B
  have hS : S.PosSemidef := by
    refine Matrix.PosSemidef.of_dotProduct_mulVec_nonneg ?_ fun x => ?_
    · ext i j
      simp [S, LinearMap.toMatrix₂_apply, hsym]
    · have h := dotProduct_toMatrix₂_mulVec bS bS B x x
      simp only [RingHom.coe_id, Function.id_comp] at h
      simp only [star_trivial, S, h]
      exact hpos _
  refine ⟨S, hS, fun P => ?_⟩
  rw [Fhat_gaussM hS]
  congr 4
  have := dotProduct_toMatrix₂_mulVec bS bS B (jvE P) (jvE P)
  simp only [RingHom.coe_id, Function.id_comp] at this
  rw [this]
  have hP : bS.equivFun.symm (jvE P) = P := by
    apply bS.equivFun.injective
    rw [LinearEquiv.apply_symm_apply]
    ext i; simp [bS_repr]
  rw [hP]

end FNE.Gauss
