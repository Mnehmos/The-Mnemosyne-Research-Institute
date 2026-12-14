/-
# Paper II (draft 2.5), Prop 2: spectator packets far away have vanishing mean

The analytic step of the nonzero-charge case. A spectator packet g translated by x in space has
momentum amplitude e^{-ip·x} g(p), so its one-body stress mean is

  m(x) = ∫∫ K(p,q) conj(g p) g(q) e^{i(p-q)·x} dp dq.

For any integrable two-momentum integrand F(p,q) = K(p,q) conj(g p) g(q), Riemann–Lebesgue on
V × V gives m(x) → 0 as |x| → ∞ (`packet_mean_tendsto`).
-/
import Mathlib.Analysis.Fourier.RiemannLebesgueLemma
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.MeasureTheory.Group.Prod

open MeasureTheory Filter Topology Real
open scoped InnerProductSpace RealInnerProductSpace FourierTransform

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIISpectator

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]
  [MeasurableSpace V] [BorelSpace V]

/-- The phase functional z ↦ -(2π)⁻¹ ⟪z.1 - z.2, x⟫ on two-momentum space. -/
def phase (x : V) : StrongDual ℝ (V × V) :=
  (-(2 * π)⁻¹) • ((innerSL ℝ x).comp (ContinuousLinearMap.fst ℝ V V - ContinuousLinearMap.snd ℝ V V))

lemma phase_apply (x : V) (z : V × V) : phase x z = -(2 * π)⁻¹ * ⟪z.1 - z.2, x⟫ := by
  simp [phase, real_inner_comm, inner_sub_right]

/-- x ↦ phase x as a linear map. -/
def phaseL : V →ₗ[ℝ] StrongDual ℝ (V × V) where
  toFun := phase
  map_add' x y := by
    refine ContinuousLinearMap.ext fun z => ?_; show phase (x + y) z = phase x z + phase y z
    simp only [phase_apply, inner_add_right]; ring
  map_smul' c x := by
    refine ContinuousLinearMap.ext fun z => ?_; show phase (c • x) z = c * phase x z
    simp only [phase_apply, inner_smul_right]; ring

lemma phaseL_injective : LinearMap.ker (phaseL (V := V)) = ⊥ := by
  rw [LinearMap.ker_eq_bot']
  intro x hx
  have h := congrArg (fun f : StrongDual ℝ (V × V) => f (x, 0)) hx
  change phase x (x, 0) = 0 at h
  simp only [phase_apply, sub_zero] at h
  have hπ : (2 * π)⁻¹ ≠ 0 := by positivity
  have : ⟪x, x⟫ = 0 := by
    rcases mul_eq_zero.1 h with h | h
    · exact absurd (neg_eq_zero.1 h) hπ
    · exact h
  exact inner_self_eq_zero.1 this

/-- **Riemann–Lebesgue for packets.** For an integrable two-momentum integrand F,
∫∫ e^{i(p-q)·x} F(p,q) → 0 as |x| → ∞. -/
theorem packet_mean_tendsto (μ : Measure V) [μ.IsAddHaarMeasure] (F : V × V → ℂ) :
    Tendsto (fun x : V => ∫ z, Complex.exp (⟪z.1 - z.2, x⟫ * Complex.I) * F z ∂(μ.prod μ))
      (cocompact V) (𝓝 0) := by
  have hL : Tendsto (phaseL (V := V)) (cocompact V) (cocompact (StrongDual ℝ (V × V))) :=
    (LinearMap.isClosedEmbedding_of_injective phaseL_injective).tendsto_cocompact
  have h := (tendsto_integral_exp_smul_cocompact F (μ.prod μ)).comp hL
  refine h.congr fun x => ?_
  simp only [Function.comp_apply]
  congr 1 with z
  rw [Circle.smul_def, smul_eq_mul, Real.fourierChar_apply]
  congr 2
  change Complex.ofReal (2 * π * -(phase x z)) * Complex.I = _
  rw [phase_apply]
  have hπ : (2 * π) ≠ 0 := by positivity
  congr 1
  push_cast
  field_simp

/-- The packet integrand is integrable. -/
lemma packet_integrand_integrable (μ : Measure V) [μ.IsAddHaarMeasure] (K : V × V → ℂ) (C : ℝ)
    (hK : AEStronglyMeasurable K (μ.prod μ)) (hKC : ∀ᵐ z ∂(μ.prod μ), ‖K z‖ ≤ C)
    (g : V → ℂ) (hg : Integrable g μ) :
    Integrable (fun z : V × V => K z * (starRingEnd ℂ (g z.1) * g z.2)) (μ.prod μ) := by
  have hc : Integrable (fun p => starRingEnd ℂ (g p)) μ :=
    Complex.conjCLE.toContinuousLinearMap.integrable_comp hg
  exact (hc.mul_prod hg).bdd_mul hK hKC

/-- **Spectator packet far away.** Kernel K bounded and measurable, packet g integrable. For every
translation x the packet mean ∫∫ e^{i(p-q)·x} K(p,q) conj(g p) g(q) is an absolutely convergent
integral, and it tends to 0 as |x| → ∞. -/
theorem packet_kernel_mean_tendsto (μ : Measure V) [μ.IsAddHaarMeasure] (K : V × V → ℂ) (C : ℝ)
    (hK : AEStronglyMeasurable K (μ.prod μ)) (hKC : ∀ᵐ z ∂(μ.prod μ), ‖K z‖ ≤ C)
    (g : V → ℂ) (hg : Integrable g μ) :
    (∀ x : V, Integrable (fun z : V × V => Complex.exp (⟪z.1 - z.2, x⟫ * Complex.I)
        * (K z * (starRingEnd ℂ (g z.1) * g z.2))) (μ.prod μ)) ∧
    Tendsto (fun x : V => ∫ z, Complex.exp (⟪z.1 - z.2, x⟫ * Complex.I)
        * (K z * (starRingEnd ℂ (g z.1) * g z.2)) ∂(μ.prod μ)) (cocompact V) (𝓝 0) := by
  refine ⟨fun x => ?_, packet_mean_tendsto μ _⟩
  refine (packet_integrand_integrable μ K C hK hKC g hg).bdd_mul (c := 1) ?_ ?_
  · exact (Complex.continuous_exp.comp ((Complex.continuous_ofReal.comp
      ((continuous_fst.sub continuous_snd).inner continuous_const)).mul
        continuous_const)).aestronglyMeasurable
  · refine Eventually.of_forall fun z => ?_
    rw [Complex.norm_exp_ofReal_mul_I]

end FNE.PaperIISpectator
