import Mathlib.Analysis.Distribution.SchwartzSpace.Fourier
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.MeasureTheory.Group.Integral
open MeasureTheory Real
open scoped FourierTransform RealInnerProductSpace

/-!
# Paper II, Theorem 1: the window identity (Fourier side)

Session S031. For a real Schwartz window `g` on a finite-dimensional real inner product space,
the joint (position, momentum) integral of the Theorem 1 multiplier `w S(X, ξ)` against the
plane-wave character and the momentum weight `conj ĝ(P-ξ) ĝ(P'-ξ)` equals an explicit polynomial
multiplier in `r = (P+P')/2`, `d = P-P'` times the square of the window overlap
`∫ g(X)² e^{2πi⟨X,d⟩} dX` (`window_identity`). The window's second moments cancel exactly,
so the identity holds for every window, off shell, and for any finite set of directions.

Ingredients: Parseval with a modulation (`parseval_mod`), the Fourier transform of a line
derivative (`fourier_lineDeriv_apply`), the even-weight moment formula (`integral_aff3`), and the
centred window pair `Phi` (`x_wD`, `x_wV`, `xi_aff3`). Mathlib's Fourier convention
`𝓕 f(w) = ∫ e^{-2πi⟨v,w⟩} f(v) dv` puts a factor `1/(4π²)` on the derivative terms.
-/

noncomputable section

namespace FNE.PaperIIThm1Fourier
variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]
  [MeasurableSpace V] [BorelSpace V]

theorem parseval_mod (u v : SchwartzMap V ℂ) (d : V) :
    ∫ x, u x * v x * (𝐞 ⟪x, d⟫ : ℂ) = ∫ k, 𝓕 (u : V → ℂ) k * 𝓕 (v : V → ℂ) (-d - k) := by
  have hinv : ∀ x, v x = ∫ k, (𝐞 ⟪k, x⟫ : ℂ) * 𝓕 (v : V → ℂ) k := by
    intro x
    have := congrFun (v.continuous.fourierInv_fourier_eq (v.integrable (μ := volume))
      (by simpa [SchwartzMap.fourier_coe] using (𝓕 v).integrable)) x
    rw [← this, Real.fourierInv_eq]
    simp [Circle.smul_def]
  have hFv : Integrable (𝓕 (v : V → ℂ)) := by
    simpa [SchwartzMap.fourier_coe] using (𝓕 v).integrable
  have hprod : Integrable (Function.uncurry fun (x k : V) =>
      u x * (𝐞 ⟪x, d⟫ : ℂ) * ((𝐞 ⟪k, x⟫ : ℂ) * 𝓕 (v : V → ℂ) k)) (volume.prod volume) := by
    have h0 := (u.integrable (μ := volume)).mul_prod hFv
    refine h0.norm.mono' ?_ ?_
    · refine AEStronglyMeasurable.mul (AEStronglyMeasurable.mul ?_ ?_) (AEStronglyMeasurable.mul ?_ ?_)
      · exact (u.continuous.comp continuous_fst).aestronglyMeasurable
      · exact (by fun_prop : Continuous fun z : V × V => (𝐞 ⟪z.1, d⟫ : ℂ)).aestronglyMeasurable
      · exact (by fun_prop : Continuous fun z : V × V => (𝐞 ⟪z.2, z.1⟫ : ℂ)).aestronglyMeasurable
      · exact hFv.aestronglyMeasurable.comp_snd
    · refine Filter.Eventually.of_forall fun z => ?_
      obtain ⟨x, k⟩ := z
      simp only [Function.uncurry_apply_pair, norm_mul, Circle.norm_coe, mul_one, one_mul]
      exact le_rfl
  calc ∫ x, u x * v x * (𝐞 ⟪x, d⟫ : ℂ)
      = ∫ x, ∫ k, u x * (𝐞 ⟪x, d⟫ : ℂ) * ((𝐞 ⟪k, x⟫ : ℂ) * 𝓕 (v : V → ℂ) k) := by
        refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
        simp only
        rw [integral_const_mul, ← hinv]; ring
    _ = ∫ k, ∫ x, u x * (𝐞 ⟪x, d⟫ : ℂ) * ((𝐞 ⟪k, x⟫ : ℂ) * 𝓕 (v : V → ℂ) k) :=
        integral_integral_swap hprod
    _ = ∫ k, 𝓕 (v : V → ℂ) k * 𝓕 (u : V → ℂ) (-d - k) := by
        refine integral_congr_ae (Filter.Eventually.of_forall fun k => ?_)
        simp only
        rw [Real.fourier_eq (u : V → ℂ), ← integral_const_mul]
        refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
        simp only [Circle.smul_def, smul_eq_mul]
        have : (𝐞 ⟪x, d⟫ : ℂ) * 𝐞 ⟪k, x⟫ = 𝐞 (-⟪x, -d - k⟫) := by
          rw [← Circle.coe_mul, ← AddChar.map_add_eq_mul]
          congr 2
          simp only [inner_sub_right, inner_neg_right, real_inner_comm x k]; ring
        rw [← this]; ring
    _ = ∫ k, 𝓕 (u : V → ℂ) k * 𝓕 (v : V → ℂ) (-d - k) := by
        have h := integral_sub_left_eq_self
          (fun k => 𝓕 (u : V → ℂ) k * 𝓕 (v : V → ℂ) (-d - k)) (μ := volume) (-d)
        rw [← h]
        refine integral_congr_ae (Filter.Eventually.of_forall fun k => ?_)
        simp only [sub_sub_cancel]
        exact mul_comm _ _

open LineDeriv in
theorem fourier_lineDeriv_apply (f : SchwartzMap V ℂ) (m k : V) :
    𝓕 ((∂_{m} f : SchwartzMap V ℂ) : V → ℂ) k
      = (2 * π * Complex.I) * (⟪k, m⟫ : ℂ) * 𝓕 (f : V → ℂ) k := by
  have h := congrArg (fun F : SchwartzMap V ℂ => F k) (SchwartzMap.fourier_lineDerivOp_eq f m)
  have hg : (fun x : V => (⟪x, m⟫ : ℝ)).HasTemperateGrowth :=
    ((innerSL ℝ).flip m).hasTemperateGrowth
  rw [← SchwartzMap.fourier_coe]
  refine h.trans ?_
  rw [smul_apply, SchwartzMap.smulLeftCLM_apply_apply hg, SchwartzMap.fourier_coe]
  simp [smul_eq_mul]; ring

theorem conj_fourier_real (f : SchwartzMap V ℂ) (hf : ∀ x, (starRingEnd ℂ) (f x) = f x) (k : V) :
    (starRingEnd ℂ) (𝓕 (f : V → ℂ) k) = 𝓕 (f : V → ℂ) (-k) := by
  rw [Real.fourier_eq, Real.fourier_eq, ← integral_conj]
  refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
  simp only [Circle.smul_def, smul_eq_mul, map_mul, hf, inner_neg_right, neg_neg]
  congr 1
  rw [← Circle.coe_inv_eq_conj, ← AddChar.map_neg_eq_inv, neg_neg]

/-- Odd integrable functions integrate to zero. -/
theorem integral_odd_eq_zero {f : V → ℂ} (hf : ∀ x, f (-x) = -f x) : ∫ x, f x = 0 := by
  have h := integral_neg_eq_self f (volume : Measure V)
  simp only [hf, integral_neg] at h
  have : (2 : ℂ) * ∫ x, f x = 0 := by linear_combination -h
  simpa using this

section Moments
variable {Φ : V → ℂ}

/-- Products of affine functionals times a weight with three moments are integrable. -/
theorem integrable_affine_mul (hΦ : Integrable Φ) (h3 : Integrable fun η => (1 + ‖η‖) ^ 3 * ‖Φ η‖)
    {p : V → ℂ} (hp : Continuous p) (K : ℝ) (hb : ∀ η, ‖p η‖ ≤ K * (1 + ‖η‖) ^ 3) :
    Integrable fun η => p η * Φ η := by
  refine (h3.const_mul K).mono' (hp.aestronglyMeasurable.mul hΦ.aestronglyMeasurable) ?_
  refine Filter.Eventually.of_forall fun η => ?_
  rw [norm_mul, ← mul_assoc]
  exact mul_le_mul_of_nonneg_right (hb η) (norm_nonneg _)

theorem norm_affine_le (α : ℂ) (a η : V) :
    ‖α + (⟪η, a⟫ : ℂ)‖ ≤ (‖α‖ + ‖a‖) * (1 + ‖η‖) := by
  have h1 : ‖(⟪η, a⟫ : ℂ)‖ ≤ ‖η‖ * ‖a‖ := by
    rw [Complex.norm_real, Real.norm_eq_abs]; exact abs_real_inner_le_norm η a
  have := norm_add_le α (⟪η, a⟫ : ℂ)
  nlinarith [norm_nonneg α, norm_nonneg a, norm_nonneg η]

theorem continuous_affine (α : ℂ) (a : V) : Continuous fun η : V => α + (⟪η, a⟫ : ℂ) := by
  fun_prop

/-- Symmetrization against an even weight. -/
theorem integral_symm (hev : ∀ η, Φ (-η) = Φ η) (p : V → ℂ) (hp : Integrable fun η => p η * Φ η) :
    ∫ η, p η * Φ η = ∫ η, ((p η + p (-η)) / 2) * Φ η := by
  have hneg : ∫ η, p (-η) * Φ η = ∫ η, p η * Φ η := by
    have := integral_neg_eq_self (fun η => p η * Φ η) (volume : Measure V)
    simpa [hev] using this
  have hp' : Integrable fun η => p (-η) * Φ η := by
    have := hp.comp_neg (μ := volume)
    simpa [Function.comp_def, hev] using this
  have : (fun η => ((p η + p (-η)) / 2) * Φ η)
      = fun η => (1 / 2 : ℂ) * (p η * Φ η + p (-η) * Φ η) := by
    funext η; ring
  rw [this, integral_const_mul, integral_add hp hp', hneg]; ring

theorem integral_inner_mul_odd (hev : ∀ η, Φ (-η) = Φ η) (a : V) :
    ∫ η, (⟪η, a⟫ : ℂ) * Φ η = 0 :=
  integral_odd_eq_zero fun η => by simp [hev, inner_neg_left]

theorem integrable_aff3 (hΦ : Integrable Φ) (h3 : Integrable fun η => (1 + ‖η‖) ^ 3 * ‖Φ η‖)
    (α β γ : ℂ) (a b c : V) :
    Integrable fun η => (α + (⟪η, a⟫ : ℂ)) * (β + ⟪η, b⟫) * (γ + ⟪η, c⟫) * Φ η := by
  refine integrable_affine_mul hΦ h3 (by fun_prop)
    ((‖α‖ + ‖a‖) * (‖β‖ + ‖b‖) * (‖γ‖ + ‖c‖)) fun η => ?_
  rw [norm_mul, norm_mul]
  have h1 := norm_affine_le α a η
  have h2 := norm_affine_le β b η
  have h3' := norm_affine_le γ c η
  have := mul_le_mul (mul_le_mul h1 h2 (norm_nonneg _) (by positivity)) h3' (norm_nonneg _)
    (by positivity)
  calc _ ≤ _ := this
    _ = _ := by ring

/-- Second moment form. -/
def mom2 (Φ : V → ℂ) (a b : V) : ℂ := ∫ η, (⟪η, a⟫ : ℂ) * ⟪η, b⟫ * Φ η

/-- Third-order moment formula for an even weight: odd moments drop out. -/
theorem integral_aff3 (hΦ : Integrable Φ) (h3 : Integrable fun η => (1 + ‖η‖) ^ 3 * ‖Φ η‖)
    (hev : ∀ η, Φ (-η) = Φ η) (α β γ : ℂ) (a b c : V) :
    ∫ η, (α + (⟪η, a⟫ : ℂ)) * (β + ⟪η, b⟫) * (γ + ⟪η, c⟫) * Φ η
      = α * β * γ * (∫ η, Φ η) + α * mom2 Φ b c + β * mom2 Φ a c + γ * mom2 Φ a b := by
  have hI := integrable_aff3 hΦ h3 α β γ a b c
  rw [show (fun η => (α + (⟪η, a⟫ : ℂ)) * (β + ⟪η, b⟫) * (γ + ⟪η, c⟫) * Φ η)
      = fun η => ((α + (⟪η, a⟫ : ℂ)) * (β + ⟪η, b⟫) * (γ + ⟪η, c⟫)) * Φ η from by
        funext η; ring] at hI ⊢
  rw [integral_symm hev _ hI]
  have hpt : ∀ η : V, (((α + (⟪η, a⟫ : ℂ)) * (β + ⟪η, b⟫) * (γ + ⟪η, c⟫)
      + (α + (⟪-η, a⟫ : ℂ)) * (β + ⟪-η, b⟫) * (γ + ⟪-η, c⟫)) / 2) * Φ η
      = α * β * γ * Φ η + α * ((⟪η, b⟫ : ℂ) * ⟪η, c⟫ * Φ η)
        + β * ((⟪η, a⟫ : ℂ) * ⟪η, c⟫ * Φ η) + γ * ((⟪η, a⟫ : ℂ) * ⟪η, b⟫ * Φ η) := by
    intro η; simp only [inner_neg_left, Complex.ofReal_neg]; ring
  simp_rw [hpt]
  have i2 : ∀ x y : V, Integrable fun η => (⟪η, x⟫ : ℂ) * ⟪η, y⟫ * Φ η := by
    intro x y
    have := integrable_aff3 hΦ h3 0 0 1 x y 0
    simpa using this
  have j1 : Integrable fun η => α * β * γ * Φ η := hΦ.const_mul _
  have j2 : Integrable fun η => α * ((⟪η, b⟫ : ℂ) * ⟪η, c⟫ * Φ η) := (i2 b c).const_mul _
  have j3 : Integrable fun η => β * ((⟪η, a⟫ : ℂ) * ⟪η, c⟫ * Φ η) := (i2 a c).const_mul _
  have j4 : Integrable fun η => γ * ((⟪η, a⟫ : ℂ) * ⟪η, b⟫ * Φ η) := (i2 a b).const_mul _
  have j12 : Integrable fun η => α * β * γ * Φ η + α * ((⟪η, b⟫ : ℂ) * ⟪η, c⟫ * Φ η) := j1.add j2
  have j123 : Integrable fun η => α * β * γ * Φ η + α * ((⟪η, b⟫ : ℂ) * ⟪η, c⟫ * Φ η)
      + β * ((⟪η, a⟫ : ℂ) * ⟪η, c⟫ * Φ η) := j12.add j3
  rw [integral_add j123 j4, integral_add j12 j3, integral_add j1 j2]
  simp only [integral_const_mul, mom2]

end Moments

section Window

/-- (1 + |x|)^3 |f x| is integrable for Schwartz f. -/
theorem integrable_one_add_pow3 (f : SchwartzMap V ℂ) :
    Integrable fun x : V => (1 + ‖x‖) ^ 3 * ‖f x‖ := by
  have h0 := f.integrable_pow_mul (volume : Measure V) 0
  have h1 := f.integrable_pow_mul (volume : Measure V) 1
  have h2 := f.integrable_pow_mul (volume : Measure V) 2
  have h3 := f.integrable_pow_mul (volume : Measure V) 3
  have := ((h0.add (h1.const_mul 3)).add (h2.const_mul 3)).add h3
  refine this.congr (Filter.Eventually.of_forall fun x => ?_)
  simp only [Pi.add_apply]; ring

/-- The window pair weight. -/
def Phi (G : V → ℂ) (d : V) (η : V) : ℂ := G (η - (1 / 2 : ℝ) • d) * G (-η - (1 / 2 : ℝ) • d)

theorem Phi_even (G : V → ℂ) (d η : V) : Phi G d (-η) = Phi G d η := by
  simp only [Phi, neg_neg]; ring

theorem Phi_integrable (f : SchwartzMap V ℂ) (d : V) :
    Integrable (Phi (f : V → ℂ) d) ∧
      Integrable fun η => (1 + ‖η‖) ^ 3 * ‖Phi (f : V → ℂ) d η‖ := by
  set c : V := (1 / 2 : ℝ) • d
  set B := SchwartzMap.seminorm ℝ 0 0 f
  have hB : ∀ x, ‖f x‖ ≤ B := fun x => SchwartzMap.norm_le_seminorm ℝ f x
  have hB0 : 0 ≤ B := (norm_nonneg _).trans (hB 0)
  have hmeas : AEStronglyMeasurable (Phi (f : V → ℂ) d) := by
    unfold Phi; exact (by fun_prop : Continuous fun η => f (η - c) * f (-η - c)).aestronglyMeasurable
  have ht := (integrable_one_add_pow3 f).comp_sub_right c
  have key : Integrable fun η => (B * (1 + ‖c‖) ^ 3) * ((1 + ‖η - c‖) ^ 3 * ‖f (η - c)‖) :=
    ht.const_mul _
  have hle : ∀ η : V, (1 + ‖η‖) ^ 3 ≤ (1 + ‖c‖) ^ 3 * (1 + ‖η - c‖) ^ 3 := by
    intro η
    rw [← mul_pow]
    have : ‖η‖ ≤ ‖η - c‖ + ‖c‖ := by
      calc ‖η‖ = ‖(η - c) + c‖ := by rw [sub_add_cancel]
        _ ≤ _ := norm_add_le _ _
    exact pow_le_pow_left₀ (by positivity) (by nlinarith [norm_nonneg c, norm_nonneg (η - c)]) 3
  have hb : ∀ η : V, (1 + ‖η‖) ^ 3 * ‖Phi (f : V → ℂ) d η‖
      ≤ (B * (1 + ‖c‖) ^ 3) * ((1 + ‖η - c‖) ^ 3 * ‖f (η - c)‖) := by
    intro η
    simp only [Phi, norm_mul]
    have h1 := hle η
    have h2 := hB (-η - c)
    have : (1 + ‖η‖) ^ 3 * (‖f (η - c)‖ * ‖f (-η - c)‖)
        ≤ ((1 + ‖c‖) ^ 3 * (1 + ‖η - c‖) ^ 3) * (‖f (η - c)‖ * B) :=
      mul_le_mul h1 (mul_le_mul_of_nonneg_left h2 (norm_nonneg _)) (by positivity) (by positivity)
    nlinarith [this]
  refine ⟨?_, ?_⟩
  · refine key.mono' hmeas (Filter.Eventually.of_forall fun η => ?_)
    have h := hb η
    have : ‖Phi (f : V → ℂ) d η‖ ≤ (1 + ‖η‖) ^ 3 * ‖Phi (f : V → ℂ) d η‖ := by
      have : (1 : ℝ) ≤ (1 + ‖η‖) ^ 3 := one_le_pow₀ (by linarith [norm_nonneg η])
      nlinarith [norm_nonneg (Phi (f : V → ℂ) d η)]
    linarith
  · refine key.mono' ?_ (Filter.Eventually.of_forall fun η => ?_)
    · exact ((by fun_prop : Continuous fun η : V => (1 + ‖η‖) ^ 3).aestronglyMeasurable.mul
        hmeas.norm)
    · rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]; exact hb η

/-- Parseval with modulation in centred form. -/
theorem parseval_centred (u v : SchwartzMap V ℂ) (d : V) :
    ∫ x, u x * v x * (𝐞 ⟪x, d⟫ : ℂ)
      = ∫ η, 𝓕 (u : V → ℂ) (η - (1 / 2 : ℝ) • d) * 𝓕 (v : V → ℂ) (-η - (1 / 2 : ℝ) • d) := by
  rw [parseval_mod]
  rw [← integral_sub_right_eq_self
    (fun k => 𝓕 (u : V → ℂ) k * 𝓕 (v : V → ℂ) (-d - k)) (μ := volume) ((1 / 2 : ℝ) • d)]
  obtain ⟨c, hc⟩ : ∃ c : V, c = (1 / 2 : ℝ) • d := ⟨_, rfl⟩
  have hd : d = c + c := by
    rw [hc, ← add_smul]; norm_num
  rw [← hc]
  refine integral_congr_ae (Filter.Eventually.of_forall fun η => ?_)
  have : -d - (η - c) = -η - c := by
    rw [hd]; abel
  simp only [this]

end Window

section Pieces
open LineDeriv

variable (g : SchwartzMap V ℂ)

/-- ξ-side: the window overlap product is the pair weight, recentred. -/
theorem xi_side (hg : ∀ x, (starRingEnd ℂ) (g x) = g x) (p : V → ℂ) (P P' : V) :
    ∫ ξ, p ξ * ((starRingEnd ℂ) (𝓕 (g : V → ℂ) (P - ξ)) * 𝓕 (g : V → ℂ) (P' - ξ))
      = ∫ η, p (η + (1 / 2 : ℝ) • (P + P')) * Phi (𝓕 (g : V → ℂ)) (P - P') η := by
  rw [← integral_add_right_eq_self
    (fun ξ => p ξ * ((starRingEnd ℂ) (𝓕 (g : V → ℂ) (P - ξ)) * 𝓕 (g : V → ℂ) (P' - ξ)))
    (μ := volume) ((1 / 2 : ℝ) • (P + P'))]
  refine integral_congr_ae (Filter.Eventually.of_forall fun η => ?_)
  simp only [Phi, conj_fourier_real g hg]
  obtain ⟨A, hA⟩ : ∃ A : V, A = (1 / 2 : ℝ) • P := ⟨_, rfl⟩
  obtain ⟨B, hB⟩ : ∃ B : V, B = (1 / 2 : ℝ) • P' := ⟨_, rfl⟩
  have hP : P = A + A := by rw [hA, ← add_smul]; norm_num
  have hP' : P' = B + B := by rw [hB, ← add_smul]; norm_num
  have hs : (1 / 2 : ℝ) • (P + P') = A + B := by rw [smul_add, ← hA, ← hB]
  have hd : (1 / 2 : ℝ) • (P - P') = A - B := by rw [smul_sub, ← hA, ← hB]
  have h1 : -(P - (η + (1 / 2 : ℝ) • (P + P'))) = η - (1 / 2 : ℝ) • (P - P') := by
    rw [hs, hd, hP]; abel
  have h2 : P' - (η + (1 / 2 : ℝ) • (P + P')) = -η - (1 / 2 : ℝ) • (P - P') := by
    rw [hs, hd, hP']; abel
  rw [h1, h2]

/-- X-side, two first derivatives. -/
theorem x_side_dd (a b d : V) :
    ∫ x, (∂_{a} g) x * (∂_{b} g) x * (𝐞 ⟪x, d⟫ : ℂ)
      = -(4 * π ^ 2 : ℂ) * ∫ η, (-(⟪(1 / 2 : ℝ) • d, a⟫ : ℂ) + ⟪η, a⟫)
          * (-(⟪(1 / 2 : ℝ) • d, b⟫ : ℂ) + ⟪η, -b⟫) * (1 + ⟪η, (0 : V)⟫)
          * Phi (𝓕 (g : V → ℂ)) d η := by
  rw [parseval_centred, ← integral_const_mul]
  refine integral_congr_ae (Filter.Eventually.of_forall fun η => ?_)
  simp only [fourier_lineDeriv_apply, Phi, inner_sub_left, inner_neg_left, inner_neg_right,
    inner_zero_right, Complex.ofReal_sub, Complex.ofReal_neg, Complex.ofReal_zero]
  have hI : Complex.I ^ 2 = -1 := Complex.I_sq
  linear_combination (4 * (π : ℂ) ^ 2 * (⟪η, a⟫ - ⟪(1 / 2 : ℝ) • d, a⟫ : ℂ)
    * (-⟪η, b⟫ - ⟪(1 / 2 : ℝ) • d, b⟫ : ℂ)
    * 𝓕 (g : V → ℂ) (η - (1 / 2 : ℝ) • d) * 𝓕 (g : V → ℂ) (-η - (1 / 2 : ℝ) • d)) * hI

/-- X-side, function times second derivative. -/
theorem x_side_0dd (a b d : V) :
    ∫ x, g x * (∂_{a} (∂_{b} g)) x * (𝐞 ⟪x, d⟫ : ℂ)
      = -(4 * π ^ 2 : ℂ) * ∫ η, (-(⟪(1 / 2 : ℝ) • d, a⟫ : ℂ) + ⟪η, -a⟫)
          * (-(⟪(1 / 2 : ℝ) • d, b⟫ : ℂ) + ⟪η, -b⟫) * (1 + ⟪η, (0 : V)⟫)
          * Phi (𝓕 (g : V → ℂ)) d η := by
  rw [parseval_centred, ← integral_const_mul]
  refine integral_congr_ae (Filter.Eventually.of_forall fun η => ?_)
  simp only [fourier_lineDeriv_apply, Phi, inner_sub_left, inner_neg_left, inner_neg_right,
    inner_zero_right, Complex.ofReal_sub, Complex.ofReal_neg, Complex.ofReal_zero]
  have hI : Complex.I ^ 2 = -1 := Complex.I_sq
  linear_combination (4 * (π : ℂ) ^ 2 * (-⟪η, a⟫ - ⟪(1 / 2 : ℝ) • d, a⟫ : ℂ)
    * (-⟪η, b⟫ - ⟪(1 / 2 : ℝ) • d, b⟫ : ℂ)
    * 𝓕 (g : V → ℂ) (η - (1 / 2 : ℝ) • d) * 𝓕 (g : V → ℂ) (-η - (1 / 2 : ℝ) • d)) * hI

/-- X-side, no derivatives. -/
theorem x_side_00 (d : V) :
    ∫ x, g x * g x * (𝐞 ⟪x, d⟫ : ℂ) = ∫ η, Phi (𝓕 (g : V → ℂ)) d η := by
  rw [parseval_centred]; rfl

end Pieces

section Assemble
open LineDeriv

theorem mom2_zero_right (Φ : V → ℂ) (a : V) : mom2 Φ a 0 = 0 := by simp [mom2]
theorem mom2_neg_right (Φ : V → ℂ) (a b : V) : mom2 Φ a (-b) = -mom2 Φ a b := by
  simp only [mom2, inner_neg_right, Complex.ofReal_neg, ← integral_neg]
  congr 1; funext η; ring
theorem mom2_neg_left (Φ : V → ℂ) (a b : V) : mom2 Φ (-a) b = -mom2 Φ a b := by
  simp only [mom2, inner_neg_right, Complex.ofReal_neg, ← integral_neg]
  congr 1; funext η; ring

/-- Schwartz products against a character are integrable. -/
theorem integrable_mul_char (u v : SchwartzMap V ℂ) (d : V) :
    Integrable fun x => u x * v x * (𝐞 ⟪x, d⟫ : ℂ) := by
  refine ((u.integrable (μ := volume)).norm.const_mul (SchwartzMap.seminorm ℝ 0 0 v)).mono'
    (by fun_prop : Continuous fun x => u x * v x * (𝐞 ⟪x, d⟫ : ℂ)).aestronglyMeasurable ?_
  refine Filter.Eventually.of_forall fun x => ?_
  rw [norm_mul, norm_mul, Circle.norm_coe, mul_one, mul_comm]
  exact mul_le_mul_of_nonneg_right (SchwartzMap.norm_le_seminorm ℝ v x) (norm_nonneg _)

variable (g : SchwartzMap V ℂ)

/-- w D_ab, with w = g^2 (equals -∂_a ∂_b w for real g). -/
def wD (a b : V) (x : V) : ℂ := -2 * ((∂_{a} g) x * (∂_{b} g) x + g x * (∂_{a} (∂_{b} g)) x)
/-- w V_ab = (g_a g_b - g g_ab)/2. -/
def wV (a b : V) (x : V) : ℂ := ((∂_{a} g) x * (∂_{b} g) x - g x * (∂_{a} (∂_{b} g)) x) / 2

theorem x_wD (a b d : V) :
    ∫ x, wD g a b x * (𝐞 ⟪x, d⟫ : ℂ) = (4 * π ^ 2 : ℂ) * (⟪d, a⟫ * ⟪d, b⟫ : ℂ)
      * ∫ η, Phi (𝓕 (g : V → ℂ)) d η := by
  obtain ⟨h1, h3⟩ := Phi_integrable (𝓕 g) d
  rw [SchwartzMap.fourier_coe] at h1 h3
  have hev := Phi_even (𝓕 (g : V → ℂ)) d
  have e1 := x_side_dd g a b d
  have e2 := x_side_0dd g a b d
  rw [integral_aff3 h1 h3 hev] at e1 e2
  have i1 := integrable_mul_char (∂_{a} g) (∂_{b} g) d
  have i2 := integrable_mul_char g (∂_{a} (∂_{b} g)) d
  have : (fun x => wD g a b x * (𝐞 ⟪x, d⟫ : ℂ))
      = fun x => (-2 : ℂ) * ((∂_{a} g) x * (∂_{b} g) x * (𝐞 ⟪x, d⟫ : ℂ)
        + g x * (∂_{a} (∂_{b} g)) x * (𝐞 ⟪x, d⟫ : ℂ)) := by
    funext x; simp only [wD]; ring
  rw [this, integral_const_mul, integral_add i1 i2, e1, e2]
  simp only [mom2_zero_right, mom2_neg_right, mom2_neg_left, inner_smul_left,
    RCLike.conj_to_real, Complex.ofReal_mul, neg_neg]
  push_cast
  ring

theorem x_wV (a b d : V) :
    ∫ x, wV g a b x * (𝐞 ⟪x, d⟫ : ℂ) = (4 * π ^ 2 : ℂ) * mom2 (Phi (𝓕 (g : V → ℂ)) d) a b := by
  obtain ⟨h1, h3⟩ := Phi_integrable (𝓕 g) d
  rw [SchwartzMap.fourier_coe] at h1 h3
  have hev := Phi_even (𝓕 (g : V → ℂ)) d
  have e1 := x_side_dd g a b d
  have e2 := x_side_0dd g a b d
  rw [integral_aff3 h1 h3 hev] at e1 e2
  have i1 := integrable_mul_char (∂_{a} g) (∂_{b} g) d
  have i2 := integrable_mul_char g (∂_{a} (∂_{b} g)) d
  have : (fun x => wV g a b x * (𝐞 ⟪x, d⟫ : ℂ))
      = fun x => (1 / 2 : ℂ) * ((∂_{a} g) x * (∂_{b} g) x * (𝐞 ⟪x, d⟫ : ℂ)
        - g x * (∂_{a} (∂_{b} g)) x * (𝐞 ⟪x, d⟫ : ℂ)) := by
    funext x; simp only [wV]; ring
  rw [this, integral_const_mul, integral_sub i1 i2, e1, e2]
  simp only [mom2_zero_right, mom2_neg_right, mom2_neg_left, neg_neg]
  ring

end Assemble

section Final
open LineDeriv
variable (g : SchwartzMap V ℂ)

theorem integrable_wD (a b d : V) : Integrable fun x => wD g a b x * (𝐞 ⟪x, d⟫ : ℂ) := by
  have i1 := integrable_mul_char (∂_{a} g) (∂_{b} g) d
  have i2 := integrable_mul_char g (∂_{a} (∂_{b} g)) d
  refine ((i1.add i2).const_mul (-2 : ℂ)).congr (Filter.Eventually.of_forall fun x => ?_)
  simp only [wD, Pi.add_apply]; ring

theorem integrable_wV (a b d : V) : Integrable fun x => wV g a b x * (𝐞 ⟪x, d⟫ : ℂ) := by
  have i1 := integrable_mul_char (∂_{a} g) (∂_{b} g) d
  have i2 := integrable_mul_char g (∂_{a} (∂_{b} g)) d
  refine ((i1.sub i2).const_mul (1 / 2 : ℂ)).congr (Filter.Eventually.of_forall fun x => ?_)
  simp only [wV, Pi.sub_apply]; ring

/-- The momentum-side weight conj(ĝ(P-ξ)) ĝ(P'-ξ). -/
def Wxi (P P' ξ : V) : ℂ :=
  (starRingEnd ℂ) (𝓕 (g : V → ℂ) (P - ξ)) * 𝓕 (g : V → ℂ) (P' - ξ)

theorem Wxi_eq (hg : ∀ x, (starRingEnd ℂ) (g x) = g x) (P P' ξ : V) :
    Wxi g P P' ξ = Phi (𝓕 (g : V → ℂ)) (P - P') (ξ - (1 / 2 : ℝ) • (P + P')) := by
  simp only [Wxi, Phi, conj_fourier_real g hg]
  obtain ⟨A, hA⟩ : ∃ A : V, A = (1 / 2 : ℝ) • P := ⟨_, rfl⟩
  obtain ⟨B, hB⟩ : ∃ B : V, B = (1 / 2 : ℝ) • P' := ⟨_, rfl⟩
  have hP : P = A + A := by rw [hA, ← add_smul]; norm_num
  have hP' : P' = B + B := by rw [hB, ← add_smul]; norm_num
  have hs : (1 / 2 : ℝ) • (P + P') = A + B := by rw [smul_add, ← hA, ← hB]
  have hd : (1 / 2 : ℝ) • (P - P') = A - B := by rw [smul_sub, ← hA, ← hB]
  have h1 : -(P - ξ) = ξ - (1 / 2 : ℝ) • (P + P') - (1 / 2 : ℝ) • (P - P') := by
    rw [hs, hd, hP]; abel
  have h2 : P' - ξ = -(ξ - (1 / 2 : ℝ) • (P + P')) - (1 / 2 : ℝ) • (P - P') := by
    rw [hs, hd, hP']; abel
  rw [h1, h2]

theorem xi_aff3 (hg : ∀ x, (starRingEnd ℂ) (g x) = g x) (P P' : V) (α β γ : ℂ) (a b c : V) :
    Integrable (fun ξ => (α + (⟪ξ, a⟫ : ℂ)) * (β + ⟪ξ, b⟫) * (γ + ⟪ξ, c⟫) * Wxi g P P' ξ) ∧
    ∫ ξ, (α + (⟪ξ, a⟫ : ℂ)) * (β + ⟪ξ, b⟫) * (γ + ⟪ξ, c⟫) * Wxi g P P' ξ
      = (α + ⟪(1 / 2 : ℝ) • (P + P'), a⟫) * (β + ⟪(1 / 2 : ℝ) • (P + P'), b⟫)
          * (γ + ⟪(1 / 2 : ℝ) • (P + P'), c⟫) * (∫ η, Phi (𝓕 (g : V → ℂ)) (P - P') η)
        + (α + ⟪(1 / 2 : ℝ) • (P + P'), a⟫) * mom2 (Phi (𝓕 (g : V → ℂ)) (P - P')) b c
        + (β + ⟪(1 / 2 : ℝ) • (P + P'), b⟫) * mom2 (Phi (𝓕 (g : V → ℂ)) (P - P')) a c
        + (γ + ⟪(1 / 2 : ℝ) • (P + P'), c⟫) * mom2 (Phi (𝓕 (g : V → ℂ)) (P - P')) a b := by
  obtain ⟨h1, h3⟩ := Phi_integrable (𝓕 g) (P - P')
  rw [SchwartzMap.fourier_coe] at h1 h3
  have hev := Phi_even (𝓕 (g : V → ℂ)) (P - P')
  obtain ⟨r, hr⟩ : ∃ r : V, r = (1 / 2 : ℝ) • (P + P') := ⟨_, rfl⟩
  rw [← hr]
  obtain ⟨F, hF⟩ : ∃ F : V → ℂ, F = fun η => (α + (⟪r, a⟫ : ℂ) + ⟪η, a⟫) * (β + ⟪r, b⟫ + ⟪η, b⟫)
      * (γ + ⟪r, c⟫ + ⟪η, c⟫) * Phi (𝓕 (g : V → ℂ)) (P - P') η := ⟨_, rfl⟩
  have key : ∀ ξ, (α + (⟪ξ, a⟫ : ℂ)) * (β + ⟪ξ, b⟫) * (γ + ⟪ξ, c⟫) * Wxi g P P' ξ = F (ξ - r) := by
    intro ξ
    rw [Wxi_eq g hg, ← hr, hF]
    simp only [inner_sub_left, Complex.ofReal_sub]
    ring
  have hFi : Integrable F := by rw [hF]; exact integrable_aff3 h1 h3 _ _ _ a b c
  refine ⟨(hFi.comp_sub_right r).congr (Filter.Eventually.of_forall fun ξ => (key ξ).symm), ?_⟩
  rw [integral_congr_ae (Filter.Eventually.of_forall key),
    integral_sub_right_eq_self (μ := volume) F r, hF, integral_aff3 h1 h3 hev]

theorem xi_lin (hg : ∀ x, (starRingEnd ℂ) (g x) = g x) (P P' a : V) :
    Integrable (fun ξ => (⟪ξ, a⟫ : ℂ) * Wxi g P P' ξ) ∧
    ∫ ξ, (⟪ξ, a⟫ : ℂ) * Wxi g P P' ξ
      = ⟪(1 / 2 : ℝ) • (P + P'), a⟫ * ∫ η, Phi (𝓕 (g : V → ℂ)) (P - P') η := by
  obtain ⟨hi, he⟩ := xi_aff3 g hg P P' 0 1 1 a 0 0
  simp only [inner_zero_right, Complex.ofReal_zero, add_zero, zero_add, mul_one,
    mom2_zero_right, mul_zero] at hi he
  exact ⟨hi, he⟩

theorem xi_cub (hg : ∀ x, (starRingEnd ℂ) (g x) = g x) (P P' a b : V) :
    Integrable (fun ξ => (⟪ξ, a⟫ : ℂ) * ⟪ξ, b⟫ * ⟪ξ, b⟫ * Wxi g P P' ξ) ∧
    ∫ ξ, (⟪ξ, a⟫ : ℂ) * ⟪ξ, b⟫ * ⟪ξ, b⟫ * Wxi g P P' ξ
      = ⟪(1 / 2 : ℝ) • (P + P'), a⟫ * ⟪(1 / 2 : ℝ) • (P + P'), b⟫ * ⟪(1 / 2 : ℝ) • (P + P'), b⟫
          * (∫ η, Phi (𝓕 (g : V → ℂ)) (P - P') η)
        + ⟪(1 / 2 : ℝ) • (P + P'), a⟫ * mom2 (Phi (𝓕 (g : V → ℂ)) (P - P')) b b
        + ⟪(1 / 2 : ℝ) • (P + P'), b⟫ * mom2 (Phi (𝓕 (g : V → ℂ)) (P - P')) a b
        + ⟪(1 / 2 : ℝ) • (P + P'), b⟫ * mom2 (Phi (𝓕 (g : V → ℂ)) (P - P')) a b := by
  obtain ⟨hi, he⟩ := xi_aff3 g hg P P' 0 0 0 a b b
  simp only [zero_add] at hi he
  exact ⟨hi, he⟩

end Final

section Identity
open LineDeriv
variable (g : SchwartzMap V ℂ)

/-- The window multiplier `w S(X, ξ)` of Paper II, Theorem 1, written out term by term:
`ξ_e (L(ξ) + Σ c_i (D_ii/4 - V_ii)) - Σ c_i ξ_i (D_ei/2 + 2 V_ei)` with `L = μ0 + Σ c_i ξ_i²`,
the `D` and `V` terms carrying Mathlib's `1/(4π²)` Fourier normalisation. -/
def wS {ι : Type*} (s : Finset ι) (c : ι → ℝ) (b : ι → V) (be : V) (μ0 : ℝ) (x ξ : V) : ℂ :=
  (μ0 : ℂ) * ⟪ξ, be⟫ * (g x * g x)
  + ∑ i ∈ s, (c i : ℂ) * ((⟪ξ, be⟫ : ℂ) * ⟪ξ, b i⟫ * ⟪ξ, b i⟫ * (g x * g x)
      + ⟪ξ, be⟫ * ((wD g (b i) (b i) x / 4 - wV g (b i) (b i) x) / (4 * π ^ 2 : ℂ))
      - ⟪ξ, b i⟫ * ((wD g be (b i) x / 2 + 2 * wV g be (b i) x) / (4 * π ^ 2 : ℂ)))

theorem x_XA (a d : V) :
    ∫ x, (wD g a a x / 4 - wV g a a x) / (4 * π ^ 2 : ℂ) * (𝐞 ⟪x, d⟫ : ℂ)
      = ⟪d, a⟫ * ⟪d, a⟫ * (∫ η, Phi (𝓕 (g : V → ℂ)) d η) / 4
        - mom2 (Phi (𝓕 (g : V → ℂ)) d) a a := by
  have hπ : (π : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr Real.pi_ne_zero
  have e : (fun x => (wD g a a x / 4 - wV g a a x) / (4 * π ^ 2 : ℂ) * (𝐞 ⟪x, d⟫ : ℂ))
      = fun x => (1 / (16 * π ^ 2 : ℂ)) * (wD g a a x * (𝐞 ⟪x, d⟫ : ℂ))
        - (1 / (4 * π ^ 2 : ℂ)) * (wV g a a x * (𝐞 ⟪x, d⟫ : ℂ)) := by
    funext x; field_simp; ring
  rw [e, integral_sub ((integrable_wD g a a d).const_mul _) ((integrable_wV g a a d).const_mul _),
    integral_const_mul, integral_const_mul, x_wD, x_wV]
  field_simp; ring

theorem x_XB (a e d : V) :
    ∫ x, (wD g e a x / 2 + 2 * wV g e a x) / (4 * π ^ 2 : ℂ) * (𝐞 ⟪x, d⟫ : ℂ)
      = ⟪d, e⟫ * ⟪d, a⟫ * (∫ η, Phi (𝓕 (g : V → ℂ)) d η) / 2
        + 2 * mom2 (Phi (𝓕 (g : V → ℂ)) d) e a := by
  have hπ : (π : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr Real.pi_ne_zero
  have e' : (fun x => (wD g e a x / 2 + 2 * wV g e a x) / (4 * π ^ 2 : ℂ) * (𝐞 ⟪x, d⟫ : ℂ))
      = fun x => (1 / (8 * π ^ 2 : ℂ)) * (wD g e a x * (𝐞 ⟪x, d⟫ : ℂ))
        + (1 / (2 * π ^ 2 : ℂ)) * (wV g e a x * (𝐞 ⟪x, d⟫ : ℂ)) := by
    funext x; field_simp; ring
  rw [e', integral_add ((integrable_wD g e a d).const_mul _) ((integrable_wV g e a d).const_mul _),
    integral_const_mul, integral_const_mul, x_wD, x_wV]
  field_simp; ring

theorem integrable_XA (a d : V) :
    Integrable fun x => (wD g a a x / 4 - wV g a a x) / (4 * π ^ 2 : ℂ) * (𝐞 ⟪x, d⟫ : ℂ) := by
  refine ((((integrable_wD g a a d).div_const 4).sub (integrable_wV g a a d)).div_const
    (4 * π ^ 2 : ℂ)).congr (Filter.Eventually.of_forall fun x => ?_)
  simp only [Pi.sub_apply]; ring

theorem integrable_XB (a e d : V) :
    Integrable fun x => (wD g e a x / 2 + 2 * wV g e a x) / (4 * π ^ 2 : ℂ) * (𝐞 ⟪x, d⟫ : ℂ) := by
  refine ((((integrable_wD g e a d).div_const 2).add ((integrable_wV g e a d).const_mul 2)).div_const
    (4 * π ^ 2 : ℂ)).congr (Filter.Eventually.of_forall fun x => ?_)
  simp only [Pi.add_apply]; ring

/-- **Window identity (Paper II, Theorem 1, analytic core).** For a real Schwartz window `g`,
the joint `(X, ξ)` integral of the multiplier `w S` against the character `e^{2πi⟨X, P-P'⟩}` and
the momentum weight `conj ĝ(P-ξ) ĝ(P'-ξ)` factorises as a polynomial multiplier in
`r = (P+P')/2`, `d = P-P'` times the square of the window overlap `∫ g² e^{2πi⟨X,d⟩}`.
All second moments of the window cancel. -/
theorem window_identity (hg : ∀ x, (starRingEnd ℂ) (g x) = g x) {ι : Type*} (s : Finset ι)
    (c : ι → ℝ) (b : ι → V) (be : V) (μ0 : ℝ) (P P' : V) :
    ∫ z : V × V, wS g s c b be μ0 z.1 z.2 * (𝐞 ⟪z.1, P - P'⟫ : ℂ) * Wxi g P P' z.2
        ∂(volume.prod volume)
      = ((μ0 : ℂ) * ⟪(1 / 2 : ℝ) • (P + P'), be⟫
          + ∑ i ∈ s, (c i : ℂ) * ((⟪(1 / 2 : ℝ) • (P + P'), be⟫ : ℂ)
              * ⟪(1 / 2 : ℝ) • (P + P'), b i⟫ * ⟪(1 / 2 : ℝ) • (P + P'), b i⟫
            + 1 / 4 * ⟪(1 / 2 : ℝ) • (P + P'), be⟫ * ⟪P - P', b i⟫ * ⟪P - P', b i⟫
            - 1 / 2 * ⟪P - P', be⟫ * ⟪(1 / 2 : ℝ) • (P + P'), b i⟫ * ⟪P - P', b i⟫))
        * (∫ x, g x * g x * (𝐞 ⟪x, P - P'⟫ : ℂ)) ^ 2 := by
  obtain ⟨X0, hX0⟩ : ∃ f : V → ℂ, f = fun x => g x * g x * (𝐞 ⟪x, P - P'⟫ : ℂ) := ⟨_, rfl⟩
  obtain ⟨XA, hXA⟩ : ∃ f : ι → V → ℂ, f = fun i x =>
      (wD g (b i) (b i) x / 4 - wV g (b i) (b i) x) / (4 * π ^ 2 : ℂ) * (𝐞 ⟪x, P - P'⟫ : ℂ) :=
    ⟨_, rfl⟩
  obtain ⟨XB, hXB⟩ : ∃ f : ι → V → ℂ, f = fun i x =>
      (wD g be (b i) x / 2 + 2 * wV g be (b i) x) / (4 * π ^ 2 : ℂ) * (𝐞 ⟪x, P - P'⟫ : ℂ) :=
    ⟨_, rfl⟩
  obtain ⟨Y1, hY1⟩ : ∃ f : V → ℂ, f = fun ξ => (⟪ξ, be⟫ : ℂ) * Wxi g P P' ξ := ⟨_, rfl⟩
  obtain ⟨Y3, hY3⟩ : ∃ f : ι → V → ℂ,
      f = fun i ξ => (⟪ξ, be⟫ : ℂ) * ⟪ξ, b i⟫ * ⟪ξ, b i⟫ * Wxi g P P' ξ := ⟨_, rfl⟩
  obtain ⟨Yb, hYb⟩ : ∃ f : ι → V → ℂ, f = fun i ξ => (⟪ξ, b i⟫ : ℂ) * Wxi g P P' ξ := ⟨_, rfl⟩
  have hpt : ∀ z : V × V, wS g s c b be μ0 z.1 z.2 * (𝐞 ⟪z.1, P - P'⟫ : ℂ) * Wxi g P P' z.2
      = (μ0 : ℂ) * (X0 z.1 * Y1 z.2) + ∑ i ∈ s, (c i : ℂ) * (X0 z.1 * Y3 i z.2
          + XA i z.1 * Y1 z.2 - XB i z.1 * Yb i z.2) := by
    intro z
    subst hX0 hXA hXB hY1 hY3 hYb
    simp only [wS]
    rw [add_mul, add_mul, Finset.sum_mul, Finset.sum_mul]
    refine congrArg₂ (· + ·) (by ring) (Finset.sum_congr rfl fun i _ => by ring)
  have iX0 : Integrable X0 := by rw [hX0]; exact integrable_mul_char g g _
  have iXA : ∀ i, Integrable (XA i) := fun i => by rw [hXA]; beta_reduce; exact integrable_XA g (b i) (P - P')
  have iXB : ∀ i, Integrable (XB i) := fun i => by rw [hXB]; beta_reduce; exact integrable_XB g (b i) be (P - P')
  have iY1 : Integrable Y1 := by rw [hY1]; exact (xi_lin g hg P P' be).1
  have iY3 : ∀ i, Integrable (Y3 i) := fun i => by rw [hY3]; beta_reduce; exact (xi_cub g hg P P' be (b i)).1
  have iYb : ∀ i, Integrable (Yb i) := fun i => by rw [hYb]; beta_reduce; exact (xi_lin g hg P P' (b i)).1
  have iT : ∀ i ∈ s, Integrable (fun z : V × V => (c i : ℂ) * (X0 z.1 * Y3 i z.2
      + XA i z.1 * Y1 z.2 - XB i z.1 * Yb i z.2)) (volume.prod volume) := fun i _ =>
    ((((iX0.mul_prod (iY3 i)).add ((iXA i).mul_prod iY1)).sub
      ((iXB i).mul_prod (iYb i))).const_mul _)
  have i0 : Integrable (fun z : V × V => (μ0 : ℂ) * (X0 z.1 * Y1 z.2)) (volume.prod volume) :=
    (iX0.mul_prod iY1).const_mul _
  have hT : ∀ i, ∫ z : V × V, (c i : ℂ) * (X0 z.1 * Y3 i z.2 + XA i z.1 * Y1 z.2
      - XB i z.1 * Yb i z.2) ∂(volume.prod volume)
      = (c i : ℂ) * ((∫ x, X0 x) * (∫ ξ, Y3 i ξ) + (∫ x, XA i x) * (∫ ξ, Y1 ξ)
          - (∫ x, XB i x) * (∫ ξ, Yb i ξ)) := by
    intro i
    have j1 : Integrable (fun z : V × V => X0 z.1 * Y3 i z.2) (volume.prod volume) :=
      iX0.mul_prod (iY3 i)
    have j2 : Integrable (fun z : V × V => XA i z.1 * Y1 z.2) (volume.prod volume) :=
      (iXA i).mul_prod iY1
    have j3 : Integrable (fun z : V × V => XB i z.1 * Yb i z.2) (volume.prod volume) :=
      (iXB i).mul_prod (iYb i)
    have j12 : Integrable (fun z : V × V => X0 z.1 * Y3 i z.2 + XA i z.1 * Y1 z.2)
        (volume.prod volume) := j1.add j2
    rw [integral_const_mul, integral_sub j12 j3, integral_add j1 j2, integral_prod_mul,
      integral_prod_mul, integral_prod_mul]
  have vX0 : ∫ x, X0 x = ∫ η, Phi (𝓕 (g : V → ℂ)) (P - P') η := by
    rw [hX0]; exact x_side_00 g _
  have vXA : ∀ i, ∫ x, XA i x = ⟪P - P', b i⟫ * ⟪P - P', b i⟫
      * (∫ η, Phi (𝓕 (g : V → ℂ)) (P - P') η) / 4
      - mom2 (Phi (𝓕 (g : V → ℂ)) (P - P')) (b i) (b i) := fun i => by
    rw [hXA]; beta_reduce; exact x_XA g (b i) (P - P')
  have vXB : ∀ i, ∫ x, XB i x = ⟪P - P', be⟫ * ⟪P - P', b i⟫
      * (∫ η, Phi (𝓕 (g : V → ℂ)) (P - P') η) / 2
      + 2 * mom2 (Phi (𝓕 (g : V → ℂ)) (P - P')) be (b i) := fun i => by
    rw [hXB]; beta_reduce; exact x_XB g (b i) be (P - P')
  have vY1 : ∫ ξ, Y1 ξ = ⟪(1 / 2 : ℝ) • (P + P'), be⟫
      * ∫ η, Phi (𝓕 (g : V → ℂ)) (P - P') η := by
    rw [hY1]; exact (xi_lin g hg P P' be).2
  have vYb : ∀ i, ∫ ξ, Yb i ξ = ⟪(1 / 2 : ℝ) • (P + P'), b i⟫
      * ∫ η, Phi (𝓕 (g : V → ℂ)) (P - P') η := fun i => by
    rw [hYb]; beta_reduce; exact (xi_lin g hg P P' (b i)).2
  have vY3 : ∀ i, ∫ ξ, Y3 i ξ = ⟪(1 / 2 : ℝ) • (P + P'), be⟫ * ⟪(1 / 2 : ℝ) • (P + P'), b i⟫
          * ⟪(1 / 2 : ℝ) • (P + P'), b i⟫ * (∫ η, Phi (𝓕 (g : V → ℂ)) (P - P') η)
        + ⟪(1 / 2 : ℝ) • (P + P'), be⟫ * mom2 (Phi (𝓕 (g : V → ℂ)) (P - P')) (b i) (b i)
        + ⟪(1 / 2 : ℝ) • (P + P'), b i⟫ * mom2 (Phi (𝓕 (g : V → ℂ)) (P - P')) be (b i)
        + ⟪(1 / 2 : ℝ) • (P + P'), b i⟫ * mom2 (Phi (𝓕 (g : V → ℂ)) (P - P')) be (b i) :=
    fun i => by rw [hY3]; beta_reduce; exact (xi_cub g hg P P' be (b i)).2
  rw [integral_congr_ae (Filter.Eventually.of_forall hpt), integral_add i0
    (integrable_finsetSum s iT), integral_const_mul, integral_prod_mul,
    integral_finsetSum s iT, Finset.sum_congr rfl fun i _ => hT i, x_side_00]
  simp only [vX0, vXA, vXB, vY1, vYb, vY3]
  rw [add_mul, Finset.sum_mul]
  congr 1
  · ring
  · exact Finset.sum_congr rfl fun i _ => by ring

end Identity

end FNE.PaperIIThm1Fourier
