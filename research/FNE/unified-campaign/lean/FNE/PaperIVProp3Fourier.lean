import FNE.PaperIVProp3Endpoint
import Mathlib.Analysis.SpecialFunctions.Gaussian.FourierTransform
/-!
# Paper IV Prop 3: the window is a positive probability density (Fourier inversion, S086)

Mathlib's convention `𝓕f(ξ) = ∫ e^{-2πi⟪x,ξ⟫} f(x) dx` on `ℝ³`. With
`ρ_c(t) = t^{c-1}e^{-t}/Γ(c)` and the normalized heat kernel `G_t` (`𝓕G_t(ξ) = e^{-t|ξ|²}`):

* `Gk_integral`, `fourier_Gk` : `∫G_t = 1`, `𝓕G_t(ξ) = e^{-t|ξ|²}`.
* `integrable_jointI` : `e^{-2πi⟪v,ξ⟫}ρ_c(t)G_t(v)` is integrable on `ℝ³ × (0,∞)` (Tonelli bound
  `∫ρ_c = 1`), which justifies exchanging the two integrals.
* `fourier_wmix` : `w_c = ∫ρ_c(t)G_t dt` has `𝓕w_c(ξ) = (1+|ξ|²)^{-c}`.
* `wmix_nonneg`, `wmix_integral` : `w_c ≥ 0`, integrable, `∫w_c = 1`.
* `window_density`, `yukawa_density` : for `β < 3` the window `(1+|ξ|²)^{-(3-β)/2}` (and the Yukawa
  window `(1+|ξ|²)^{-1}`) is the transform of a nonnegative probability density on `ℝ³`.

The paper's transform convention differs by the scaling `ξ ↦ 2πξ`, which rescales the density and
keeps it a nonnegative probability density.
-/


open MeasureTheory Real Set FourierTransform
open scoped InnerProductSpace RealInnerProductSpace

noncomputable section

namespace FNE.PaperIV.Prop3

/-- Euclidean `ℝ³`. -/
abbrev R3 := EuclideanSpace ℝ (Fin 3)

/-- The mixture weight `ρ_c(t) = t^{c-1} e^{-t}/Γ(c)`. -/
def rho (c t : ℝ) : ℝ := t ^ (c - 1) * Real.exp (-t) / Real.Gamma c

/-- The normalized heat kernel on `ℝ³` whose transform is `e^{-t|ξ|²}`
(Mathlib convention `𝓕f(ξ) = ∫ e^{-2πi⟪x,ξ⟫} f(x) dx`). -/
def Gk (t : ℝ) (v : R3) : ℝ := (π / t) ^ (3 / 2 : ℝ) * Real.exp (-(π ^ 2 / t) * ‖v‖ ^ 2)

/-- The position-space window: the `ρ_c`-mixture of heat kernels. -/
def wmix (c : ℝ) (v : R3) : ℝ := ∫ t in Ioi 0, rho c t * Gk t v

lemma rho_nonneg {c t : ℝ} (hc : 0 < c) (ht : 0 < t) : 0 ≤ rho c t := by
  have := Real.Gamma_pos_of_pos hc
  unfold rho; positivity

lemma Gk_nonneg {t : ℝ} (ht : 0 < t) (v : R3) : 0 ≤ Gk t v := by unfold Gk; positivity

lemma mixture_c {c u : ℝ} (hc : 0 < c) (hu : 0 ≤ u) :
    ∫ t in Ioi 0, rho c t * Real.exp (-(t * u)) = (1 + u) ^ (-c) := by
  have hG := (Real.Gamma_pos_of_pos hc).ne'
  have e : ∀ t : ℝ, rho c t * Real.exp (-(t * u)) =
      (t ^ (c - 1) * Real.exp (-t) * Real.exp (-(t * u))) / Real.Gamma c := fun t => by
    unfold rho; ring
  simp_rw [e]
  rw [integral_div, heat_mixture hc hu, mul_div_cancel_left₀ _ hG]

lemma rho_integrable {c : ℝ} (hc : 0 < c) : IntegrableOn (rho c) (Ioi 0) := by
  have h := mixture_c hc (le_refl 0)
  simp only [mul_zero, neg_zero, Real.exp_zero, mul_one, add_zero, Real.one_rpow] at h
  exact Integrable.of_integral_ne_zero (by rw [h]; exact one_ne_zero)

lemma Gk_integral {t : ℝ} (ht : 0 < t) : ∫ v : R3, Gk t v = 1 := by
  unfold Gk
  rw [integral_const_mul, GaussianFourier.integral_rexp_neg_mul_sq_norm (by positivity), finrank_euclideanSpace_fin,
    show ((3 : ℕ) : ℝ) / 2 = 3 / 2 by norm_num, ← Real.mul_rpow (by positivity) (by positivity)]
  have : π / t * (π / (π ^ 2 / t)) = 1 := by field_simp
  rw [this, Real.one_rpow]

lemma Gk_integrable {t : ℝ} (ht : 0 < t) : Integrable (Gk t) :=
  Integrable.of_integral_ne_zero (by rw [Gk_integral ht]; exact one_ne_zero)


lemma Gk_complex (t : ℝ) (v : R3) : (Gk t v : ℂ) =
    (((π / t) ^ (3 / 2 : ℝ) : ℝ) : ℂ) * Complex.exp (-((π ^ 2 / t : ℝ) : ℂ) * (‖v‖ : ℂ) ^ 2) := by
  unfold Gk
  rw [Complex.ofReal_mul, Complex.ofReal_exp]
  congr 2
  push_cast; ring

/-- `𝓕 G_t (ξ) = e^{-t|ξ|²}`. -/
theorem fourier_Gk {t : ℝ} (ht : 0 < t) (z : R3) :
    𝓕 (fun v : R3 => (Gk t v : ℂ)) z = Complex.exp (-((t * ‖z‖ ^ 2 : ℝ) : ℂ)) := by
  set b : ℂ := ((π ^ 2 / t : ℝ) : ℂ) with hbdef
  have hb : 0 < b.re := by rw [hbdef, Complex.ofReal_re]; positivity
  have hF := fourier_gaussian_innerProductSpace (V := R3) hb z
  rw [finrank_euclideanSpace_fin] at hF
  have hb0 : b ≠ 0 := by
    intro h; rw [h, Complex.zero_re] at hb; exact lt_irrefl _ hb
  calc 𝓕 (fun v : R3 => (Gk t v : ℂ)) z
      = (((π / t) ^ (3 / 2 : ℝ) : ℝ) : ℂ) * 𝓕 (fun v : R3 => Complex.exp (-b * (‖v‖ : ℂ) ^ 2)) z := by
        rw [fourier_eq', fourier_eq', ← integral_const_mul]
        congr 1 with v
        rw [Gk_complex, smul_eq_mul, smul_eq_mul]; ring
    _ = (((π / t) ^ (3 / 2 : ℝ) : ℝ) : ℂ) * ((π / b) ^ (((3 : ℕ) : ℂ) / 2) *
          Complex.exp (-π ^ 2 * (‖z‖ : ℂ) ^ 2 / b)) := by rw [hF]
    _ = Complex.exp (-((t * ‖z‖ ^ 2 : ℝ) : ℂ)) := by
        have e1 : (π : ℂ) / b = ((t / π : ℝ) : ℂ) := by
          rw [hbdef]; push_cast
          field_simp
        have e2 : (((3 : ℕ) : ℂ) / 2) = ((3 / 2 : ℝ) : ℂ) := by push_cast; ring
        rw [e1, e2, ← Complex.ofReal_cpow (by positivity), ← mul_assoc, ← Complex.ofReal_mul,
          ← Real.mul_rpow (by positivity) (by positivity),
          show π / t * (t / π) = 1 by field_simp, Real.one_rpow, Complex.ofReal_one, one_mul]
        congr 1
        rw [hbdef]; push_cast
        field_simp


lemma phase_norm (v z : R3) : ‖Complex.exp (↑(-2 * π * ⟪v, z⟫_ℝ) * Complex.I)‖ = 1 :=
  Complex.norm_exp_ofReal_mul_I _

/-- The joint integrand `e^{-2πi⟪v,ξ⟫} ρ_c(t) G_t(v)` on `ℝ³ × (0,∞)`. -/
def jointI (c : ℝ) (z : R3) (p : R3 × ℝ) : ℂ :=
  Complex.exp (↑(-2 * π * ⟪p.1, z⟫_ℝ) * Complex.I) * ((rho c p.2 * Gk p.2 p.1 : ℝ) : ℂ)

lemma measurable_rhoGk (c : ℝ) : Measurable fun p : R3 × ℝ => rho c p.2 * Gk p.2 p.1 := by
  unfold rho Gk
  fun_prop

lemma norm_jointI (c : ℝ) (z : R3) {p : R3 × ℝ} (hp : 0 < p.2) (hc : 0 < c) :
    ‖jointI c z p‖ = rho c p.2 * Gk p.2 p.1 := by
  rw [jointI, norm_mul, phase_norm, one_mul, Complex.norm_real, Real.norm_of_nonneg
    (mul_nonneg (rho_nonneg hc hp) (Gk_nonneg hp _))]

lemma measurable_jointI (c : ℝ) (z : R3) : Measurable (jointI c z) := by
  unfold jointI
  exact (Continuous.measurable (by fun_prop)).mul (Complex.measurable_ofReal.comp (measurable_rhoGk c))

lemma integral_norm_jointI {c : ℝ} (hc : 0 < c) (z : R3) {t : ℝ} (ht : 0 < t) :
    ∫ v, ‖jointI c z (v, t)‖ = rho c t := by
  rw [integral_congr_ae (Filter.Eventually.of_forall fun v => norm_jointI c z (p := (v, t)) ht hc)]
  simp only
  rw [integral_const_mul, Gk_integral ht, mul_one]

lemma integrable_jointI {c : ℝ} (hc : 0 < c) (z : R3) :
    Integrable (jointI c z) ((volume : Measure R3).prod (volume.restrict (Ioi (0 : ℝ)))) := by
  have hm := measurable_jointI c z
  rw [integrable_prod_iff' hm.aestronglyMeasurable]
  refine ⟨(ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun t ht => ?_), ?_⟩
  · refine Integrable.mono' ((Gk_integrable ht).const_mul (rho c t))
      (hm.comp (measurable_id.prodMk measurable_const)).aestronglyMeasurable
      (Filter.Eventually.of_forall fun v => ?_)
    rw [norm_jointI c z (p := (v, t)) ht hc]
  · exact IntegrableOn.congr_fun (rho_integrable hc)
      (fun t ht => (integral_norm_jointI hc z ht).symm) measurableSet_Ioi

/-- **Fourier transform of the mixture**: `𝓕 w_c (ξ) = (1+|ξ|²)^{-c}`. -/
theorem fourier_wmix {c : ℝ} (hc : 0 < c) (z : R3) :
    𝓕 (fun v : R3 => (wmix c v : ℂ)) z = (((1 + ‖z‖ ^ 2) ^ (-c) : ℝ) : ℂ) := by
  rw [fourier_eq']
  have step1 : ∀ v : R3, Complex.exp (↑(-2 * π * ⟪v, z⟫_ℝ) * Complex.I) • (wmix c v : ℂ)
      = ∫ t in Ioi 0, jointI c z (v, t) := fun v => by
    rw [wmix, ← integral_complex_ofReal, smul_eq_mul, ← integral_const_mul]
    rfl
  simp_rw [step1]
  rw [integral_integral_swap (f := fun v t => jointI c z (v, t)) (integrable_jointI hc z)]
  have step2 : EqOn (fun t => ∫ v, jointI c z (v, t))
      (fun t => ((rho c t * Real.exp (-(t * ‖z‖ ^ 2)) : ℝ) : ℂ)) (Ioi 0) := by
    intro t ht
    have hF := fourier_Gk ht z
    rw [fourier_eq'] at hF
    simp only
    calc ∫ v, jointI c z (v, t)
        = (rho c t : ℂ) * ∫ v : R3, Complex.exp (↑(-2 * π * ⟪v, z⟫_ℝ) * Complex.I) • (Gk t v : ℂ) := by
          rw [← integral_const_mul]
          congr 1 with v
          rw [jointI, smul_eq_mul]; push_cast; ring
      _ = _ := by rw [hF]; push_cast; ring_nf
  rw [setIntegral_congr_fun measurableSet_Ioi step2, integral_complex_ofReal, mixture_c hc (by positivity)]

theorem wmix_nonneg {c : ℝ} (hc : 0 < c) (v : R3) : 0 ≤ wmix c v :=
  setIntegral_nonneg measurableSet_Ioi fun _ ht => mul_nonneg (rho_nonneg hc ht) (Gk_nonneg ht v)

/-- `w_c` is a probability density. -/
theorem wmix_integral {c : ℝ} (hc : 0 < c) : Integrable (wmix c) ∧ ∫ v, wmix c v = 1 := by
  have h := fourier_wmix hc 0
  rw [fourier_eq'] at h
  simp only [inner_zero_right, mul_zero, Complex.ofReal_zero, zero_mul, Complex.exp_zero, one_smul,
    norm_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, add_zero, Real.one_rpow,
    Complex.ofReal_one, integral_complex_ofReal] at h
  have h1 : ∫ v, wmix c v = 1 := by exact_mod_cast h
  exact ⟨Integrable.of_integral_ne_zero (by rw [h1]; exact one_ne_zero), h1⟩

/-- **Paper IV Prop 3, Fourier inversion step**: for `β < 3` the window
`ŵ(ξ) = (1+|ξ|²)^{-(3-β)/2}` is the Fourier transform of a nonnegative probability density on `ℝ³`
(a positive mixture of Gaussians). -/
theorem window_density {β : ℝ} (hβ : β < 3) :
    ∃ w : R3 → ℝ, (∀ v, 0 ≤ w v) ∧ Integrable w ∧ ∫ v, w v = 1 ∧
      ∀ ξ : R3, 𝓕 (fun v => (w v : ℂ)) ξ = (((1 + ‖ξ‖ ^ 2) ^ (-((3 - β) / 2)) : ℝ) : ℂ) := by
  have hc : 0 < (3 - β) / 2 := by linarith
  exact ⟨wmix ((3 - β) / 2), wmix_nonneg hc, (wmix_integral hc).1, (wmix_integral hc).2,
    fourier_wmix hc⟩

/-- The Yukawa window `(1+|ξ|²)^{-1}` is the transform of a probability density (`β = 1`). -/
theorem yukawa_density :
    ∃ w : R3 → ℝ, (∀ v, 0 ≤ w v) ∧ Integrable w ∧ ∫ v, w v = 1 ∧
      ∀ ξ : R3, 𝓕 (fun v => (w v : ℂ)) ξ = (((1 + ‖ξ‖ ^ 2) ^ (-1 : ℝ)) : ℝ) := by
  obtain ⟨w, h1, h2, h3, h4⟩ := window_density (β := 1) (by norm_num)
  refine ⟨w, h1, h2, h3, fun ξ => ?_⟩
  rw [h4]; norm_num

end FNE.PaperIV.Prop3
