/-
# Paper I, Eqs. (4)-(6): the kernel reduction

The projected one-particle wavefunction at x⊥ = 0 is (Eq. 4, with the unit spinor w dropped)

  φ(v, u) = (π√2)⁻¹ ∫ √a h(a, b) e^{-i(av + bu)} da db,

and i∂_v φ = φ_v(v, u) = (π√2)⁻¹ ∫ a √a h e^{-i(av+bu)} (`phv_deriv`). With f(s) = (2π)^{-1/2} e^{-s²/2},
the smeared stress is S_h = ∫ f(v) f(u) Re(conj φ · i∂_v φ) dv du. **Theorem `kernel_reduction`**:

  S_h = ∫∫ h(a, b) h(a', b') K(a, b; a', b'),
  K = (a + a') √a √a' / (4π²) · e^{-(a-a')²/2} e^{-(b-b')²/2}             (Eqs. 5-6)

for every measurable real h with √a h and a√a h integrable (√a √a' = √(aa') on the support a, a' > 0).
The proof is Fubini plus the Gaussian Fourier transform ∫ f(s) e^{its} ds = e^{-t²/2} (`fourier1`),
then symmetrisation in (a, b) ↔ (a', b').
-/
import Mathlib.Analysis.SpecialFunctions.Gaussian.FourierTransform
import Mathlib.MeasureTheory.Integral.Prod

open MeasureTheory Complex Real
open scoped ComplexConjugate

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIKernel

/-- The smearing function f(s) = (2π)^{-1/2} e^{-s²/2}. -/
def f (s : ℝ) : ℝ := (√(2 * π))⁻¹ * Real.exp (-s ^ 2 / 2)

/-- **Gaussian Fourier transform**: ∫ f(s) e^{its} ds = e^{-t²/2}. -/
theorem fourier1 (t : ℝ) :
    ∫ s : ℝ, (f s : ℂ) * cexp (I * t * s) = (Real.exp (-t ^ 2 / 2) : ℂ) := by
  have hg := fourierIntegral_gaussian (b := 1 / 2) (by norm_num) (t : ℂ)
  have e : ∀ s : ℝ, (f s : ℂ) * cexp (I * t * s)
      = ((√(2 * π))⁻¹ : ℂ) * (cexp (I * t * s) * cexp (-(1 / 2) * (s : ℂ) ^ 2)) := by
    intro s
    simp only [f, Complex.ofReal_mul, Complex.ofReal_inv, Complex.ofReal_exp]
    rw [show ((-s ^ 2 / 2 : ℝ) : ℂ) = -(1 / 2) * (s : ℂ) ^ 2 by push_cast; ring]; ring
  simp only [e, integral_const_mul, hg]
  have hc : ((π : ℂ) / (1 / 2)) ^ (1 / 2 : ℂ) = ((√(2 * π) : ℝ) : ℂ) := by
    rw [Real.sqrt_eq_rpow, Complex.ofReal_cpow (by positivity)]
    push_cast; congr 1; ring
  rw [hc, ← mul_assoc, inv_mul_cancel₀ (by exact_mod_cast (Real.sqrt_pos.2 (by positivity)).ne'),
    one_mul, Complex.ofReal_exp]
  congr 1; push_cast; ring

lemma f_nonneg (s : ℝ) : 0 ≤ f s := by unfold f; positivity

lemma f_integrable : Integrable f := by
  have h := (integrable_exp_neg_mul_sq (by norm_num : (0 : ℝ) < 1 / 2)).const_mul (√(2 * π))⁻¹
  refine h.congr (Filter.Eventually.of_forall fun s => ?_)
  simp only [f]; congr 2; ring

lemma W_integrable : Integrable (fun x : ℝ × ℝ => f x.1 * f x.2) :=
  f_integrable.mul_prod f_integrable

/-- Two-dimensional transform: ∫ f(v) f(u) e^{i(sv + tu)} = e^{-s²/2} e^{-t²/2}. -/
theorem fourier2 (s t : ℝ) :
    ∫ x : ℝ × ℝ, ((f x.1 * f x.2 : ℝ) : ℂ) * cexp (I * (s * x.1 + t * x.2))
      = (Real.exp (-s ^ 2 / 2) : ℂ) * Real.exp (-t ^ 2 / 2) := by
  have e : ∀ x : ℝ × ℝ, ((f x.1 * f x.2 : ℝ) : ℂ) * cexp (I * (s * x.1 + t * x.2))
      = ((f x.1 : ℂ) * cexp (I * s * x.1)) * ((f x.2 : ℂ) * cexp (I * t * x.2)) := by
    intro x
    rw [show I * ((s : ℂ) * x.1 + t * x.2) = I * s * x.1 + I * t * x.2 by ring, Complex.exp_add]
    push_cast; ring
  simp_rw [e]
  have key := integral_prod_mul (μ := (volume : Measure ℝ)) (ν := (volume : Measure ℝ))
    (fun v : ℝ => (f v : ℂ) * cexp (I * s * v)) (fun u : ℝ => (f u : ℂ) * cexp (I * t * u))
  rw [Measure.volume_eq_prod, key, fourier1, fourier1]

/-! ## The packet, its projected wavefunction and the smeared stress -/

variable (h : ℝ × ℝ → ℝ)

/-- √a h(a, b). -/
def Af (p : ℝ × ℝ) : ℝ := √p.1 * h p
/-- a √a h(a, b). -/
def Bf (p : ℝ × ℝ) : ℝ := p.1 * √p.1 * h p
/-- Plane wave e^{-i(av + bu)}. -/
def ew (p x : ℝ × ℝ) : ℂ := cexp (-I * (p.1 * x.1 + p.2 * x.2))
/-- (π√2)⁻¹. -/
def c0 : ℝ := (π * √2)⁻¹

/-- Eq. (4): the projected wavefunction (coefficient of w). -/
def ph (x : ℝ × ℝ) : ℂ := (c0 : ℂ) * ∫ p, (Af h p : ℂ) * ew p x
/-- i∂_v of `ph` (see `phv_deriv`). -/
def phv (x : ℝ × ℝ) : ℂ := (c0 : ℂ) * ∫ p, (Bf h p : ℂ) * ew p x

/-- The smeared stress S_h = ∫ f(v) f(u) Re(conj φ · i∂_v φ). -/
def Sexp : ℝ := ∫ x : ℝ × ℝ, f x.1 * f x.2 * (conj (ph h x) * phv h x).re

/-- Eq. (6). -/
def K (a b a' b' : ℝ) : ℝ :=
  (a + a') * (√a * √a') / (4 * π ^ 2) * Real.exp (-(a - a') ^ 2 / 2) * Real.exp (-(b - b') ^ 2 / 2)

/-- The Gaussian factor of K, as a function of the pair P = ((a, b), (a', b')). -/
def Eg (P : (ℝ × ℝ) × (ℝ × ℝ)) : ℝ :=
  Real.exp (-(P.2.1 - P.1.1) ^ 2 / 2) * Real.exp (-(P.2.2 - P.1.2) ^ 2 / 2)

/-- The phase e^{i((a'-a)v + (b'-b)u)}. -/
def phase (P : (ℝ × ℝ) × (ℝ × ℝ)) (x : ℝ × ℝ) : ℂ :=
  cexp (I * ((P.2.1 - P.1.1) * x.1 + (P.2.2 - P.1.2) * x.2))

lemma norm_phase (P : (ℝ × ℝ) × (ℝ × ℝ)) (x : ℝ × ℝ) : ‖phase P x‖ = 1 := by
  rw [phase, show I * (((P.2.1 : ℂ) - P.1.1) * x.1 + (P.2.2 - P.1.2) * x.2)
      = (((P.2.1 - P.1.1) * x.1 + (P.2.2 - P.1.2) * x.2 : ℝ) : ℂ) * I by push_cast; ring,
    Complex.norm_exp_ofReal_mul_I]

lemma ew_phase (P : (ℝ × ℝ) × (ℝ × ℝ)) (x : ℝ × ℝ) :
    ew P.1 x * conj (ew P.2 x) = phase P x := by
  rw [ew, ew, phase, ← Complex.exp_conj, ← Complex.exp_add]
  congr 1
  simp only [map_mul, map_add, map_neg, Complex.conj_ofReal, Complex.conj_I]
  ring

variable {h}

/-- conj φ · φ_v as one integral over pairs. -/
lemma prod_formula (x : ℝ × ℝ) :
    conj (ph h x) * phv h x
      = ((c0 ^ 2 : ℝ) : ℂ) * ∫ P : (ℝ × ℝ) × (ℝ × ℝ), ((Bf h P.1 * Af h P.2 : ℝ) : ℂ) * phase P x := by
  have e : ∫ P : (ℝ × ℝ) × (ℝ × ℝ), ((Bf h P.1 * Af h P.2 : ℝ) : ℂ) * phase P x
      = ∫ P : (ℝ × ℝ) × (ℝ × ℝ), ((Bf h P.1 : ℂ) * ew P.1 x) * conj ((Af h P.2 : ℂ) * ew P.2 x) := by
    congr 1; funext P
    rw [map_mul, Complex.conj_ofReal, ← ew_phase]; push_cast; ring
  have key := integral_prod_mul (μ := (volume : Measure (ℝ × ℝ))) (ν := (volume : Measure (ℝ × ℝ)))
    (fun p : ℝ × ℝ => (Bf h p : ℂ) * ew p x) (fun q : ℝ × ℝ => conj ((Af h q : ℂ) * ew q x))
  rw [e, Measure.volume_eq_prod, key, integral_conj, ph, phv, map_mul, Complex.conj_ofReal]
  push_cast; ring

/-! ## Integrability -/

variable (hh : Measurable h) (hA : Integrable (Af h)) (hB : Integrable (Bf h))
include hh hA hB

lemma G_integrable : Integrable (fun P : (ℝ × ℝ) × (ℝ × ℝ) => Bf h P.1 * Af h P.2) :=
  hB.mul_prod hA

lemma meas_Af : Measurable (Af h) := by unfold Af; fun_prop
lemma meas_Bf : Measurable (Bf h) := by unfold Bf; fun_prop

/-- The joint integrand (x, P) ↦ f f · B A · phase. -/
def Fj (h : ℝ × ℝ → ℝ) (x : ℝ × ℝ) (P : (ℝ × ℝ) × (ℝ × ℝ)) : ℂ :=
  ((f x.1 * f x.2 : ℝ) : ℂ) * (((Bf h P.1 * Af h P.2 : ℝ) : ℂ) * phase P x)

lemma Fj_integrable : Integrable (Function.uncurry (Fj h))
    ((volume : Measure (ℝ × ℝ)).prod (volume : Measure ((ℝ × ℝ) × (ℝ × ℝ)))) := by
  have hg := W_integrable.mul_prod (G_integrable hh hA hB).norm
  refine hg.mono' ?_ (Filter.Eventually.of_forall fun z => ?_)
  · have h1 := meas_Af hh hA hB
    have h2 := meas_Bf hh hA hB
    refine Measurable.aestronglyMeasurable ?_
    unfold Function.uncurry Fj phase f; fun_prop
  · obtain ⟨x, P⟩ := z
    have hW : 0 ≤ f x.1 * f x.2 := mul_nonneg (f_nonneg _) (f_nonneg _)
    show ‖Fj h x P‖ ≤ f x.1 * f x.2 * ‖Bf h P.1 * Af h P.2‖
    rw [Fj, norm_mul, norm_mul, norm_phase, mul_one, Complex.norm_real, Complex.norm_real,
      Real.norm_of_nonneg hW]

/-- **Paper I, Eqs. (5)-(6): kernel reduction.** -/
theorem kernel_reduction :
    Sexp h = ∫ P : (ℝ × ℝ) × (ℝ × ℝ), h P.1 * h P.2 * K P.1.1 P.1.2 P.2.1 P.2.2 := by
  have hF := Fj_integrable hh hA hB
  -- Step 1: move everything into one complex integral.
  have s1 : Sexp h = ∫ x : ℝ × ℝ, RCLike.re (((c0 ^ 2 : ℝ) : ℂ) * ∫ P, Fj h x P) := by
    unfold Sexp
    refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
    simp only [prod_formula, Fj, integral_const_mul]
    simp only [RCLike.re_to_complex, Complex.re_ofReal_mul]
    ring
  -- Step 2: Re out, Fubini.
  have s2 : Sexp h = RCLike.re (((c0 ^ 2 : ℝ) : ℂ)
      * ∫ P : (ℝ × ℝ) × (ℝ × ℝ), ∫ x : ℝ × ℝ, Fj h x P) := by
    have hI : Integrable (fun x : ℝ × ℝ => ((c0 ^ 2 : ℝ) : ℂ) * ∫ P, Fj h x P) :=
      hF.integral_prod_left.const_mul _
    rw [s1, integral_re hI, integral_const_mul, integral_integral_swap hF]
  -- Step 3: the x-integral is the Gaussian.
  have s3 : ∀ P : (ℝ × ℝ) × (ℝ × ℝ), ∫ x : ℝ × ℝ, Fj h x P
      = ((Bf h P.1 * Af h P.2 * Eg P : ℝ) : ℂ) := by
    intro P
    have e : ∀ x : ℝ × ℝ, Fj h x P = ((Bf h P.1 * Af h P.2 : ℝ) : ℂ)
        * (((f x.1 * f x.2 : ℝ) : ℂ) * cexp (I * ((P.2.1 - P.1.1 : ℝ) * x.1 + (P.2.2 - P.1.2 : ℝ) * x.2))) := by
      intro x; simp only [Fj, phase]; push_cast; ring
    simp_rw [e]
    rw [integral_const_mul, fourier2, Eg]; push_cast; ring
  have hT1 : Integrable (fun P : (ℝ × ℝ) × (ℝ × ℝ) => Bf h P.1 * Af h P.2 * Eg P) := by
    refine (G_integrable hh hA hB).norm.mono' ?_ (Filter.Eventually.of_forall fun P => ?_)
    · have h1 := meas_Af hh hA hB
      have h2 := meas_Bf hh hA hB
      refine Measurable.aestronglyMeasurable ?_
      unfold Eg; fun_prop
    · rw [norm_mul]
      have : ‖Eg P‖ ≤ 1 := by
        rw [Eg, Real.norm_eq_abs, abs_of_nonneg (by positivity), ← Real.exp_add]
        exact Real.exp_le_one_iff.2 (by nlinarith [sq_nonneg (P.2.1 - P.1.1), sq_nonneg (P.2.2 - P.1.2)])
      exact mul_le_of_le_one_right (norm_nonneg _) this
  have s4 : Sexp h = c0 ^ 2 * ∫ P : (ℝ × ℝ) × (ℝ × ℝ), Bf h P.1 * Af h P.2 * Eg P := by
    rw [s2]; simp_rw [s3]
    rw [integral_complex_ofReal, ← Complex.ofReal_mul, RCLike.re_to_complex, Complex.ofReal_re]
  -- Step 4: symmetrise.
  have hsym : ∀ P : (ℝ × ℝ) × (ℝ × ℝ), h P.1 * h P.2 * K P.1.1 P.1.2 P.2.1 P.2.2
      = (4 * π ^ 2)⁻¹ * (Bf h P.1 * Af h P.2 * Eg P + Bf h P.swap.1 * Af h P.swap.2 * Eg P.swap) := by
    intro P
    simp only [K, Bf, Af, Eg, Prod.fst_swap, Prod.snd_swap]
    have e1 : (P.1.1 - P.2.1) ^ 2 = (P.2.1 - P.1.1) ^ 2 := by ring
    have e2 : (P.1.2 - P.2.2) ^ 2 = (P.2.2 - P.1.2) ^ 2 := by ring
    rw [e1, e2]
    field_simp
  simp_rw [hsym]
  have hT2 : Integrable (fun P : (ℝ × ℝ) × (ℝ × ℝ) => Bf h P.swap.1 * Af h P.swap.2 * Eg P.swap) :=
    hT1.swap
  rw [integral_const_mul, integral_add hT1 hT2]
  have hswap : ∫ P : (ℝ × ℝ) × (ℝ × ℝ), Bf h P.swap.1 * Af h P.swap.2 * Eg P.swap
      = ∫ P : (ℝ × ℝ) × (ℝ × ℝ), Bf h P.1 * Af h P.2 * Eg P := by
    rw [Measure.volume_eq_prod]
    exact integral_prod_swap (fun P : (ℝ × ℝ) × (ℝ × ℝ) => Bf h P.1 * Af h P.2 * Eg P)
  rw [hswap, s4, c0, inv_pow, mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
  ring

/-- **φ_v is i∂_v φ**: d/dv φ(v, u) = -i φ_v(v, u), by differentiation under the integral
(dominated by |a √a h|). -/
theorem phv_deriv (v u : ℝ) : HasDerivAt (fun v' : ℝ => ph h (v', u)) (-I * phv h (v, u)) v := by
  have hAm := meas_Af hh hA hB
  set F : ℝ → ℝ × ℝ → ℂ := fun v' p => (Af h p : ℂ) * cexp (-I * (p.1 * v' + p.2 * u))
  set F' : ℝ → ℝ × ℝ → ℂ := fun v' p => (Af h p : ℂ) * (cexp (-I * (p.1 * v' + p.2 * u)) * (-I * p.1))
  have hFm : ∀ v' : ℝ, AEStronglyMeasurable (F v') volume := fun v' =>
    Measurable.aestronglyMeasurable (by simp only [F]; fun_prop)
  have hF'm : AEStronglyMeasurable (F' v) volume :=
    Measurable.aestronglyMeasurable (by simp only [F']; fun_prop)
  have hnorm : ∀ v' : ℝ, ∀ p : ℝ × ℝ, ‖F v' p‖ = ‖Af h p‖ := by
    intro v' p
    simp only [F, norm_mul, Complex.norm_real]
    rw [show -I * ((p.1 : ℂ) * v' + p.2 * u) = ((-(p.1 * v' + p.2 * u) : ℝ) : ℂ) * I by
      push_cast; ring, Complex.norm_exp_ofReal_mul_I, mul_one]
  have hFint : Integrable (F v) volume :=
    hA.norm.mono' (hFm v) (Filter.Eventually.of_forall fun p => (hnorm v p).le)
  have hbound : ∀ v' : ℝ, ∀ p : ℝ × ℝ, ‖F' v' p‖ ≤ ‖Bf h p‖ := by
    intro v' p
    have e : F' v' p = F v' p * (-I * p.1) := by simp only [F, F']; ring
    rw [e, norm_mul, hnorm, norm_mul, norm_neg, Complex.norm_I, one_mul, Complex.norm_real,
      ← norm_mul, Bf, Af]
    exact le_of_eq (by congr 1; ring)
  have hdiff : ∀ p : ℝ × ℝ, ∀ v' : ℝ, HasDerivAt (fun w => F w p) (F' v' p) v' := by
    intro p v'
    have h1 : HasDerivAt (fun w : ℝ => (w : ℂ)) 1 v' := by
      simpa using (hasDerivAt_id v').ofReal_comp
    have h2 := ((h1.const_mul (-I * (p.1 : ℂ))).add_const (-I * (p.2 * u : ℂ))).cexp.const_mul
      (Af h p : ℂ)
    have ew : ∀ w : ℝ, -I * ((p.1 : ℂ) * w + p.2 * u) = -I * p.1 * w + -I * (p.2 * u) := by
      intro w; ring
    convert h2 using 1
    · funext w; simp only [F, ew]
    · simp only [F', ew, mul_one]
  obtain ⟨-, hD⟩ := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume) (x₀ := v)
    (F := F) (F' := F') (bound := fun p => ‖Bf h p‖) (s := Set.univ) Filter.univ_mem
    (Filter.Eventually.of_forall hFm) hFint hF'm
    (Filter.Eventually.of_forall fun p v' _ => hbound v' p) hB.norm
    (Filter.Eventually.of_forall fun p v' _ => hdiff p v')
  have hD2 := hD.const_mul (c0 : ℂ)
  convert hD2 using 1
  · funext v'; simp only [ph, F, ew]
  · unfold phv
    rw [← mul_assoc, mul_comm (-I), mul_assoc, ← integral_const_mul]
    congr 1
    refine integral_congr_ae (Filter.Eventually.of_forall fun p => ?_)
    simp only [F', Bf, Af, ew]; push_cast; ring

/-- i ∂_v φ = φ_v. -/
theorem i_deriv_ph (v u : ℝ) : I * deriv (fun v' : ℝ => ph h (v', u)) v = phv h (v, u) := by
  rw [(phv_deriv hh hA hB v u).deriv, ← mul_assoc, ← neg_mul_eq_mul_neg, Complex.I_mul_I]
  ring

end FNE.PaperIKernel
