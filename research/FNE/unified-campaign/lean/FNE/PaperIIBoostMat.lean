import FNE.PaperIIBoostCov
import FNE.PaperIIProp2Kernel

open MeasureTheory Real ComplexConjugate
open scoped InnerProductSpace RealInnerProductSpace NNReal ENNReal

/-! # Paper II: boost covariance of the packet matrices

With the invariant measure `νE = d³p/E_p`, the boost `Bc` is measure preserving (`mp_bcE`).
Substituting `p = β p'` turns the packet matrices for `(F, n, ψ)` into `sK²` times those for
`(Λ_*F, nK, bψ ψ)`, where `bψ ψ (p') = ψ(β p') √(E_{βp'}/E_{p'})` (`Amat_Bc`, `Bmat_Bc`), and the
boosted orbitals keep all inner products (`inner_bψ`). -/

noncomputable section

namespace FNE.Boost

open FNE.PaperIIKernel

variable {m c : ℝ} {e : V3}

/-- Density of the invariant measure `d³p / E_p`. -/
def dE (m : ℝ) (p : V3) : ℝ≥0∞ := ENNReal.ofReal (En m p)⁻¹

/-- The Lorentz-invariant measure `d³p / E_p`. -/
def νE (m : ℝ) : Measure V3 := volume.withDensity (dE m)

lemma measurable_dE (m : ℝ) : Measurable (dE m) := by unfold dE En; fun_prop

instance (m : ℝ) : SigmaFinite (νE m) := by unfold νE dE; infer_instance

lemma Bc_inv' (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) (p : V3) :
    Bc m e c (Bc m e c⁻¹ p) = p := by
  have := Bc_inv hm (inv_pos.2 hc) he p; rwa [inv_inv] at this

/-- The boost as a measurable equivalence of momentum space. -/
def bcE (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) : V3 ≃ᵐ V3 where
  toFun := Bc m e c
  invFun := Bc m e c⁻¹
  left_inv := Bc_inv hm hc he
  right_inv := Bc_inv' hm hc he
  measurable_toFun := (continuous_Bc m c e).measurable
  measurable_invFun := (continuous_Bc m c⁻¹ e).measurable

lemma bcE_apply (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) (p : V3) :
    bcE hm hc he p = Bc m e c p := rfl

lemma mp_bcE (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) :
    MeasurePreserving (bcE hm hc he) (νE m) (νE m) := by
  have hb := (bcE hm hc he).measurable
  refine ⟨hb, ?_⟩
  ext s hs
  rw [Measure.map_apply hb hs]
  unfold νE
  rw [withDensity_apply _ (hb hs), withDensity_apply _ hs,
    ← lintegral_indicator (hb hs), ← lintegral_indicator hs]
  have key := lintegral_Bc m c e hm hc he (s.indicator 1) (measurable_one.indicator hs)
  have e1 : ∀ p, (bcE hm hc he ⁻¹' s).indicator (dE m) p
      = s.indicator 1 (Bc m e c p) * ENNReal.ofReal (En m p)⁻¹ := fun p => by
    by_cases h : Bc m e c p ∈ s
    · have h' : p ∈ bcE hm hc he ⁻¹' s := h
      simp [Set.indicator_of_mem h', Set.indicator_of_mem h, dE]
    · have h' : p ∉ bcE hm hc he ⁻¹' s := h
      simp [Set.indicator_of_notMem h', Set.indicator_of_notMem h]
  have e2 : ∀ p, s.indicator (dE m) p = s.indicator 1 p * ENNReal.ofReal (En m p)⁻¹ :=
    fun p => by
      by_cases h : p ∈ s
      · simp [Set.indicator_of_mem h, dE]
      · simp [Set.indicator_of_notMem h]
  simp only [e1, e2]
  exact key

lemma vol_eq (hm : 0 < m) :
    (volume : Measure V3) = (νE m).withDensity (fun p => ENNReal.ofReal (En m p)) := by
  unfold νE
  rw [← withDensity_mul _ (measurable_dE m) (by unfold En; fun_prop)]
  have : dE m * (fun p => ENNReal.ofReal (En m p)) = 1 := by
    funext p
    simp only [Pi.mul_apply, Pi.one_apply, dE]
    rw [← ENNReal.ofReal_mul (inv_nonneg.2 (En_pos m hm p).le),
      inv_mul_cancel₀ (En_pos m hm p).ne', ENNReal.ofReal_one]
  rw [this, withDensity_one]

lemma int_μ2 (hm : 0 < m) (G : V3 × V3 → ℂ) :
    ∫ z, G z ∂μ2 = ∫ z, ((En m z.1 * En m z.2 : ℝ) : ℂ) * G z ∂((νE m).prod (νE m)) := by
  have hmeas : Measurable (fun p => ENNReal.ofReal (En m p)) := by unfold En; fun_prop
  show ∫ z, G z ∂((volume : Measure V3).prod volume) = _
  rw [vol_eq hm, prod_withDensity hmeas hmeas]
  have hd : (fun z : V3 × V3 => ENNReal.ofReal (En m z.1) * ENNReal.ofReal (En m z.2))
      = fun z => ((Real.toNNReal (En m z.1 * En m z.2) : ℝ≥0) : ℝ≥0∞) := by
    funext z
    rw [← ENNReal.ofReal_mul (En_pos m hm z.1).le]; rfl
  rw [hd, integral_withDensity_eq_integral_smul (by unfold En; fun_prop)]
  refine integral_congr_ae (Filter.Eventually.of_forall fun z => ?_)
  simp only
  rw [NNReal.smul_def, Real.coe_toNNReal _ (mul_pos (En_pos m hm z.1) (En_pos m hm z.2)).le,
    Complex.real_smul]

lemma int_vol (hm : 0 < m) (G : V3 → ℂ) :
    ∫ p, G p = ∫ p, ((En m p : ℝ) : ℂ) * G p ∂(νE m) := by
  conv_lhs => rw [vol_eq hm]
  have hd : (fun p : V3 => ENNReal.ofReal (En m p))
      = fun p => ((Real.toNNReal (En m p) : ℝ≥0) : ℝ≥0∞) := rfl
  rw [hd, integral_withDensity_eq_integral_smul (by unfold En; fun_prop)]
  refine integral_congr_ae (Filter.Eventually.of_forall fun p => ?_)
  simp only
  rw [NNReal.smul_def, Real.coe_toNNReal _ (En_pos m hm p).le, Complex.real_smul]

/-- Boosted orbital: `φ(p') = ψ(β p') √(E_{β p'}/E_{p'})`, `β = Bc c⁻¹`. -/
def bψ (m : ℝ) (e : V3) (c : ℝ) (ψ : V3 → ℂ) (p : V3) : ℂ :=
  ψ (Bc m e c⁻¹ p) * ((√(En m (Bc m e c⁻¹ p) / En m p) : ℝ) : ℂ)

lemma bψ_Bc (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) (ψ : V3 → ℂ) (p : V3) :
    bψ m e c ψ (Bc m e c p) = ψ p * ((√(En m p / En m (Bc m e c p)) : ℝ) : ℂ) := by
  unfold bψ; rw [Bc_inv hm hc he]

lemma weight_id {E1 E2 F1 F2 : ℝ} (h1 : 0 < E1) (h2 : 0 < E2) (h3 : 0 < F1) (h4 : 0 < F2) :
    E1 * E2 * √(F1 * F2 / (E1 * E2)) = F1 * F2 * (√(E1 / F1) * √(E2 / F2)) := by
  have a1 : E1 * E2 = √((E1 * E2) ^ 2) := (Real.sqrt_sq (by positivity)).symm
  have a2 : F1 * F2 = √((F1 * F2) ^ 2) := (Real.sqrt_sq (by positivity)).symm
  rw [a1, a2, ← Real.sqrt_mul (by positivity), ← Real.sqrt_mul (by positivity),
    ← Real.sqrt_mul (by positivity)]
  congr 1
  field_simp
  rw [show F1 ^ 2 * F2 ^ 2 = (F1 * F2) ^ 2 by ring, show E1 ^ 2 * E2 ^ 2 = (E1 * E2) ^ 2 by ring,
    Real.sqrt_sq (by positivity), Real.sqrt_sq (by positivity)]
  ring

lemma mp_prod (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) :
    MeasurePreserving (MeasurableEquiv.prodCongr (bcE hm hc he) (bcE hm hc he))
      ((νE m).prod (νE m)) ((νE m).prod (νE m)) :=
  (mp_bcE hm hc he).prod (mp_bcE hm hc he)

/-- **Covariance of the diagonal packet matrices under a boost.** -/
theorem Amat_Bc (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) (F : Measure (ℝ × V3))
    {n : V3} (hn : ‖n‖ = 1) {ι : Type*} (ψ : ι → V3 → ℂ) :
    Amat F m n ψ = ((sK e c n ^ 2 : ℝ) : ℂ) •
      Amat (Measure.map (Lam e c) F) m (nK e c n) (fun i => bψ m e c (ψ i)) := by
  ext i j
  simp only [Amat, Matrix.smul_apply, smul_eq_mul]
  rw [int_μ2 hm, int_μ2 hm, ← integral_const_mul]
  conv_rhs => rw [← (mp_prod hm hc he).integral_comp']
  refine integral_congr_ae (Filter.Eventually.of_forall fun z => ?_)
  have hz : (MeasurableEquiv.prodCongr (bcE hm hc he) (bcE hm hc he)) z
      = (Bc m e c z.1, Bc m e c z.2) := rfl
  simp only [hz]
  rw [bψ_Bc hm hc he, bψ_Bc hm hc he, Aker_Bc hm hc he F hn]
  have hw := weight_id (En_pos m hm z.1) (En_pos m hm z.2) (En_pos m hm (Bc m e c z.1))
    (En_pos m hm (Bc m e c z.2))
  have hc1 : conj (((√(En m z.1 / En m (Bc m e c z.1)) : ℝ) : ℂ))
      = ((√(En m z.1 / En m (Bc m e c z.1)) : ℝ) : ℂ) := Complex.conj_ofReal _
  rw [map_mul, hc1]
  have hw' := congrArg (fun x : ℝ => (x : ℂ)) hw
  push_cast at hw' ⊢
  linear_combination (↑(sK e c n) ^ 2 * Aker (Measure.map (Lam e c) F) m (nK e c n)
    (Bc m e c z.1) (Bc m e c z.2) * ((starRingEnd ℂ) (ψ i z.1) * ψ j z.2)) * hw'

/-- **Covariance of the pair-block packet matrix under a boost.** -/
theorem Bmat_Bc (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) (F : Measure (ℝ × V3))
    {n : V3} (hn : ‖n‖ = 1) {ιe ιd : Type*} (ψ : ιe → V3 → ℂ) (χ : ιd → V3 → ℂ) :
    Bmat F m n ψ χ = ((sK e c n ^ 2 : ℝ) : ℂ) •
      Bmat (Measure.map (Lam e c) F) m (nK e c n) (fun i => bψ m e c (ψ i))
        (fun j => bψ m e c (χ j)) := by
  ext i j
  simp only [Bmat, Matrix.smul_apply, smul_eq_mul]
  rw [int_μ2 hm, int_μ2 hm, ← integral_const_mul]
  conv_rhs => rw [← (mp_prod hm hc he).integral_comp']
  refine integral_congr_ae (Filter.Eventually.of_forall fun z => ?_)
  have hz : (MeasurableEquiv.prodCongr (bcE hm hc he) (bcE hm hc he)) z
      = (Bc m e c z.1, Bc m e c z.2) := rfl
  simp only [hz]
  rw [bψ_Bc hm hc he, bψ_Bc hm hc he, Bker_Bc hm hc he F hn]
  have hw := weight_id (En_pos m hm z.1) (En_pos m hm z.2) (En_pos m hm (Bc m e c z.1))
    (En_pos m hm (Bc m e c z.2))
  rw [map_mul, map_mul, Complex.conj_ofReal, Complex.conj_ofReal]
  have hw' := congrArg (fun x : ℝ => (x : ℂ)) hw
  push_cast at hw' ⊢
  linear_combination (↑(sK e c n) ^ 2 * Bker (Measure.map (Lam e c) F) m (nK e c n)
    (Bc m e c z.1) (Bc m e c z.2) * ((starRingEnd ℂ) (ψ i z.1) * (starRingEnd ℂ) (χ j z.2))) * hw'

/-- **Boosted orbitals keep their inner products.** -/
theorem inner_bψ (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) (ψ χ : V3 → ℂ) :
    ∫ p, conj (bψ m e c ψ p) * bψ m e c χ p = ∫ p, conj (ψ p) * χ p := by
  rw [int_vol hm, int_vol hm, ← (mp_bcE hm hc he).integral_comp']
  refine integral_congr_ae (Filter.Eventually.of_forall fun p => ?_)
  simp only [bcE_apply]
  rw [bψ_Bc hm hc he, bψ_Bc hm hc he, map_mul, Complex.conj_ofReal]
  have h1 := En_pos m hm p; have h2 := En_pos m hm (Bc m e c p)
  have hs : √(En m p / En m (Bc m e c p)) * √(En m p / En m (Bc m e c p))
      = En m p / En m (Bc m e c p) := Real.mul_self_sqrt (by positivity)
  have hs' := congrArg (fun x : ℝ => (x : ℂ)) hs
  push_cast at hs' ⊢
  have h2' : (En m (Bc m e c p) : ℂ) ≠ 0 := by exact_mod_cast h2.ne'
  calc (En m (Bc m e c p) : ℂ) * ((starRingEnd ℂ) (ψ p) * ↑√(En m p / En m (Bc m e c p)) *
        (χ p * ↑√(En m p / En m (Bc m e c p))))
      = (En m (Bc m e c p) : ℂ) * ((starRingEnd ℂ) (ψ p) * χ p) *
        (↑√(En m p / En m (Bc m e c p)) * ↑√(En m p / En m (Bc m e c p))) := by ring
    _ = _ := by rw [hs']; field_simp

end FNE.Boost
