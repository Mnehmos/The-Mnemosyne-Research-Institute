import FNE.PaperIVProp3
import Mathlib.MeasureTheory.Constructions.HaarToSphere
/-!
# Paper IV Prop 3: sharpness of the window Sobolev bound and the Yukawa endpoint (S085)

On `ℝ³`, by polar coordinates (`integrable_fun_norm_addHaar`):

* `not_integrable_bracket` : `(1+|z|²)^{-r/2}` is not integrable for `0 ≤ r ≤ 3`.
* `window_sobolev_iff` : for `ŵ = (1+|z|²)^{-(3-β)/2}`, `∫(1+|z|²)^σ|ŵ|² < ∞` exactly when
  `σ + β < 3/2`, so `window_mem_sobolev` (S058) is sharp.
* `yukawa_not_H_half`, `yukawa_mem_H` : the Yukawa window `ŵ = (1+|z|²)^{-1}` has a divergent
  endpoint integral `∫(1+|z|²)^{1/2}|ŵ|² = ∞` and lies in every `H^σ`, `σ < 1/2`.

Not here: that `(1+|z|²)^{-1}` is the transform of `e^{-|x|}/(4π|x|)`, and finiteness of `W(w)`.
-/


open MeasureTheory Real Set

namespace FNE.PaperIV.Prop3

lemma shell_lower {r y : ℝ} (hr : 0 ≤ r) (hy : 1 < y) :
    (2 : ℝ) ^ (-r / 2) * y ^ (2 - r) ≤ y ^ 2 * (1 + y ^ 2) ^ (-r / 2) := by
  have hy0 : 0 < y := by linarith
  have e1 : y ^ (2 - r) = y ^ 2 * (y ^ 2) ^ (-r / 2) := by
    rw [show (2 : ℝ) - r = 2 + -r by ring, Real.rpow_add hy0, Real.rpow_two]
    congr 1
    rw [← Real.rpow_natCast, ← Real.rpow_mul hy0.le]
    congr 1; push_cast; ring
  have e2 : (2 : ℝ) ^ (-r / 2) * (y ^ 2) ^ (-r / 2) = (2 * y ^ 2) ^ (-r / 2) :=
    (Real.mul_rpow (by norm_num) (by positivity)).symm
  rw [e1, show (2 : ℝ) ^ (-r / 2) * (y ^ 2 * (y ^ 2) ^ (-r / 2))
      = y ^ 2 * ((2 : ℝ) ^ (-r / 2) * (y ^ 2) ^ (-r / 2)) by ring, e2]
  refine mul_le_mul_of_nonneg_left ?_ (by positivity)
  exact Real.rpow_le_rpow_of_nonpos (by positivity) (by nlinarith) (by linarith)

/-- **Sharpness of the Sobolev window bound on ℝ³**: `(1+|z|²)^{-r/2}` is not integrable for
`0 ≤ r ≤ 3`. -/
theorem not_integrable_bracket {r : ℝ} (hr0 : 0 ≤ r) (hr : r ≤ 3) :
    ¬ Integrable (fun z : EuclideanSpace ℝ (Fin 3) => (1 + ‖z‖ ^ 2) ^ (-r / 2)) := by
  intro h
  have h0 := (integrable_fun_norm_addHaar (volume : Measure (EuclideanSpace ℝ (Fin 3)))
    (f := fun y : ℝ => (1 + y ^ 2) ^ (-r / 2))).mp h
  rw [finrank_euclideanSpace_fin] at h0
  have h1 : IntegrableOn (fun y : ℝ => y ^ 2 * (1 + y ^ 2) ^ (-r / 2)) (Ioi 1) :=
    (h0.mono_set (Ioi_subset_Ioi zero_le_one)).congr_fun (fun y _ => by simp) measurableSet_Ioi
  have h2 : IntegrableOn (fun y : ℝ => (2 : ℝ) ^ (-r / 2) * y ^ (2 - r)) (Ioi 1) := by
    refine h1.mono' ?_ ?_
    · exact (ContinuousOn.mul continuousOn_const (fun y hy => (Real.continuousAt_rpow_const _ _
        (Or.inl (by simp at hy; linarith))).continuousWithinAt)).aestronglyMeasurable measurableSet_Ioi
    · refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun y hy => ?_)
      have hy' : (1 : ℝ) < y := hy
      rw [Real.norm_of_nonneg (by positivity)]
      exact shell_lower hr0 hy'
  have h3 : IntegrableOn (fun y : ℝ => y ^ (2 - r)) (Ioi 1) := by
    have : IntegrableOn (fun y : ℝ => (2 : ℝ) ^ (r / 2) * ((2 : ℝ) ^ (-r / 2) * y ^ (2 - r))) (Ioi 1) :=
      Integrable.const_mul h2 _
    refine IntegrableOn.congr_fun this (fun y _ => ?_) measurableSet_Ioi
    rw [← mul_assoc, ← Real.rpow_add (by norm_num), show r / 2 + -r / 2 = 0 by ring, Real.rpow_zero,
      one_mul]
  exact not_integrableOn_Ioi_rpow_of_neg_one_le (by linarith) h3

/-- `ŵ ∈ H^σ ∩ L²` with `ŵ = (1+|z|²)^{-(3-β)/2}` holds exactly when `σ + β < 3/2` (for
`σ + β ≤ 3`, `0 ≤ 3 - β - σ`): `window_mem_sobolev` is sharp. -/
theorem window_sobolev_iff {β σ : ℝ} (h1 : 0 ≤ 3 - β - σ) :
    Integrable (fun z : EuclideanSpace ℝ (Fin 3) =>
      (1 + ‖z‖ ^ 2) ^ σ * ((1 + ‖z‖ ^ 2) ^ (-(3 - β) / 2)) ^ 2) ↔ σ + β < 3 / 2 := by
  refine ⟨fun h => ?_, window_mem_sobolev⟩
  by_contra hc
  simp_rw [sobolev_integrand] at h
  exact not_integrable_bracket (r := 2 * (3 - β - σ)) (by linarith) (by linarith) h

/-- **Paper IV Prop 3, endpoint**: the Yukawa window `ŵ(z) = (1+|z|²)^{-1}` (the transform of
`e^{-|x|}/(4π|x|)`) has a divergent endpoint Sobolev integral `∫(1+|z|²)^{1/2}|ŵ|² = ∞`, so it is
not in `H^{1/2}`. -/
theorem yukawa_not_H_half :
    ¬ Integrable (fun z : EuclideanSpace ℝ (Fin 3) =>
      (1 + ‖z‖ ^ 2) ^ (1 / 2 : ℝ) * ((1 + ‖z‖ ^ 2) ^ (-1 : ℝ)) ^ 2) := by
  have := (window_sobolev_iff (β := 1) (σ := 1 / 2) (by norm_num)).not.mpr (by norm_num)
  convert this using 4
  norm_num

/-- The Yukawa window itself is in `L²` (and in every `H^σ`, `σ < 1/2`). -/
theorem yukawa_mem_H {σ : ℝ} (hσ : σ < 1 / 2) :
    Integrable (fun z : EuclideanSpace ℝ (Fin 3) =>
      (1 + ‖z‖ ^ 2) ^ σ * ((1 + ‖z‖ ^ 2) ^ (-1 : ℝ)) ^ 2) := by
  have := window_mem_sobolev (β := 1) (σ := σ) (by linarith)
  convert this using 4
  norm_num

end FNE.PaperIV.Prop3
