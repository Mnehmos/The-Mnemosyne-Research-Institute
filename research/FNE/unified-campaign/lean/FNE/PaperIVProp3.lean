import FNE.PaperIVThm5
import Mathlib.Analysis.SpecialFunctions.Gamma.Basic
import Mathlib.Analysis.SpecialFunctions.JapaneseBracket

/-!
# Paper IV, Proposition 3 and Proposition 1 (elementary steps, S058)

Proposition 3 (sharp spatial Sobolev order): choice of `β` for every `σ < 1/2`,
the window `ŵ(z) = (1+|z|²)^{-(3-β)/2}` lies in `H^σ ∩ L²` on `ℝ³` when
`σ + β < 3/2`, the heat-kernel (Gamma) mixture identity showing the window is a
positive mixture of Gaussians with normalised weight `t^{b-1}e^{-t}/Γ(b)`, the
radial identity `|Pd-P'd'|² = (P-P')² + PP'|d-d'|²`, the negative 2×2 Gram
determinant for small `δ` when `β > 1`, and unbounded growth of `Q^{β-1}`.

Proposition 1 (translated windows): the substitution range
`(1-|v|)ω ≤ ω - v·z ≤ (1+|v|)ω` for `|z| ≤ ω`, and `γ ≥ 1`.

Not formalized here: the Fourier inversion of the Gaussian mixture to position
space, the angular kernel limit `Q → ∞`, the cap integral `O(δ^{β-1})`, the
endpoint (Yukawa) logarithmic divergence, and the boosted dyadic shell bound.
-/

open MeasureTheory Real

namespace FNE.PaperIV.Prop3

/-- Choice of the exponent `β` in Paper IV Proposition 3: for every `σ < 1/2`
there is `β` with `1 < β < 3/2` and `β < 3/2 - σ`. -/
theorem beta_exists {σ : ℝ} (hσ : σ < 1 / 2) :
    ∃ β : ℝ, 1 < β ∧ β < 3 / 2 ∧ β < 3 / 2 - σ := by
  refine ⟨1 + (min (3 / 2) (3 / 2 - σ) - 1) / 2, ?_, ?_, ?_⟩
  · have : 1 < min (3 / 2 : ℝ) (3 / 2 - σ) := lt_min (by norm_num) (by linarith)
    linarith
  · have := min_le_left (3 / 2 : ℝ) (3 / 2 - σ)
    have h2 : 1 < min (3 / 2 : ℝ) (3 / 2 - σ) := lt_min (by norm_num) (by linarith)
    linarith
  · have := min_le_right (3 / 2 : ℝ) (3 / 2 - σ)
    have h2 : 1 < min (3 / 2 : ℝ) (3 / 2 - σ) := lt_min (by norm_num) (by linarith)
    linarith

/-- Sobolev integrand of the window `ŵ(z) = (1+|z|²)^{-(3-β)/2}`:
`(1+|z|²)^σ |ŵ(z)|² = (1+|z|²)^{-(2(3-β-σ))/2}`. -/
theorem sobolev_integrand (β σ : ℝ) (z : EuclideanSpace ℝ (Fin 3)) :
    (1 + ‖z‖ ^ 2) ^ σ * ((1 + ‖z‖ ^ 2) ^ (-(3 - β) / 2)) ^ 2
      = (1 + ‖z‖ ^ 2) ^ (-(2 * (3 - β - σ)) / 2) := by
  have hp : (0 : ℝ) < 1 + ‖z‖ ^ 2 := by positivity
  rw [← Real.rpow_mul_natCast hp.le, ← Real.rpow_add hp]
  congr 1
  push_cast
  ring

/-- `w ∈ H^σ`: the weighted square of `ŵ` is integrable on `ℝ³` when `σ + β < 3/2`. -/
theorem window_mem_sobolev {β σ : ℝ} (h : σ + β < 3 / 2) :
    Integrable (fun z : EuclideanSpace ℝ (Fin 3) =>
      (1 + ‖z‖ ^ 2) ^ σ * ((1 + ‖z‖ ^ 2) ^ (-(3 - β) / 2)) ^ 2) := by
  simp_rw [sobolev_integrand]
  apply integrable_rpow_neg_one_add_norm_sq
  rw [finrank_euclideanSpace_fin]
  push_cast
  linarith

/-- `w ∈ L²` (the case `σ = 0`) when `β < 3/2`. -/
theorem window_mem_L2 {β : ℝ} (h : β < 3 / 2) :
    Integrable (fun z : EuclideanSpace ℝ (Fin 3) =>
      ((1 + ‖z‖ ^ 2) ^ (-(3 - β) / 2)) ^ 2) := by
  have := window_mem_sobolev (β := β) (σ := 0) (by linarith)
  simpa using this

/-- Heat-kernel mixture (Paper IV Prop. 3): for `b > 0`, `u ≥ 0`,
`∫₀^∞ t^{b-1} e^{-t} e^{-t u} dt = Γ(b) (1+u)^{-b}`. -/
theorem heat_mixture {b u : ℝ} (hb : 0 < b) (hu : 0 ≤ u) :
    ∫ t : ℝ in Set.Ioi 0, t ^ (b - 1) * Real.exp (-t) * Real.exp (-(t * u))
      = Real.Gamma b * (1 + u) ^ (-b) := by
  have hr : (0 : ℝ) < 1 + u := by linarith
  have e : ∀ t : ℝ, t ^ (b - 1) * Real.exp (-t) * Real.exp (-(t * u))
      = t ^ (b - 1) * Real.exp (-((1 + u) * t)) := by
    intro t
    rw [mul_assoc, ← Real.exp_add]
    congr 2
    ring
  simp_rw [e]
  rw [Real.integral_rpow_mul_exp_neg_mul_Ioi hb hr, one_div, Real.inv_rpow hr.le,
    ← Real.rpow_neg_one, ← Real.rpow_mul hr.le]
  rw [mul_comm]
  congr 2
  ring

/-- The mixture weight `t^{b-1} e^{-t} / Γ(b)` is positive and normalised. -/
theorem mixture_weight {b : ℝ} (hb : 0 < b) :
    (∀ t : ℝ, 0 < t → 0 < t ^ (b - 1) * Real.exp (-t) / Real.Gamma b) ∧
    ∫ t : ℝ in Set.Ioi 0, t ^ (b - 1) * Real.exp (-t) / Real.Gamma b = 1 := by
  have hG : 0 < Real.Gamma b := Real.Gamma_pos_of_pos hb
  refine ⟨fun t ht => by positivity, ?_⟩
  rw [integral_div]
  have := heat_mixture hb (le_refl (0 : ℝ))
  simp only [mul_zero, neg_zero, Real.exp_zero, mul_one, add_zero, Real.one_rpow] at this
  rw [this, div_self hG.ne']

/-- The window `(1+|z|²)^{-(3-β)/2}` with `b = (3-β)/2` is the mixture of
`e^{-t|z|²}` (Gaussian transforms) against the normalised weight. -/
theorem window_is_mixture {β : ℝ} (hβ : β < 3) (u : ℝ) (hu : 0 ≤ u) :
    (1 + u) ^ (-(3 - β) / 2)
      = ∫ t : ℝ in Set.Ioi 0,
          t ^ ((3 - β) / 2 - 1) * Real.exp (-t) / Real.Gamma ((3 - β) / 2)
            * Real.exp (-(t * u)) := by
  have hb : 0 < (3 - β) / 2 := by linarith
  have hG : 0 < Real.Gamma ((3 - β) / 2) := Real.Gamma_pos_of_pos hb
  have e : ∀ t : ℝ, t ^ ((3 - β) / 2 - 1) * Real.exp (-t) / Real.Gamma ((3 - β) / 2)
        * Real.exp (-(t * u))
      = (t ^ ((3 - β) / 2 - 1) * Real.exp (-t) * Real.exp (-(t * u)))
          / Real.Gamma ((3 - β) / 2) := by
    intro t; ring
  simp_rw [e]
  rw [integral_div, heat_mixture hb hu, mul_div_cancel_left₀ _ hG.ne']
  congr 1
  ring

/-- Radial identity behind `|p-p'|² ≥ P P' |d-d'|²` for `p = P d`, `p' = P' d'`
with unit `d, d'`: `|Pd - P'd'|² = (P-P')² + P P' |d-d'|²`. -/
theorem radial_identity {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    {d d' : E} (hd : ‖d‖ = 1) (hd' : ‖d'‖ = 1) (P P' : ℝ) :
    ‖P • d - P' • d'‖ ^ 2 = (P - P') ^ 2 + P * P' * ‖d - d'‖ ^ 2 := by
  rw [@norm_sub_sq_real, @norm_sub_sq_real, norm_smul, norm_smul, inner_smul_left,
    inner_smul_right, hd, hd']
  simp only [Real.norm_eq_abs, conj_trivial, mul_one, sq_abs]
  ring

theorem radial_lower {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    {d d' : E} (hd : ‖d‖ = 1) (hd' : ‖d'‖ = 1) (P P' : ℝ) :
    P * P' * ‖d - d'‖ ^ 2 ≤ ‖P • d - P' • d'‖ ^ 2 := by
  rw [radial_identity hd hd']
  nlinarith [sq_nonneg (P - P')]

/-- Determinant step of Prop. 3: with small diagonal `≤ A δ^{β+3}`, other
diagonal `≤ B`, cross element `≥ C δ²`, and `β > 1`, the 2×2 Gram determinant
is negative for all small `δ > 0`. -/
theorem det_negative {A B C β : ℝ} (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hβ : 1 < β) :
    ∃ δ₀ > 0, ∀ δ, 0 < δ → δ < δ₀ → ∀ a b c : ℝ, 0 ≤ a → a ≤ A * δ ^ (β + 3) →
      0 ≤ b → b ≤ B → C * δ ^ (2 : ℝ) ≤ c → a * b - c ^ 2 < 0 := by
  have hk : 0 < C ^ 2 / (A * B) := by positivity
  refine ⟨(C ^ 2 / (A * B)) ^ (1 / (β - 1)), by positivity, ?_⟩
  intro δ hδ hδ0 a b c ha haA hb hbB hc
  have hb1 : 0 < β - 1 := by linarith
  -- δ^{β-1} < C²/(AB)
  have hpow : δ ^ (β - 1) < C ^ 2 / (A * B) := by
    have := Real.rpow_lt_rpow hδ.le hδ0 hb1
    rwa [← Real.rpow_mul hk.le, one_div_mul_cancel hb1.ne', Real.rpow_one] at this
  have hsplit : δ ^ (β + 3) = δ ^ (β - 1) * (δ ^ (2 : ℝ)) ^ 2 := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul hδ.le, ← Real.rpow_add hδ]
    congr 1; push_cast; ring
  have hd2 : 0 < δ ^ (2 : ℝ) := by positivity
  have hc0 : 0 ≤ C * δ ^ (2 : ℝ) := by positivity
  have hcsq : (C * δ ^ (2 : ℝ)) ^ 2 ≤ c ^ 2 := pow_le_pow_left₀ hc0 hc 2
  have hab : a * b ≤ A * δ ^ (β + 3) * B :=
    mul_le_mul haA hbB hb (by positivity)
  have key : A * δ ^ (β + 3) * B < (C * δ ^ (2 : ℝ)) ^ 2 := by
    rw [hsplit]
    have h1 : A * B * δ ^ (β - 1) < C ^ 2 := by
      rw [lt_div_iff₀ (by positivity)] at hpow; linarith
    have h2 : 0 < (δ ^ (2 : ℝ)) ^ 2 := by positivity
    nlinarith
  linarith

/-- The mixed-packet deficit `Q^{β-1}` grows without bound when `β > 1`. -/
theorem deficit_unbounded {β : ℝ} (hβ : 1 < β) :
    Filter.Tendsto (fun Q : ℝ => Q ^ (β - 1)) Filter.atTop Filter.atTop :=
  tendsto_rpow_atTop (by linarith)

end FNE.PaperIV.Prop3

namespace FNE.PaperIV.Prop1

/-- Paper IV Prop. 1, substitution range: for `|v| < 1`... and `‖z‖ ≤ ω`,
`(1-|v|) ω ≤ ω - ⟨v,z⟩ ≤ (1+|v|) ω`. -/
theorem nu_bounds {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    {v z : E} {ω : ℝ} (hz : ‖z‖ ≤ ω) :
    (1 - ‖v‖) * ω ≤ ω - inner ℝ v z ∧ ω - inner ℝ v z ≤ (1 + ‖v‖) * ω := by
  have h1 := abs_real_inner_le_norm v z
  have h2 : ‖v‖ * ‖z‖ ≤ ‖v‖ * ω := mul_le_mul_of_nonneg_left hz (norm_nonneg v)
  have h3 := abs_le.mp (h1.trans h2)
  constructor <;> nlinarith [h3.1, h3.2]

/-- Lorentz factor of a subluminal velocity is real and `≥ 1`. -/
theorem gamma_ge_one {s : ℝ} (hs0 : 0 ≤ s) (hs : s < 1) :
    1 ≤ (1 - s ^ 2) ^ (-(1 : ℝ) / 2) := by
  have hp : 0 < 1 - s ^ 2 := by nlinarith
  have hle : 1 - s ^ 2 ≤ 1 := by nlinarith
  apply Real.one_le_rpow_of_pos_of_le_one_of_nonpos hp hle
  norm_num

end FNE.PaperIV.Prop1
