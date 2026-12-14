import FNE.PaperIVThm3UB
import Mathlib.Analysis.SpecialFunctions.JapaneseBracket
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
/-!
# Paper IV, Proposition 1: sufficiency steps for translated windows (S071)

`∫_ℝ (1+|ν|)⁻² dν = 2`; the Cauchy–Schwarz step turning `H^{3/2}` control of the time factor,
`∫ (1+|ν|)³ |ĝ|² < ∞`, into the integrated dyadic criterion `∫ (1+|ν|)^{1/2} |ĝ| ≤ √2 ‖·‖`;
and the geometry of the boosted shell bound (translation and a fixed invertible `S` change large
radii by bounded factors; small shells stay within `3(1+|b|)`). The substitution range and `γ ≥ 1`
are in `PaperIVProp3`.

Not formalized: the definition of the dyadic functional `W` with its shell counting, the Fourier
transform of the boosted density, the pointwise limit to `C_w`, and the chart approximation.
-/

open MeasureTheory Set Filter Topology Real

namespace FNE.PaperIV.Prop1Steps

lemma integrable_bracket_two : Integrable (fun x : ℝ => (1 + |x|) ^ (-2 : ℝ)) := by
  have := integrable_one_add_norm (E := ℝ) (μ := volume) (r := 2) (by simp)
  simpa [Real.norm_eq_abs] using this

lemma bracket_two_eq (x : ℝ) (hx : 0 ≤ x) : (1 + |x|) ^ (-2 : ℝ) = ((1 + x) ^ 2)⁻¹ := by
  rw [abs_of_nonneg hx, rpow_neg (by linarith), show (2:ℝ) = ((2:ℕ):ℝ) by norm_num, rpow_natCast]

/-- `∫_ℝ (1 + |ν|)⁻² dν = 2`. -/
theorem integral_bracket_two : ∫ x : ℝ, (1 + |x|) ^ (-2 : ℝ) = 2 := by
  have h := integral_comp_abs (f := fun x : ℝ => (1 + |x|) ^ (-2 : ℝ))
  simp only [abs_abs] at h
  rw [h]
  have e : ∫ x in Ioi (0:ℝ), (1 + |x|) ^ (-2 : ℝ) = ∫ x in Ioi (0:ℝ), ((1 + x) ^ 2)⁻¹ :=
    setIntegral_congr_fun measurableSet_Ioi fun x hx => bracket_two_eq x (le_of_lt hx)
  rw [e]
  have hint : IntegrableOn (fun x : ℝ => ((1 + x) ^ 2)⁻¹) (Ioi 0) := by
    have := integrable_bracket_two.integrableOn (s := Ioi (0:ℝ))
    exact this.congr_fun (fun x hx => bracket_two_eq x (le_of_lt hx)) measurableSet_Ioi
  have hderiv : ∀ x ∈ Ici (0:ℝ), HasDerivAt (fun x : ℝ => -(1 + x)⁻¹) (((1 + x) ^ 2)⁻¹) x := by
    intro x hx
    have hx1 : (1 + x) ≠ 0 := by have : (0:ℝ) ≤ x := hx; linarith
    have := ((hasDerivAt_id x).const_add 1).inv hx1
    convert this.neg using 1
    · ext y; simp
    · simp only [id]; field_simp
  have hlim : Tendsto (fun x : ℝ => -(1 + x)⁻¹) atTop (𝓝 0) := by
    have : Tendsto (fun x : ℝ => (1 + x)⁻¹) atTop (𝓝 0) :=
      tendsto_inv_atTop_zero.comp (tendsto_atTop_add_const_left _ 1 tendsto_id)
    simpa using this.neg
  rw [integral_Ioi_of_hasDerivAt_of_tendsto' hderiv hint hlim]
  norm_num

lemma bracket_pos (x : ℝ) : 0 < 1 + |x| := by positivity

/-- Paper IV Prop 1, sufficiency: `H^{3/2}` control of the time factor gives the integrated dyadic
criterion. If `∫ (1+|ν|)³ g² < ∞` (`g = |ĝ| ≥ 0`), then `(1+|ν|)^{1/2} g` is integrable and
`∫ (1+|ν|)^{1/2} g ≤ √2 (∫ (1+|ν|)³ g²)^{1/2}` (Cauchy–Schwarz with `∫ (1+|ν|)⁻² = 2`). -/
theorem h32_criterion (g : ℝ → ℝ) (hg0 : ∀ x, 0 ≤ g x) (hgm : AEStronglyMeasurable g volume)
    (hB : Integrable (fun x => (1 + |x|) ^ (3 : ℝ) * g x ^ 2)) :
    Integrable (fun x => (1 + |x|) ^ (1 / 2 : ℝ) * g x) ∧
      ∫ x, (1 + |x|) ^ (1 / 2 : ℝ) * g x ≤
        sqrt 2 * sqrt (∫ x, (1 + |x|) ^ (3 : ℝ) * g x ^ 2) := by
  set B := ∫ x, (1 + |x|) ^ (3 : ℝ) * g x ^ 2
  have hA := integrable_bracket_two

  have key : ∀ ε > 0, ∀ x, (1 + |x|) ^ (1 / 2 : ℝ) * g x ≤
      (ε * (1 + |x|) ^ (-2 : ℝ) + (1 + |x|) ^ (3 : ℝ) * g x ^ 2 / ε) / 2 := by
    intro ε hε x
    have hp := bracket_pos x
    set a := (1 + |x|) ^ (-1 : ℝ)
    set b := (1 + |x|) ^ (3 / 2 : ℝ) * g x
    have hab : (1 + |x|) ^ (1 / 2 : ℝ) * g x = a * b := by
      simp only [a, b]; rw [← mul_assoc, ← rpow_add hp]; norm_num
    have ha2 : (1 + |x|) ^ (-2 : ℝ) = a ^ 2 := by
      simp only [a]; rw [← rpow_natCast, ← rpow_mul hp.le]; norm_num
    have hb2 : (1 + |x|) ^ (3 : ℝ) * g x ^ 2 = b ^ 2 := by
      simp only [b]; rw [mul_pow, ← rpow_natCast ((1 + |x|) ^ (3 / 2 : ℝ)), ← rpow_mul hp.le]; norm_num
    rw [hab, ha2, hb2]
    have : 0 ≤ (ε * a - b) ^ 2 := sq_nonneg _
    rw [show (ε * a ^ 2 + b ^ 2 / ε) / 2 = (ε ^ 2 * a ^ 2 + b ^ 2) / (2 * ε) by field_simp]
    rw [le_div_iff₀ (by positivity)]
    nlinarith
  have hmeas : AEStronglyMeasurable (fun x => (1 + |x|) ^ (1 / 2 : ℝ) * g x) volume :=
    (by fun_prop : Continuous fun x : ℝ => (1 + |x|) ^ (1 / 2 : ℝ)).aestronglyMeasurable.mul hgm
  have hint : Integrable (fun x => (1 + |x|) ^ (1 / 2 : ℝ) * g x) := by
    refine Integrable.mono' ((hA.const_mul 1).add (hB.div_const 1) |>.div_const 2) hmeas ?_
    refine Eventually.of_forall fun x => ?_
    rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (rpow_nonneg (bracket_pos x).le _) (hg0 x))]
    simpa using key 1 one_pos x
  refine ⟨hint, ?_⟩
  have hbound : ∀ ε > 0, ∫ x, (1 + |x|) ^ (1 / 2 : ℝ) * g x ≤ (ε * 2 + B / ε) / 2 := by
    intro ε hε
    have hR : Integrable (fun x => (ε * (1 + |x|) ^ (-2 : ℝ) + (1 + |x|) ^ (3 : ℝ) * g x ^ 2 / ε) / 2) :=
      ((hA.const_mul ε).add (hB.div_const ε)).div_const 2
    calc ∫ x, (1 + |x|) ^ (1 / 2 : ℝ) * g x
        ≤ ∫ x, (ε * (1 + |x|) ^ (-2 : ℝ) + (1 + |x|) ^ (3 : ℝ) * g x ^ 2 / ε) / 2 :=
          integral_mono hint hR (key ε hε)
      _ = (ε * 2 + B / ε) / 2 := by
          rw [integral_div, integral_add (hA.const_mul ε) (hB.div_const ε), integral_const_mul,
            integral_div, integral_bracket_two]
  have hB0 : 0 ≤ B := integral_nonneg fun x => mul_nonneg (rpow_nonneg (bracket_pos x).le _) (sq_nonneg _)
  rcases eq_or_lt_of_le hB0 with h0 | hpos
  · rw [← h0, sqrt_zero, mul_zero]
    apply le_of_forall_pos_le_add
    intro ε hε
    have := hbound ε hε
    rw [← h0, zero_div, add_zero] at this
    linarith
  · have hε : 0 < sqrt (B / 2) := sqrt_pos.mpr (by positivity)
    have := hbound _ hε
    have hs2 : sqrt (B / 2) ^ 2 = B / 2 := sq_sqrt (by positivity)
    have e : (sqrt (B / 2) * 2 + B / sqrt (B / 2)) / 2 = sqrt 2 * sqrt B := by
      have h2 : sqrt B = sqrt 2 * sqrt (B / 2) := by
        rw [← sqrt_mul (by norm_num)]; congr 1; ring
      rw [h2]
      field_simp
      rw [hs2, sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]; ring
    linarith

/-- Boosted shell bound, geometry: away from the translation (`‖x‖ ≥ 2‖b‖`) a shift changes radii by
at most a factor 2 (`‖x‖/2 ≤ ‖x + b‖ ≤ 3‖x‖/2`), and a fixed invertible `S` changes them by at most
`‖S‖` and `‖S⁻¹‖`; so each large dyadic shell maps into boundedly many shells of comparable radius. -/
theorem shell_comparable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (S : E ≃L[ℝ] E)
    {x b : E} (hx : 2 * ‖b‖ ≤ ‖x‖) :
    ‖x‖ / 2 ≤ ‖x + b‖ ∧ ‖x + b‖ ≤ 3 * ‖x‖ / 2 ∧
      ‖x‖ / 2 ≤ ‖(S.symm : E →L[ℝ] E)‖ * ‖S (x + b)‖ ∧
      ‖S (x + b)‖ ≤ ‖(S : E →L[ℝ] E)‖ * (3 * ‖x‖ / 2) := by
  have h1 : ‖x‖ / 2 ≤ ‖x + b‖ := by
    have := norm_sub_norm_le x (-b)
    rw [sub_neg_eq_add, norm_neg] at this
    linarith
  have h2 : ‖x + b‖ ≤ 3 * ‖x‖ / 2 := by
    have := norm_add_le x b; linarith
  refine ⟨h1, h2, ?_, ?_⟩
  · calc ‖x‖ / 2 ≤ ‖x + b‖ := h1
      _ = ‖S.symm (S (x + b))‖ := by rw [S.symm_apply_apply]
      _ ≤ ‖(S.symm : E →L[ℝ] E)‖ * ‖S (x + b)‖ := (S.symm : E →L[ℝ] E).le_opNorm _
  · calc ‖S (x + b)‖ ≤ ‖(S : E →L[ℝ] E)‖ * ‖x + b‖ := (S : E →L[ℝ] E).le_opNorm _
      _ ≤ ‖(S : E →L[ℝ] E)‖ * (3 * ‖x‖ / 2) := mul_le_mul_of_nonneg_left h2 (norm_nonneg _)

/-- Small shells: for `‖x‖ < 2(1 + ‖b‖)`, the translated radius is at most `3(1 + ‖b‖)`, so the
shells of radius up to `2(1+|b|)` are covered by the full `L²` norm at cost `O((1+|b|)^{1/2})` in the
dyadic weight. -/
theorem small_shell {E : Type*} [NormedAddCommGroup E] {x b : E} (hx : ‖x‖ < 2 * (1 + ‖b‖)) :
    ‖x + b‖ ≤ 3 * (1 + ‖b‖) := by
  have := norm_add_le x b
  linarith [norm_nonneg b]

end FNE.PaperIV.Prop1Steps
