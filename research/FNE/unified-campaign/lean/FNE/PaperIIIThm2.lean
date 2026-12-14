import FNE.PaperIIIGauss
/-!
# Paper III, Theorem 2: the critical logarithm and slice kinematics (S064)

Draft 2.5, Section 5. The theorem says the pair norm at the critical order grows like
`C_F log(τ₀/τ)` after Gaussian time convolution. The one-dimensional core is the weighted
integral `∫ e^{-τ²ω²}/ω dω`, which is proved here with explicit constants.

* `log_window_lower`, `log_window_tail`, `log_window`: for `0 < τ ≤ 1` and every cutoff
  `Λ ≥ 1/τ`, `log(1/τ) − 1/2 ≤ ∫₁^Λ e^{−τ²ω²}/ω dω ≤ log(1/τ) + 1/(2e)`.
* `log_window_ratio`: the ratio to `log(1/τ)` tends to one as `τ ↓ 0`.
* `spacelike_power`: `ω^l · ω⁴ / ω^{5+l} = 1/ω` (`s* = 5 + l`).
* `null_cone`: with `K_z = ω − 2A`, `K_⊥ = (Z, √ω y)`, the pair is above threshold iff
  `|y|² < 4A − (4A² + |Z|² + 4m²)/ω`; `null_cone_range`: then `0 < A < ω`.
* `null_pair_mass`: with `y = 2√A u`, `P² = 4Aω(1 − |u|²) − 4A² − |Z|²`.
* `null_power`: the null Jacobian and weight leave `1/ω`.

The density limits, majorants, slice error `O(ω^{−1−1/8})`, hard/soft argument and trial
exhaustion are not here.
-/

open Real intervalIntegral

namespace FNE.PaperIII.Thm2

/-- `1 - e^{-x} ≤ x`. -/
lemma one_sub_exp_neg_le (x : ℝ) : 1 - exp (-x) ≤ x := by
  have := add_one_le_exp (-x); linarith

/-- Lower half of the critical logarithm: `log(1/τ) - 1/2 ≤ ∫₁^{1/τ} e^{-τ²ω²}/ω dω`. -/
theorem log_window_lower {τ : ℝ} (hτ : 0 < τ) (hτ1 : τ ≤ 1) :
    log (1 / τ) - 1 / 2 ≤ ∫ ω in (1 : ℝ)..(1 / τ), exp (-(τ * ω) ^ 2) / ω := by
  have h1 : (1 : ℝ) ≤ 1 / τ := by rw [le_div_iff₀ hτ]; linarith
  have hlog : ∫ ω in (1 : ℝ)..(1 / τ), ω⁻¹ = log (1 / τ) := FNE.PaperIII.Gauss.cutoff_log hτ
  have hpoly : ∫ ω in (1 : ℝ)..(1 / τ), τ ^ 2 * ω = τ ^ 2 * ((1 / τ) ^ 2 - 1) / 2 := by
    rw [intervalIntegral.integral_const_mul, integral_id]; ring
  have hle : ∫ ω in (1 : ℝ)..(1 / τ), (ω⁻¹ - τ ^ 2 * ω)
      ≤ ∫ ω in (1 : ℝ)..(1 / τ), exp (-(τ * ω) ^ 2) / ω := by
    apply intervalIntegral.integral_mono_on h1
    · apply ContinuousOn.intervalIntegrable
      apply ContinuousOn.sub
      · exact continuousOn_inv₀.mono (fun x hx => by
          rw [Set.uIcc_of_le h1] at hx; exact ne_of_gt (by linarith [hx.1]))
      · exact (continuous_const.mul continuous_id).continuousOn
    · apply ContinuousOn.intervalIntegrable
      apply ContinuousOn.div (by fun_prop) continuousOn_id
      intro x hx; rw [Set.uIcc_of_le h1] at hx; simp only [id]; exact ne_of_gt (by linarith [hx.1])
    · intro ω hω
      have hω0 : 0 < ω := by linarith [hω.1]
      have := one_sub_exp_neg_le ((τ * ω) ^ 2)
      rw [show exp (-(τ * ω) ^ 2) / ω = ω⁻¹ * exp (-(τ * ω) ^ 2) by ring]
      have e : τ ^ 2 * ω = ω⁻¹ * (τ * ω) ^ 2 := by
        rw [eq_comm, inv_mul_eq_iff_eq_mul₀ hω0.ne']; ring
      rw [e]
      have hi := inv_nonneg.mpr hω0.le
      nlinarith [mul_le_mul_of_nonneg_left this hi]
  have hsplit : ∫ ω in (1 : ℝ)..(1 / τ), (ω⁻¹ - τ ^ 2 * ω)
      = log (1 / τ) - τ ^ 2 * ((1 / τ) ^ 2 - 1) / 2 := by
    rw [intervalIntegral.integral_sub, hlog, hpoly]
    · apply ContinuousOn.intervalIntegrable
      exact continuousOn_inv₀.mono (fun x hx => by
          rw [Set.uIcc_of_le h1] at hx; exact ne_of_gt (by linarith [hx.1]))
    · exact (continuous_const.mul continuous_id).intervalIntegrable _ _
  have hb : τ ^ 2 * ((1 / τ) ^ 2 - 1) / 2 ≤ 1 / 2 := by
    rw [div_pow, one_pow, mul_sub, mul_one_div_cancel (by positivity)]
    nlinarith [sq_nonneg τ]
  linarith

/-- Tail of the critical logarithm: for `Λ ≥ 1/τ`,
`∫_{1/τ}^Λ e^{-τ²ω²}/ω dω ≤ 1/(2e)`. -/
theorem log_window_tail {τ Λ : ℝ} (hτ : 0 < τ) (hΛ : 1 / τ ≤ Λ) :
    ∫ ω in (1 / τ)..Λ, exp (-(τ * ω) ^ 2) / ω ≤ exp (-1) / 2 := by
  have hτ' : 0 < 1 / τ := by positivity
  have hcont : ContinuousOn (fun ω => exp (-(τ * ω) ^ 2) / ω) (Set.uIcc (1 / τ) Λ) := by
    apply ContinuousOn.div (by fun_prop) continuousOn_id
    intro x hx; rw [Set.uIcc_of_le hΛ] at hx; simp only [id]; exact ne_of_gt (by linarith [hx.1])
  have hmono : ∫ ω in (1 / τ)..Λ, exp (-(τ * ω) ^ 2) / ω
      ≤ ∫ ω in (1 / τ)..Λ, τ ^ 2 * ω * exp (-(τ * ω) ^ 2) := by
    apply intervalIntegral.integral_mono_on hΛ (hcont.intervalIntegrable)
      (by apply Continuous.intervalIntegrable; fun_prop)
    intro ω hω
    have hω0 : 0 < ω := by linarith [hω.1]
    have hτω : 1 ≤ τ * ω := by
      have := hω.1; rw [div_le_iff₀ hτ] at this; linarith
    rw [div_le_iff₀ hω0]
    have he := (exp_pos (-(τ * ω) ^ 2)).le
    nlinarith [mul_le_mul_of_nonneg_right (show (1:ℝ) ≤ (τ * ω) ^ 2 by nlinarith) he]
  have hF : ∀ x ∈ Set.uIcc (1 / τ) Λ,
      HasDerivAt (fun ω => -exp (-(τ * ω) ^ 2) / 2) (τ ^ 2 * x * exp (-(τ * x) ^ 2)) x := by
    intro x _
    have h0 : HasDerivAt (fun ω => τ * ω) τ x := by simpa using (hasDerivAt_id x).const_mul τ
    have h := (h0.pow 2).neg.exp
    convert (h.neg.div_const 2) using 1
    simp only [Pi.neg_apply, Pi.pow_apply, mul_pow]
    push_cast; ring
  have hval : ∫ ω in (1 / τ)..Λ, τ ^ 2 * ω * exp (-(τ * ω) ^ 2)
      = -exp (-(τ * Λ) ^ 2) / 2 - -exp (-(τ * (1 / τ)) ^ 2) / 2 :=
    integral_eq_sub_of_hasDerivAt hF (by apply Continuous.intervalIntegrable; fun_prop)
  rw [hval, show τ * (1 / τ) = 1 by field_simp] at hmono
  have := exp_pos (-(τ * Λ) ^ 2)
  norm_num at hmono ⊢
  linarith

/-- **Two-sided critical logarithm.** For `0 < τ ≤ 1` and every cutoff `Λ ≥ 1/τ`,
`log(1/τ) - 1/2 ≤ ∫₁^Λ e^{-τ²ω²}/ω dω ≤ log(1/τ) + 1/(2e)`. -/
theorem log_window {τ Λ : ℝ} (hτ : 0 < τ) (hτ1 : τ ≤ 1) (hΛ : 1 / τ ≤ Λ) :
    log (1 / τ) - 1 / 2 ≤ ∫ ω in (1 : ℝ)..Λ, exp (-(τ * ω) ^ 2) / ω ∧
      ∫ ω in (1 : ℝ)..Λ, exp (-(τ * ω) ^ 2) / ω ≤ log (1 / τ) + exp (-1) / 2 := by
  have h1 : (1 : ℝ) ≤ 1 / τ := by rw [le_div_iff₀ hτ]; linarith
  have hint : ∀ a b : ℝ, 1 ≤ a → a ≤ b →
      IntervalIntegrable (fun ω => exp (-(τ * ω) ^ 2) / ω) MeasureTheory.volume a b := by
    intro a b ha hab
    apply ContinuousOn.intervalIntegrable
    apply ContinuousOn.div (by fun_prop) continuousOn_id
    intro x hx; rw [Set.uIcc_of_le hab] at hx; simp only [id]; exact ne_of_gt (by linarith [hx.1])
  have hadd := integral_add_adjacent_intervals (hint 1 (1 / τ) le_rfl h1)
    (hint (1 / τ) Λ h1 hΛ)
  have hlow := log_window_lower hτ hτ1
  have htail := log_window_tail hτ hΛ
  have htail0 : 0 ≤ ∫ ω in (1 / τ)..Λ, exp (-(τ * ω) ^ 2) / ω := by
    apply intervalIntegral.integral_nonneg hΛ
    intro ω hω; have : 0 < ω := by linarith [hω.1]
    exact div_nonneg (exp_pos _).le this.le
  have hup : ∫ ω in (1 : ℝ)..(1 / τ), exp (-(τ * ω) ^ 2) / ω ≤ log (1 / τ) := by
    rw [← FNE.PaperIII.Gauss.cutoff_log hτ]
    apply intervalIntegral.integral_mono_on h1 (hint 1 (1 / τ) le_rfl h1)
    · apply ContinuousOn.intervalIntegrable
      exact continuousOn_inv₀.mono (fun x hx => by
          rw [Set.uIcc_of_le h1] at hx; exact ne_of_gt (by linarith [hx.1]))
    · intro ω hω
      have hω0 : 0 < ω := by linarith [hω.1]
      rw [div_eq_mul_inv]
      have : exp (-(τ * ω) ^ 2) ≤ 1 := exp_le_one_iff.mpr (by nlinarith [sq_nonneg (τ * ω)])
      nlinarith [inv_pos.mpr hω0]
  constructor <;> linarith

/-- Consequently the critical integral is `∼ log(1/τ)`: the ratio tends to one as `τ ↓ 0`
(stated with the cutoff `Λ = 1/τ²`, which exceeds `1/τ`). -/
theorem log_window_ratio :
    Filter.Tendsto (fun τ : ℝ => (∫ ω in (1 : ℝ)..(1 / τ ^ 2), exp (-(τ * ω) ^ 2) / ω) / log (1 / τ))
      (nhdsWithin 0 (Set.Ioi 0)) (nhds 1) := by
  have hlog : Filter.Tendsto (fun τ : ℝ => log (1 / τ)) (nhdsWithin 0 (Set.Ioi 0)) Filter.atTop := by
    have : Filter.Tendsto (fun τ : ℝ => 1 / τ) (nhdsWithin 0 (Set.Ioi 0)) Filter.atTop := by
      simpa using tendsto_inv_nhdsGT_zero
    exact tendsto_log_atTop.comp this
  have hinv : Filter.Tendsto (fun τ : ℝ => (log (1 / τ))⁻¹) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) :=
    hlog.inv_tendsto_atTop
  -- squeeze 1 - (1/2)/L ≤ ratio ≤ 1 + c/L
  have hlo : Filter.Tendsto (fun τ : ℝ => 1 - 1 / 2 * (log (1 / τ))⁻¹) (nhdsWithin 0 (Set.Ioi 0))
      (nhds 1) := by simpa using (hinv.const_mul (1 / 2 : ℝ)).const_sub 1
  have hhi : Filter.Tendsto (fun τ : ℝ => 1 + exp (-1) / 2 * (log (1 / τ))⁻¹)
      (nhdsWithin 0 (Set.Ioi 0)) (nhds 1) := by
    simpa using (hinv.const_mul (exp (-1) / 2)).const_add 1
  have hev : ∀ᶠ τ in nhdsWithin (0 : ℝ) (Set.Ioi 0), 0 < τ ∧ τ < 1 / 3 := by
    have h1 : ∀ᶠ τ in nhdsWithin (0 : ℝ) (Set.Ioi 0), τ ∈ Set.Ioi (0:ℝ) := self_mem_nhdsWithin
    have h2 : ∀ᶠ τ in nhdsWithin (0 : ℝ) (Set.Ioi 0), τ < 1 / 3 :=
      nhdsWithin_le_nhds (Iio_mem_nhds (by norm_num))
    filter_upwards [h1, h2] with τ a b using ⟨a, b⟩
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' hlo hhi ?_ ?_
  · filter_upwards [hev] with τ ⟨h0, h3⟩
    have hL : 0 < log (1 / τ) := log_pos (by rw [lt_div_iff₀ h0]; linarith)
    have hΛ : 1 / τ ≤ 1 / τ ^ 2 := by
      rw [div_le_div_iff₀ h0 (by positivity)]; nlinarith
    have := (log_window h0 (by linarith) hΛ).1
    rw [le_div_iff₀ hL]
    have e : (1 - 1 / 2 * (log (1 / τ))⁻¹) * log (1 / τ) = log (1 / τ) - 1 / 2 := by
      field_simp
    linarith
  · filter_upwards [hev] with τ ⟨h0, h3⟩
    have hL : 0 < log (1 / τ) := log_pos (by rw [lt_div_iff₀ h0]; linarith)
    have hΛ : 1 / τ ≤ 1 / τ ^ 2 := by
      rw [div_le_div_iff₀ h0 (by positivity)]; nlinarith
    have := (log_window h0 (by linarith) hΛ).2
    rw [div_le_iff₀ hL]
    have e : (1 + exp (-1) / 2 * (log (1 / τ))⁻¹) * log (1 / τ) = log (1 / τ) + exp (-1) / 2 := by
      field_simp
    linarith

/-! ### Slice kinematics -/

/-- Spacelike slice: the Jacobian `ω^l`, the null fourth power `ω⁴` and the weight
`ω^{-s*}` with `s* = 5 + l` leave `1/ω`. -/
theorem spacelike_power (ω : ℝ) (hω : 0 < ω) (l : ℕ) :
    ω ^ l * ω ^ 4 / ω ^ (5 + l) = 1 / ω := by
  rw [← pow_add, show 5 + l = (l + 4) + 1 by ring, pow_succ]
  have : ω ^ (l + 4) ≠ 0 := pow_ne_zero _ hω.ne'
  field_simp
  ring

/-- Null cone in the variables `K_z = ω - 2A`, `K_⊥ = (Z, √ω y)`: the pair lies above threshold,
`ω² - |K|² > 4m²`, exactly when `|y|² < 4A - (4A² + |Z|² + 4m²)/ω`. -/
theorem null_cone (ω A Z2 y2 m : ℝ) (hω : 0 < ω) :
    4 * m ^ 2 < ω ^ 2 - ((ω - 2 * A) ^ 2 + Z2 + ω * y2) ↔
      y2 < 4 * A - (4 * A ^ 2 + Z2 + 4 * m ^ 2) / ω := by
  have e : ω ^ 2 - ((ω - 2 * A) ^ 2 + Z2 + ω * y2) - 4 * m ^ 2
      = ω * (4 * A - (4 * A ^ 2 + Z2 + 4 * m ^ 2) / ω - y2) := by
    field_simp; ring
  constructor
  · intro h
    have h' : 0 < ω * (4 * A - (4 * A ^ 2 + Z2 + 4 * m ^ 2) / ω - y2) := by linarith
    have := (mul_pos_iff_of_pos_left hω).mp h'
    linarith
  · intro h
    have : 0 < ω * (4 * A - (4 * A ^ 2 + Z2 + 4 * m ^ 2) / ω - y2) :=
      mul_pos hω (by linarith)
    linarith

/-- Inside the cone `0 < A < ω` (for `|y|², |Z|² ≥ 0`). -/
theorem null_cone_range {ω A Z2 y2 m : ℝ} (hω : 0 < ω) (hZ : 0 ≤ Z2) (hy : 0 ≤ y2)
    (h : y2 < 4 * A - (4 * A ^ 2 + Z2 + 4 * m ^ 2) / ω) : 0 < A ∧ A < ω := by
  have h1 : 0 < 4 * A - (4 * A ^ 2 + Z2 + 4 * m ^ 2) / ω := by linarith
  rw [sub_pos, div_lt_iff₀ hω] at h1
  have h2 : 0 < A * (ω - A) := by nlinarith [sq_nonneg m]
  by_contra hc
  rcases not_and_or.mp hc with hA | hA
  · have hA := not_lt.mp hA
    have : ω - A > 0 := by linarith
    nlinarith
  · have hA := not_lt.mp hA
    nlinarith

/-- With `y = 2√A u` the pair mass becomes `P² = 4Aω(1 - |u|²) - 4A² - |Z|²`. -/
theorem null_pair_mass (ω A Z2 u2 : ℝ) :
    4 * A * ω - 4 * A ^ 2 - Z2 - ω * (4 * A * u2) = 4 * A * ω * (1 - u2) - 4 * A ^ 2 - Z2 := by
  ring

/-- Null Jacobian: `ω^{r/2}` from `K_⊥ = √ω y` on `r` missing axes and the weight `ω^{-s*}`
with `s* = 5 + r/2`... in squared form: `(√ω)^r · ω⁴ · ω^{-(5+r/2)}` equals `1/ω`. -/
theorem null_power (ω : ℝ) (hω : 0 < ω) (r : ℕ) :
    sqrt ω ^ r * ω ^ 4 / (ω ^ 5 * sqrt ω ^ r) = 1 / ω := by
  have h1 : 0 < sqrt ω ^ r := pow_pos (sqrt_pos.mpr hω) r
  field_simp

end FNE.PaperIII.Thm2
