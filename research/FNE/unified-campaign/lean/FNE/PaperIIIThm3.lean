import FNE.PaperIIIThm2
/-!
# Paper III, Theorem 3 and Proposition 2: subcritical scaling and block bounds (S065)

Draft 2.5, Section 5.

* `gamma_slice`: `∫₀^∞ ω^{δ−1} e^{−τ²ω²} dω = Γ(δ/2)/2 · τ^{−δ}` for `δ = s* − s > 0`, the
  gamma integral behind `D_s ∼ 2√(U C_F Γ(δ/2)) τ^{−δ/2}` (with `gauss_window` at `τ = 1`).
* `window_scaling`: for any profile `h`, `∫₀^∞ ω^{δ−1} h(τω) dω = τ^{−δ} ∫₀^∞ x^{δ−1} h(x) dx`,
  the substitution in Prop 2.
* `neg_mul_log_le`, `first_interval_pt`, `first_interval_int`: the parallel null block at
  `r = 2, s = 1`: `∫₀¹ 4πa log(Q/a)/(1+a) da ≤ 2π log Q + 4π`, i.e. `O(1 + log Q)`;
  `later_interval`: later energy intervals cost at most `log 2`.
* `band_split`, `band_log`: in the light-front band `a + c/a ∈ [K, 2K)` either `a ≥ K/2` or
  `c/a ≥ K/2`, with `a < 2K`; `∫_{K/2}^{2K} da/a = log 4`.
* `comparable_nu`, `comparable_tangent`, `comparable_graze`: for `K ≥ Q`,
  `Q K^{ν−s} ≤ Q^{1+ν−s}` (`s ≥ ν`), `Q³K^{−s} ≤ Q^{3−s}`, `Q√(Q/K) ≤ Q`.

The exponent comparisons `α < β`, `b + 1 − s < β`, `(b+2−s)₊ < 2β` are `exponents_ok` (S060).
-/

open Real MeasureTheory Set

namespace FNE.PaperIII.Thm3

/-- **Subcritical gamma integral.** For `δ = s* − s > 0`,
`∫₀^∞ ω^{δ−1} e^{−τ²ω²} dω = Γ(δ/2)/2 · τ^{−δ}`. -/
theorem gamma_slice {δ τ : ℝ} (hδ : 0 < δ) (hτ : 0 < τ) :
    ∫ ω in Ioi (0 : ℝ), ω ^ (δ - 1) * exp (-(τ ^ 2) * ω ^ (2 : ℝ))
      = Gamma (δ / 2) / 2 * τ ^ (-δ) := by
  rw [integral_rpow_mul_exp_neg_mul_rpow (by norm_num) (by linarith) (by positivity)]
  have e1 : (δ - 1 + 1) / 2 = δ / 2 := by ring
  have e2 : (τ ^ 2) ^ (-(δ - 1 + 1) / 2) = τ ^ (-δ) := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul hτ.le]
    congr 1; push_cast; ring
  rw [e1, e2]
  ring

/-- **Window scaling (Prop 2).** For any profile `h` and `τ > 0`,
`∫₀^∞ ω^{δ−1} h(τω) dω = τ^{−δ} ∫₀^∞ x^{δ−1} h(x) dx`. -/
theorem window_scaling (h : ℝ → ℝ) {δ τ : ℝ} (hτ : 0 < τ) :
    ∫ ω in Ioi (0 : ℝ), ω ^ (δ - 1) * h (τ * ω)
      = τ ^ (-δ) * ∫ x in Ioi (0 : ℝ), x ^ (δ - 1) * h x := by
  have hpt : ∀ ω ∈ Ioi (0 : ℝ), ω ^ (δ - 1) * h (τ * ω)
      = τ ^ (1 - δ) * ((τ * ω) ^ (δ - 1) * h (τ * ω)) := by
    intro ω hω
    rw [mul_rpow hτ.le (le_of_lt hω), ← mul_assoc, ← mul_assoc, ← rpow_add hτ]
    norm_num
  rw [setIntegral_congr_fun measurableSet_Ioi hpt, integral_const_mul,
    integral_comp_mul_left_Ioi (fun x => x ^ (δ - 1) * h x) 0 hτ, mul_zero, smul_eq_mul,
    ← mul_assoc]
  congr 1
  rw [← rpow_neg_one, ← rpow_add hτ]
  ring_nf

/-- Standard Gaussian window: `∫₀^∞ x^{δ−1} e^{−x²} dx = Γ(δ/2)/2`. -/
theorem gauss_window {δ : ℝ} (hδ : 0 < δ) :
    ∫ x in Ioi (0 : ℝ), x ^ (δ - 1) * exp (-1 * x ^ (2 : ℝ)) = Gamma (δ / 2) / 2 := by
  have := gamma_slice hδ one_pos
  simpa using this

/-! ### Parallel null case at `r = 2`, `s = 1` -/

/-- `−a log a ≤ 1 − a` on `(0, 1]` (indeed for all `a > 0`). -/
lemma neg_mul_log_le {a : ℝ} (ha : 0 < a) : -(a * log a) ≤ 1 - a := by
  have := log_le_sub_one_of_pos (inv_pos.mpr ha)
  rw [log_inv] at this
  have h := mul_le_mul_of_nonneg_left this ha.le
  rw [mul_sub, mul_inv_cancel₀ ha.ne', mul_one] at h
  linarith

/-- On `0 < a ≤ 1`, `a/(1+a) · log(Q/a) ≤ a log Q + 1` for `Q ≥ 1`. -/
theorem first_interval_pt {a Q : ℝ} (ha : 0 < a) (ha1 : a ≤ 1) (hQ : 1 ≤ Q) :
    a / (1 + a) * log (Q / a) ≤ a * log Q + 1 := by
  have hlQ : 0 ≤ log Q := log_nonneg hQ
  have hl : 0 ≤ log (Q / a) := log_nonneg (by rw [le_div_iff₀ ha]; linarith)
  have h1 : a / (1 + a) * log (Q / a) ≤ a * log (Q / a) := by
    apply mul_le_mul_of_nonneg_right _ hl
    rw [div_le_iff₀ (by linarith)]; nlinarith
  rw [log_div (by linarith) ha.ne'] at h1 ⊢
  have := neg_mul_log_le ha
  nlinarith

/-- **The `(1 + log Q)` block bound.** `∫₀¹ 4π a (log Q − log a)/(1+a) da ≤ 2π log Q + 4π`. -/
theorem first_interval_int {Q : ℝ} (hQ : 1 ≤ Q) :
    ∫ a in (0 : ℝ)..1, 4 * π * ((a * log Q - a * log a) / (1 + a))
      ≤ 2 * π * log Q + 4 * π := by
  have hc : ContinuousOn (fun a : ℝ => 4 * π * ((a * log Q - a * log a) / (1 + a)))
      (uIcc 0 1) := by
    apply ContinuousOn.mul continuousOn_const
    refine ContinuousOn.div
      ((continuous_id.mul continuous_const).sub Real.continuous_mul_log).continuousOn
      (continuous_const.add continuous_id).continuousOn (fun x hx => ?_)
    rw [uIcc_of_le zero_le_one] at hx
    show (1 : ℝ) + x ≠ 0
    linarith [hx.1]
  have hb : ∫ a in (0 : ℝ)..1, 4 * π * (a * log Q + 1) = 2 * π * log Q + 4 * π := by
    rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_add,
      intervalIntegral.integral_mul_const, integral_id]
    · simp; ring
    · exact (continuous_id.mul continuous_const).intervalIntegrable _ _
    · exact continuous_const.intervalIntegrable _ _
  rw [← hb]
  apply intervalIntegral.integral_mono_on zero_le_one hc.intervalIntegrable
    (by apply Continuous.intervalIntegrable; fun_prop)
  intro a ha
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  rcases eq_or_lt_of_le ha.1 with h0 | h0
  · subst h0; simp
  · have := first_interval_pt h0 ha.2 hQ
    rw [log_div (by linarith) h0.ne'] at this
    have e : (a * log Q - a * log a) / (1 + a) = a / (1 + a) * (log Q - log a) := by ring
    rw [e]; exact this

/-- Energy intervals after the first: `log((n+1)Q/(nQ)) ≤ log 2` for `n ≥ 1`. -/
theorem later_interval (n Q : ℝ) (hn : 1 ≤ n) (hQ : 0 < Q) :
    log ((n + 1) * Q / (n * Q)) ≤ log 2 := by
  apply log_le_log (by positivity)
  rw [div_le_iff₀ (by positivity)]; nlinarith

/-! ### Band volumes and comparable-band exponents -/

/-- Light-front band split: `E = a + c/a ∈ [K, 2K)` forces `a < 2K` and
(`a ≥ K/2` or `c/a ≥ K/2`). -/
theorem band_split {a c K : ℝ} (ha : 0 < a) (hc : 0 ≤ c) (h1 : K ≤ a + c / a)
    (h2 : a + c / a < 2 * K) : a < 2 * K ∧ (K / 2 ≤ a ∨ K / 2 ≤ c / a) := by
  have : 0 ≤ c / a := div_nonneg hc ha.le
  refine ⟨by linarith, ?_⟩
  by_contra hh
  push Not at hh
  linarith [hh.1, hh.2]

/-- `∫ da/a` over `[K/2, 2K)` is `log 4`. -/
theorem band_log {K : ℝ} (hK : 0 < K) : ∫ a in (K / 2)..(2 * K), a⁻¹ = log 4 := by
  rw [integral_inv_of_pos (by positivity) (by positivity)]
  congr 1; field_simp; norm_num

/-- Comparable high bands `K ≥ Q ≥ 1`: `Q K^{ν−s} ≤ Q^{1+ν−s}` when `s ≥ ν`. -/
theorem comparable_nu {Q K ν s : ℝ} (hQ : 0 < Q) (hKQ : Q ≤ K) (hs : ν ≤ s) :
    Q * K ^ (ν - s) ≤ Q ^ (1 + ν - s) := by
  have : K ^ (ν - s) ≤ Q ^ (ν - s) := rpow_le_rpow_of_nonpos hQ hKQ (by linarith)
  calc Q * K ^ (ν - s) ≤ Q * Q ^ (ν - s) := mul_le_mul_of_nonneg_left this hQ.le
    _ = Q ^ (1 + ν - s) := by
      rw [show 1 + ν - s = 1 + (ν - s) by ring, rpow_add hQ, rpow_one]

/-- Tangent `ν = 2`: `Q³ K^{−s} ≤ Q^{3−s}` for `K ≥ Q`, `s ≥ 0`. -/
theorem comparable_tangent {Q K s : ℝ} (hQ : 0 < Q) (hKQ : Q ≤ K) (hs : 0 ≤ s) :
    Q ^ (3 : ℝ) * K ^ (-s) ≤ Q ^ (3 - s) := by
  have : K ^ (-s) ≤ Q ^ (-s) := rpow_le_rpow_of_nonpos hQ hKQ (by linarith)
  calc Q ^ (3 : ℝ) * K ^ (-s) ≤ Q ^ (3 : ℝ) * Q ^ (-s) :=
        mul_le_mul_of_nonneg_left this (by positivity)
    _ = Q ^ (3 - s) := by rw [← rpow_add hQ]; ring_nf

/-- `ν = 1` grazing term: `Q √(Q/K) ≤ Q` for `K ≥ Q`. -/
theorem comparable_graze {Q K : ℝ} (hQ : 0 < Q) (hKQ : Q ≤ K) : Q * sqrt (Q / K) ≤ Q := by
  have : sqrt (Q / K) ≤ 1 := by
    rw [sqrt_le_one]; exact (div_le_one (by linarith)).mpr hKQ
  nlinarith [sqrt_nonneg (Q / K)]

end FNE.PaperIII.Thm3
