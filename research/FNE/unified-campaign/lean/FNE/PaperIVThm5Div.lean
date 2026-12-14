import FNE.PaperIVProp1Steps
/-!
# Paper IV, Theorem 5 and Proposition 7: divergence and sharpness steps (S072)

The summation steps of the Thm 5 divergence and of the Prop 7 sharpness claim, with
`Ω_j = Ω₀ 2^j` and `c_j = c 2^{-j}`:

* `amp_const` : the amplitude scale `Ω_j c_j = Ω₀ c` is constant in `j`.
* `partial_sums_unbounded`, `not_summable_sq` : amplitudes bounded below on the disjoint output
  balls give a divergent squared norm ("the squared norm diverges by summing the balls").
* `sobolev_sum_summable`, `sobolev_sum_one_diverges` : `∑ Ω_j^{2s-2}` is finite for every
  `s < 1` and infinite at `s = 1`, so the exponent one in Prop 7 cannot be lowered.
* `smoothing_diverges`, `gauss_weight_tendsto` : Gaussian time smoothing multiplies by weights
  tending to one, so finite partial sums give divergence in the vanishing-width limit.
* `massless_band` : the massless compact example of Section 8.1, each band contributes at least
  `1 - 2c` to the trace supremum.
* `split_sq` : the scalar form of `C*C ≤ 2(C-D)*(C-D) + 2D*D`.
* `b_cube_lt_one` : the mass-check factor `u^{3/2}/(4m²+u)^{3/2}` lies in `[0,1)`.

Not here: the Fourier construction of the sampler, the lower bound of the number amplitude on each
output ball, the neutral-sector positron packet, and the large-mass asymptotic of `J0`.
-/

noncomputable section

namespace FNE.PaperIV.Thm5Div

open Filter Topology Finset

/-- With `Ω_j = Ω₀ 2^j` and `c_j = c 2^{-j}`, the amplitude scale `Ω_j c_j` is the constant `Ω₀ c`. -/
theorem amp_const (Ω₀ c : ℝ) (j : ℕ) : (Ω₀ * 2 ^ j) * (c * (2 ^ j)⁻¹) = Ω₀ * c := by
  have : (2 : ℝ) ^ j ≠ 0 := pow_ne_zero _ two_ne_zero
  field_simp

/-- Squared amplitudes bounded below by `κ² > 0` on every ball give unbounded partial sums. -/
theorem partial_sums_unbounded (a : ℕ → ℝ) (κ : ℝ) (hκ : 0 < κ) (ha : ∀ j, κ ≤ a j) (B : ℝ) :
    ∃ N, B < ∑ j ∈ range N, a j ^ 2 := by
  obtain ⟨N, hN⟩ := exists_nat_gt (B / κ ^ 2)
  refine ⟨N, ?_⟩
  have h1 : ∀ j ∈ range N, κ ^ 2 ≤ a j ^ 2 := fun j _ =>
    pow_le_pow_left₀ hκ.le (ha j) 2
  have h2 := Finset.sum_le_sum h1
  simp only [sum_const, card_range, nsmul_eq_mul] at h2
  have hk2 : 0 < κ ^ 2 := by positivity
  have : B < N * κ ^ 2 := by
    rw [div_lt_iff₀ hk2] at hN; linarith
  linarith

/-- Hence the squared amplitudes are not summable. -/
theorem not_summable_sq (a : ℕ → ℝ) (κ : ℝ) (hκ : 0 < κ) (ha : ∀ j, κ ≤ a j) :
    ¬ Summable (fun j => a j ^ 2) := by
  intro hs
  obtain ⟨N, hN⟩ := partial_sums_unbounded a κ hκ ha (∑' j, a j ^ 2)
  have := hs.sum_le_tsum (range N) (fun j _ => sq_nonneg (a j))
  linarith

/-- Temporal Sobolev sum of the copies: `∑ (Ω₀ 2^j)^(2s-2)` is finite for every `s < 1`. -/
theorem sobolev_sum_summable (Ω₀ s : ℝ) (hΩ : 0 < Ω₀) (hs : s < 1) :
    Summable (fun j : ℕ => (Ω₀ * 2 ^ j) ^ (2 * s - 2)) := by
  have hq0 : 0 < (2 : ℝ) ^ (2 * s - 2) := by positivity
  have hq1 : (2 : ℝ) ^ (2 * s - 2) < 1 :=
    Real.rpow_lt_one_of_one_lt_of_neg (by norm_num) (by linarith)
  have heq : (fun j : ℕ => (Ω₀ * 2 ^ j) ^ (2 * s - 2)) =
      fun j : ℕ => Ω₀ ^ (2 * s - 2) * ((2 : ℝ) ^ (2 * s - 2)) ^ j := by
    ext j
    rw [Real.mul_rpow hΩ.le (by positivity), ← Real.rpow_natCast, ← Real.rpow_natCast,
      ← Real.rpow_mul (by norm_num), ← Real.rpow_mul (by norm_num), mul_comm (j : ℝ)]
  rw [heq]
  exact (summable_geometric_of_lt_one hq0.le hq1).mul_left _

/-- At the exponent `s = 1` the sum has constant terms and diverges. -/
theorem sobolev_sum_one_diverges (Ω₀ : ℝ) :
    ¬ Summable (fun j : ℕ => (Ω₀ * 2 ^ j) ^ (2 * (1 : ℝ) - 2)) := by
  have : (fun j : ℕ => (Ω₀ * 2 ^ j) ^ (2 * (1 : ℝ) - 2)) = fun _ => (1 : ℝ) := by
    ext j; norm_num
  rw [this]
  intro h
  have := h.tendsto_atTop_zero
  have h1 : Tendsto (fun _ : ℕ => (1 : ℝ)) atTop (𝓝 1) := tendsto_const_nhds
  exact one_ne_zero (tendsto_nhds_unique h1 this)

/-- Gaussian time smoothing: if a smoothed squared norm dominates weighted partial sums whose
nonnegative weights tend to one, and the unweighted partial sums are unbounded, the smoothed norm
diverges in the limit of vanishing width. -/
theorem smoothing_diverges {S : ℝ → ℝ} {g : ℝ → ℕ → ℝ} (a : ℕ → ℝ)
    (hg : ∀ j, Tendsto (fun τ => g τ j) (𝓝[>] 0) (𝓝 1))
    (hS : ∀ τ > 0, ∀ N, ∑ j ∈ range N, g τ j * a j ≤ S τ)
    (hunb : ∀ B, ∃ N, B < ∑ j ∈ range N, a j) :
    Tendsto S (𝓝[>] 0) atTop := by
  rw [tendsto_atTop]
  intro B
  obtain ⟨N, hN⟩ := hunb (B + 1)
  have hlim : Tendsto (fun τ => ∑ j ∈ range N, g τ j * a j) (𝓝[>] 0)
      (𝓝 (∑ j ∈ range N, 1 * a j)) :=
    tendsto_finsetSum _ (fun j _ => (hg j).mul_const (a j))
  simp only [one_mul] at hlim
  have hev : ∀ᶠ τ in 𝓝[>] (0 : ℝ), B < ∑ j ∈ range N, g τ j * a j :=
    hlim.eventually (lt_mem_nhds (by linarith))
  filter_upwards [hev, self_mem_nhdsWithin] with τ h1 h2
  exact (h1.trans_le (hS τ h2 N)).le

/-- The Gaussian weight `exp(-τ² t²)` tends to one as `τ → 0`. -/
theorem gauss_weight_tendsto (t : ℝ) :
    Tendsto (fun τ : ℝ => Real.exp (-(τ ^ 2 * t ^ 2))) (𝓝[>] 0) (𝓝 1) := by
  have : Tendsto (fun τ : ℝ => Real.exp (-(τ ^ 2 * t ^ 2))) (𝓝 0) (𝓝 1) := by
    have hc : Continuous (fun τ : ℝ => Real.exp (-(τ ^ 2 * t ^ 2))) := by fun_prop
    simpa using hc.tendsto 0
  exact this.mono_left nhdsWithin_le_nhds

/-- Massless compact example (Section 8.1): a band of `2^j` packets with singular value `2^{-j/2}`
and energies below `2^{1-j}` contributes at least `1 - 2c` to the trace supremum. -/
theorem massless_band (j : ℕ) (c : ℝ) (hc : 0 ≤ c) (e : Fin (2 ^ j) → ℝ)
    (he : ∀ i, e i < 2 * (2 ^ j)⁻¹) :
    1 - 2 * c ≤ ∑ i, ((2 ^ j)⁻¹ - c * e i) := by
  have h2 : (0 : ℝ) < 2 ^ j := by positivity
  have hb : ∀ i ∈ (univ : Finset (Fin (2 ^ j))), (2 ^ j)⁻¹ - c * (2 * (2 ^ j)⁻¹) ≤
      (2 ^ j)⁻¹ - c * e i := fun i _ => by
    have := mul_le_mul_of_nonneg_left (he i).le hc
    linarith
  have := Finset.sum_le_sum hb
  simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul] at this
  have hc' : ((2 ^ j : ℕ) : ℝ) * ((2 ^ j)⁻¹ - c * (2 * (2 ^ j)⁻¹)) = 1 - 2 * c := by
    push_cast; field_simp
  linarith

/-- The operator splitting `C*C ≤ 2(C-D)*(C-D) + 2D*D`, in its scalar (pointwise) form. -/
theorem split_sq (x y : ℝ) : x ^ 2 ≤ 2 * (x - y) ^ 2 + 2 * y ^ 2 := by
  nlinarith [sq_nonneg (x - 2 * y)]

/-- Mass check substitution: `u = ω² - |z|² - 4m²` gives `du = 2ω dω`, and
`b³ = u^{3/2}/(4m² + u)^{3/2}` lies in `[0,1)` for `m > 0`, `u ≥ 0`. -/
theorem b_cube_lt_one (m u : ℝ) (hm : 0 < m) (hu : 0 ≤ u) :
    0 ≤ u ^ (3 / 2 : ℝ) / (4 * m ^ 2 + u) ^ (3 / 2 : ℝ) ∧
      u ^ (3 / 2 : ℝ) / (4 * m ^ 2 + u) ^ (3 / 2 : ℝ) < 1 := by
  have hpos : 0 < 4 * m ^ 2 + u := by positivity
  refine ⟨by positivity, ?_⟩
  rw [div_lt_one (by positivity)]
  exact Real.rpow_lt_rpow hu (by nlinarith) (by norm_num)

end FNE.PaperIV.Thm5Div
