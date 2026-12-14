import FNE.PaperIIIGauss

/-!
# Paper III, Theorem 3 and Proposition 2 (exact coefficients, S060)

The Gamma slice integral `∫₀^∞ ω^{δ-1} e^{-τ²ω²} dω = ½ Γ(δ/2) τ^{-δ}`, the
standard-Gaussian sampler coefficient `Γ(δ/2)/2`, both explicit line coefficients
`C_F = 1/(15π⁴σ⁶)` (parallel) and `1/(30π⁴σ²)` (`n = -e_z`) with their deficit
constants `2U/(15π^{7/2}σ⁶τ)` and `U/(20π^{7/2}σ²)`, `2Γ(5/2) = 3√π/2`, the
zero-mass disk radius `4A(ω - A)`, and the exponent bookkeeping of Thm 3
(`α < β`, `b + 1 - s < β`, `(b+2-s)₊ < 2β`) for every row of its table.

Not formalized: the block Schur and Hilbert–Schmidt estimates themselves, the
cell volume bounds, the critical slice limits, and the asymptotic equivalences.
-/

open MeasureTheory Real Set

namespace FNE.PaperIII.Lines

/-- Paper III Thm 3: the critical slice `C_F/ω` times `ω^{s*-s}` against `e^{-τ²ω²}`
integrates to `½ Γ((s*-s)/2) Q^{s*-s}`, `Q = 1/τ`. -/
theorem slice_gamma {δ τ : ℝ} (hδ : 0 < δ) (hτ : 0 < τ) :
    ∫ ω in Ioi (0 : ℝ), ω ^ (δ - 1) * exp (-(τ ^ 2) * ω ^ (2 : ℝ))
      = Gamma (δ / 2) / 2 * (1 / τ) ^ δ := by
  rw [integral_rpow_mul_exp_neg_mul_rpow (by norm_num) (by linarith) (by positivity)]
  have e1 : (δ - 1 + 1) / 2 = δ / 2 := by ring
  have e2 : (τ ^ 2) ^ (-(δ - 1 + 1) / 2) = (1 / τ) ^ δ := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul hτ.le, one_div, Real.inv_rpow hτ.le,
      ← Real.rpow_neg hτ.le]
    congr 1; push_cast; ring
  rw [e1, e2]; ring

/-- Prop. 2 for the standard Gaussian sampler (`|ĝ(x)|² = e^{-x²}`):
`∫₀^∞ x^{δ-1} e^{-x²} dx = Γ(δ/2)/2`. -/
theorem std_gaussian_coeff {δ : ℝ} (hδ : 0 < δ) :
    ∫ x in Ioi (0 : ℝ), x ^ (δ - 1) * exp (-1 * x ^ (2 : ℝ)) = Gamma (δ / 2) / 2 := by
  have := slice_gamma hδ one_pos
  simpa using this

/-- `c₀ = π / (30 (2π)⁶)`. -/
noncomputable def c0 : ℝ := π / (30 * (2 * π) ^ 6)

/-- Line coefficient, parallel case: `128 π c₀ ∫₀^∞ A⁵ e^{-σ²A²} dA = 1/(15 π⁴ σ⁶)`. -/
theorem line_parallel {σ : ℝ} (hσ : 0 < σ) :
    128 * π * c0 * ∫ A in Ioi (0 : ℝ), A ^ (5 : ℝ) * exp (-(σ ^ 2) * A ^ (2 : ℝ))
      = 1 / (15 * π ^ 4 * σ ^ 6) := by
  rw [integral_rpow_mul_exp_neg_mul_rpow (by norm_num) (by norm_num) (by positivity)]
  have hG3 : Gamma 3 = 2 := by
    rw [show (3 : ℝ) = 2 + 1 by norm_num, Gamma_add_one (by norm_num),
      show (2 : ℝ) = 1 + 1 by norm_num, Gamma_add_one (by norm_num), Gamma_one]; norm_num
  rw [show ((5 : ℝ) + 1) / 2 = 3 by norm_num, hG3]
  rw [show (-((5 : ℝ) + 1) / 2) = ((-3 : ℤ) : ℝ) by norm_num, Real.rpow_intCast]
  unfold c0
  have hπ : 0 < π := pi_pos
  field_simp
  ring

/-- Line coefficient, `n = -e_z` (tangent to the enlarged plane):
`128 π c₀ ∫₀^∞ A e^{-σ²A²} dA = 1/(30 π⁴ σ²)`. -/
theorem line_tangent {σ : ℝ} (hσ : 0 < σ) :
    128 * π * c0 * ∫ A in Ioi (0 : ℝ), A ^ (1 : ℝ) * exp (-(σ ^ 2) * A ^ (2 : ℝ))
      = 1 / (30 * π ^ 4 * σ ^ 2) := by
  rw [integral_rpow_mul_exp_neg_mul_rpow (by norm_num) (by norm_num) (by positivity)]
  rw [show ((1 : ℝ) + 1) / 2 = 1 by norm_num, Gamma_one,
    show (-((1 : ℝ) + 1) / 2) = ((-1 : ℤ) : ℝ) by norm_num, Real.rpow_intCast]
  unfold c0
  have hπ : 0 < π := pi_pos
  field_simp
  ring

/-- Deficit for the parallel line (`s* = 2`, `s = 1`, `Γ(1/2) = √π`):
`2 U C_F Γ(1/2) τ^{-1} = 2U/(15 π^{7/2} σ⁶ τ)`. -/
theorem line_parallel_deficit {U σ τ : ℝ} (hσ : 0 < σ) (hτ : 0 < τ) :
    2 * U * (1 / (15 * π ^ 4 * σ ^ 6)) * Gamma (1 / 2) * τ⁻¹
      = 2 * U / (15 * π ^ ((7 : ℝ) / 2) * σ ^ 6 * τ) := by
  rw [Real.Gamma_one_half_eq]
  have hπ : 0 < π := pi_pos
  have e : π ^ ((7 : ℝ) / 2) = π ^ 4 / sqrt π := by
    rw [sqrt_eq_rpow, eq_div_iff (by positivity), ← Real.rpow_add hπ,
      show (7 : ℝ) / 2 + 1 / 2 = ((4 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
  rw [e]
  have hs : 0 < sqrt π := sqrt_pos.mpr hπ
  field_simp

/-- Deficit for `n = -e_z` (`s* = 6`, `s = 1`, `Γ(5/2) = 3√π/4`):
`2 U C_F Γ(5/2) = U/(20 π^{7/2} σ²)`. -/
theorem line_tangent_deficit {U σ : ℝ} (hσ : 0 < σ) :
    2 * U * (1 / (30 * π ^ 4 * σ ^ 2)) * Gamma (5 / 2)
      = U / (20 * π ^ ((7 : ℝ) / 2) * σ ^ 2) := by
  rw [FNE.PaperIII.Gauss.Gamma_five_halves]
  have hπ : 0 < π := pi_pos
  have e : π ^ ((7 : ℝ) / 2) = π ^ 4 / sqrt π := by
    rw [sqrt_eq_rpow, eq_div_iff (by positivity), ← Real.rpow_add hπ,
      show (7 : ℝ) / 2 + 1 / 2 = ((4 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
  rw [e]
  have hs : 0 < sqrt π := sqrt_pos.mpr hπ
  field_simp
  ring

/-- `2Γ(5/2) = 3√π/2`. -/
theorem two_Gamma_five_halves : 2 * Gamma (5 / 2) = 3 * sqrt π / 2 := by
  rw [FNE.PaperIII.Gauss.Gamma_five_halves]; ring

/-- Zero-mass transverse disk at fixed `ω, A`: radius² `ω(4A - 4A²/ω) = 4A(ω - A)`. -/
theorem disk_radius_sq {ω A : ℝ} (hω : 0 < ω) :
    ω * (4 * A - 4 * A ^ 2 / ω) = 4 * A * (ω - A) := by
  field_simp

/-- Thm 3 exponent bookkeeping: with `s ≥ 1`, `s < s*`, `2b + 1 < s*`, `b + 2 < s*`,
the block exponent `α = ½((b+2-s)₊ + (b-s)₊)` is below `β = (s*-s)/2`,
the comparable-band exponent `b + 1 - s` is below `β`, and the sharpness exponent
`(b+2-s)₊` is below `2β`. -/
theorem exponents_ok {b s ss : ℝ} (hs1 : 1 ≤ s) (hs : s < ss) (h1 : 2 * b + 1 < ss)
    (h2 : b + 2 < ss) :
    (max (b + 2 - s) 0 + max (b - s) 0) / 2 < (ss - s) / 2 ∧
    b + 1 - s < (ss - s) / 2 ∧ max (b + 2 - s) 0 < ss - s := by
  refine ⟨?_, by linarith, max_lt (by linarith) (by linarith)⟩
  rcases le_total (b + 2 - s) 0 with ha | ha <;> rcases le_total (b - s) 0 with hb | hb <;>
    simp only [max_eq_right, max_eq_left, ha, hb] <;> linarith

/-- The table of Paper III Thm 3 satisfies the hypotheses of `exponents_ok`:
spacelike rows `b = l`, `s* = 5 + l`, `l ≤ 3`; oblique null rows
`(r, b) = (0, 1), (1, 2), (2, 2)` with `s* = 5 + r/2`. -/
theorem table_rows :
    (∀ l : ℝ, 0 ≤ l → l ≤ 3 → 2 * l + 1 < 5 + l ∧ l + 2 < 5 + l) ∧
    (2 * (1 : ℝ) + 1 < 5 + 0 / 2 ∧ (1 : ℝ) + 2 < 5 + 0 / 2) ∧
    (2 * (2 : ℝ) + 1 < 5 + 1 / 2 ∧ (2 : ℝ) + 2 < 5 + 1 / 2) ∧
    (2 * (2 : ℝ) + 1 < 5 + 2 / 2 ∧ (2 : ℝ) + 2 < 5 + 2 / 2) := by
  refine ⟨fun l _ hl => ⟨by linarith, by linarith⟩, ?_, ?_, ?_⟩ <;> norm_num

end FNE.PaperIII.Lines
