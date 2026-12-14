import FNE.PaperIIIProp1Steps
/-!
# Paper III, Proposition 2: the explicit line coefficients (S077)

* `line_moment5`, `line_moment1` : `∫₀^∞ A⁵ e^{-σ²A²} = 1/σ⁶` and `∫₀^∞ A e^{-σ²A²} = 1/(2σ²)`.
* `line_consistency`, `c0_value` : the two printed coefficients `C_F = 1/(15π⁴σ⁶)` (parallel line)
  and `C_F = 1/(30π⁴σ²)` (oblique direction `n = −e_z`) are consistent with one normalisation
  `128π c₀ = 1/(15π⁴)`, i.e. `c₀ = 1/(1920π⁵)`.
* `line_one_coeff`, `line_six_coeff`, `two_gamma_five_halves` : with the standard Gaussian
  (`∫₀^∞ x^{δ-1}|ĝ|² = Γ(δ/2)/2`, `gauss_window`) and the reading `lim τ^{δ/2} D_s = 2√(U C_F ∫…)`,
  the deficit coefficients are `2U/(15π^{7/2}σ⁶)` at `δ = 1` and `U/(20π^{7/2}σ²)` at `δ = 5`,
  exactly as printed; `2Γ(5/2) = 3√π/2`.
* `disk_area` : the zero-mass transverse disk has area `4πA(ω − A)`.

Not here: the slice limit itself, positivity by continuity of `ĝ` at zero, and the critical slice.
-/

noncomputable section

namespace FNE.PaperIII.Prop2Line

open Real MeasureTheory Set

/-- `∫₀^∞ A⁵ e^{-σ²A²} dA = 1/σ⁶`. -/
theorem line_moment5 {σ : ℝ} (hσ : 0 < σ) :
    ∫ A in Ioi (0 : ℝ), A ^ (5 : ℝ) * exp (-(σ ^ 2) * A ^ (2 : ℝ)) = 1 / σ ^ 6 := by
  rw [integral_rpow_mul_exp_neg_mul_rpow (by norm_num) (by norm_num) (by positivity)]
  norm_num
  rw [← pow_mul]; ring

/-- `∫₀^∞ A e^{-σ²A²} dA = 1/(2σ²)`. -/
theorem line_moment1 {σ : ℝ} (hσ : 0 < σ) :
    ∫ A in Ioi (0 : ℝ), A ^ (1 : ℝ) * exp (-(σ ^ 2) * A ^ (2 : ℝ)) = 1 / (2 * σ ^ 2) := by
  rw [integral_rpow_mul_exp_neg_mul_rpow (by norm_num) (by norm_num) (by positivity)]
  norm_num
  exact rpow_neg_one _

/-- The two printed line coefficients are mutually consistent: if
`128π c₀ ∫ A⁵ e^{-σ²A²} = 1/(15π⁴σ⁶)` then `128π c₀ ∫ A e^{-σ²A²} = 1/(30π⁴σ²)`. -/
theorem line_consistency {σ c0 : ℝ} (hσ : 0 < σ)
    (h : 128 * π * c0 * (1 / σ ^ 6) = 1 / (15 * π ^ 4 * σ ^ 6)) :
    128 * π * c0 * (1 / (2 * σ ^ 2)) = 1 / (30 * π ^ 4 * σ ^ 2) := by
  have hc : 128 * π * c0 = 1 / (15 * π ^ 4) := by
    have hs : σ ^ 6 ≠ 0 := by positivity
    field_simp at h ⊢
    nlinarith [h]
  rw [hc]; field_simp; ring

/-- The normalisation that both satisfy: `c₀ = 1/(1920 π⁵)`. -/
theorem c0_value {σ : ℝ} (hσ : 0 < σ) :
    128 * π * (1 / (1920 * π ^ 5)) * (1 / σ ^ 6) = 1 / (15 * π ^ 4 * σ ^ 6) := by
  have := pi_pos
  field_simp; ring

/-- Prop 2's deficit law with the standard Gaussian, read as `D² ∼ 4 U C_F Γ(δ/2)/2 · τ^{-δ}`,
reproduces the first explicit line: `2 U C_F Γ(1/2) = 2U/(15π^{7/2}σ⁶)` for
`C_F = 1/(15π⁴σ⁶)`. -/
theorem line_one_coeff {σ U : ℝ} (hσ : 0 < σ) :
    4 * U * (1 / (15 * π ^ 4 * σ ^ 6)) * Gamma (1 / 2) / 2 =
      2 * U / (15 * π ^ (7 / 2 : ℝ) * σ ^ 6) := by
  have hp := pi_pos
  rw [Gamma_one_half_eq, show π ^ (7 / 2 : ℝ) = π ^ 4 / √π by
    rw [sqrt_eq_rpow, ← rpow_natCast, ← rpow_sub hp]; norm_num]
  have : 0 < √π := sqrt_pos.2 hp
  field_simp
  ring

/-- And the oblique direction (`s* = 6`, `δ = 5`): `2 U C_F Γ(5/2) = U/(20π^{7/2}σ²)` for
`C_F = 1/(30π⁴σ²)`, using `2Γ(5/2) = 3√π/2`. -/
theorem line_six_coeff {σ U : ℝ} (hσ : 0 < σ) :
    4 * U * (1 / (30 * π ^ 4 * σ ^ 2)) * Gamma (5 / 2) / 2 =
      U / (20 * π ^ (7 / 2 : ℝ) * σ ^ 2) := by
  have hp := pi_pos
  rw [FNE.PaperIII.Prop1Steps.gamma_five_halves, show π ^ (7 / 2 : ℝ) = π ^ 4 / √π by
    rw [sqrt_eq_rpow, ← rpow_natCast, ← rpow_sub hp]; norm_num]
  have : 0 < √π := sqrt_pos.2 hp
  field_simp
  ring

theorem two_gamma_five_halves : 2 * Gamma (5 / 2) = 3 * √π / 2 := by
  rw [FNE.PaperIII.Prop1Steps.gamma_five_halves]; ring

/-- Zero-mass transverse disk: `|x⊥|² ≤ 4A(ω − A)` has area `π · 4A(ω − A) = 4πA(ω − A)`. -/
theorem disk_area (A ω : ℝ) : π * (4 * A * (ω - A)) = 4 * π * A * (ω - A) := by ring

end FNE.PaperIII.Prop2Line
