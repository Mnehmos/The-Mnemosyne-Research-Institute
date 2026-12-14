import FNE.PaperIVThm1
import Mathlib.MeasureTheory.Integral.Gamma
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral

/-!
# Paper III, Proposition 1 and the aligned null width (Gaussian steps, S060)

The Gaussian time-weighting moment `∫₀^∞ ω^{4-s} e^{-τ²ω²} dω = Γ((5-s)/2)/(2τ^{5-s})`
for `s < 5`, the resulting deficit law `√(2 U C_w Γ((5-s)/2)) τ^{-(5-s)/2}`,
`Γ(5/2) = 3√π/4`, the null fourth moment `∫₀^∞ a⁴ e^{-κa²} da = 3√π/(8κ^{5/2})`,
the `B₀` constant `2/15`, and the endpoint cutoff integral `log(1/τ)`.

Not formalized: the dominated-convergence limit `C_w = ‖w‖²/(240π²)`, the
asymptotic equivalences themselves (`∼`), the hard/soft upper estimate, and the
logarithmic asymptotics of the Gaussian-damped endpoint integral.
-/

open MeasureTheory Real Set

namespace FNE.PaperIII.Gauss

/-- Gaussian time weighting (Paper III Prop. 1): for `s < 5`, `τ > 0`,
`∫₀^∞ ω^{4-s} e^{-τ²ω²} dω = Γ((5-s)/2) / (2 τ^{5-s})`. -/
theorem gauss_moment {s τ : ℝ} (hs : s < 5) (hτ : 0 < τ) :
    ∫ ω in Ioi (0 : ℝ), ω ^ (4 - s) * exp (-(τ ^ 2) * ω ^ (2 : ℝ))
      = Gamma ((5 - s) / 2) / 2 * τ ^ (-(5 - s)) := by
  rw [integral_rpow_mul_exp_neg_mul_rpow (by norm_num) (by linarith) (by positivity)]
  have e1 : (4 - s + 1) / 2 = (5 - s) / 2 := by ring
  have e2 : (τ ^ 2) ^ (-(4 - s + 1) / 2) = τ ^ (-(5 - s)) := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul hτ.le]
    congr 1; push_cast; ring
  rw [e1, e2]
  ring

/-- The resulting deficit law: `2√(U · C_w · (Γ/2) τ^{s-5}) = √(2 U C_w Γ) τ^{-(5-s)/2}`. -/
theorem deficit_power {U C G s τ : ℝ} (hU : 0 ≤ U) (hC : 0 ≤ C) (hG : 0 ≤ G) (hτ : 0 < τ) :
    2 * sqrt (U * (C * (G / 2 * τ ^ (-(5 - s)))))
      = sqrt (2 * U * C * G) * τ ^ (-(5 - s) / 2) := by
  have hp : 0 ≤ τ ^ (-(5 - s)) := by positivity
  have e : U * (C * (G / 2 * τ ^ (-(5 - s)))) = (2 * U * C * G) * τ ^ (-(5 - s)) / 4 := by ring
  rw [e, sqrt_div' _ (by norm_num : (0:ℝ) ≤ 4), sqrt_mul (by positivity)]
  have h4 : sqrt 4 = 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, sqrt_sq (by norm_num)]
  have hτs : sqrt (τ ^ (-(5 - s))) = τ ^ (-(5 - s) / 2) := by
    rw [sqrt_eq_rpow, ← Real.rpow_mul hτ.le]; congr 1; ring
  rw [h4, hτs]
  ring

/-- `Γ(5/2) = 3√π/4`. -/
theorem Gamma_five_halves : Gamma (5 / 2) = 3 * sqrt π / 4 := by
  have h1 : Gamma (5 / 2) = (3 / 2) * Gamma (3 / 2) := by
    rw [show (5 / 2 : ℝ) = 3 / 2 + 1 by norm_num, Gamma_add_one (by norm_num)]
  have h2 : Gamma (3 / 2) = (1 / 2) * Gamma (1 / 2) := by
    rw [show (3 / 2 : ℝ) = 1 / 2 + 1 by norm_num, Gamma_add_one (by norm_num)]
  rw [h1, h2, Real.Gamma_one_half_eq]
  ring

/-- Null-width fourth moment (Paper III, aligned null width):
`∫₀^∞ a⁴ e^{-κ a²} da = 3√π / (8 κ^{5/2})`. -/
theorem null_fourth_moment {κ : ℝ} (hκ : 0 < κ) :
    ∫ a in Ioi (0 : ℝ), a ^ (4 : ℝ) * exp (-κ * a ^ (2 : ℝ))
      = 3 * sqrt π / (8 * κ ^ ((5 : ℝ) / 2)) := by
  rw [integral_rpow_mul_exp_neg_mul_rpow (by norm_num) (by norm_num) hκ]
  rw [show ((4 : ℝ) + 1) / 2 = 5 / 2 by norm_num, Gamma_five_halves,
    show -((4 : ℝ) + 1) / 2 = -(5 / 2) by norm_num, Real.rpow_neg hκ.le]
  have : 0 < κ ^ ((5 : ℝ) / 2) := by positivity
  field_simp
  ring

/-- The `B₀` integrand constant: `1/3 - 1/5 = 2/15` (value of `b³(1/3 - b²/5)` at `b = 1`). -/
theorem b_limit : (1 : ℝ) ^ 3 * (1 / 3 - 1 ^ 2 / 5) = 2 / 15 := by norm_num

/-- Endpoint `s = 5`: integrating `1/ω` up to order `1/τ` gives `log(1/τ)`. -/
theorem cutoff_log {τ : ℝ} (hτ : 0 < τ) :
    ∫ ω in (1 : ℝ)..(1 / τ), ω⁻¹ = log (1 / τ) := by
  rw [integral_inv_of_pos one_pos (by positivity), div_one]

end FNE.PaperIII.Gauss
