import FNE.PaperIVThm7Schur
import Mathlib.MeasureTheory.Integral.Gamma
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
/-!
# Paper III, Proposition 1: the Gaussian-width constants (S076)

The exact integrals behind the explicit asymptotics after Prop 1.

* `gauss_moment` : `∫₀^∞ ω^a e^{-τ²ω²} dω = Γ((a+1)/2) τ^{-(a+1)}/2`, the substitution `x = τω`.
* `deficit_moment`, `sqrt_scaling` : at `a = 4 − s` this gives `Γ((5−s)/2) τ^{-(5−s)}/2`, whose
  square root scales as `τ^{-(5−s)/2}`, the form of `D_s` for `1 ≤ s < 5`.
* `log_endpoint` : at `s = 5`, `∫₁^{1/τ} dω/ω = log(1/τ)`.
* `gamma_five_halves`, `null_fourth_moment` : `Γ(5/2) = 3√π/4` and
  `∫₀^∞ A⁴ e^{-κA²} dA = 3√π/(8κ^{5/2})`, the aligned null width's "remaining fourth moment".
* `endpoint_coeff`, `transverse_gauss` : `b³(1/3 − b²/5) = 2/15` at `b = 1`, and the transverse
  Gaussian `∫ e^{-a x²} = √(π/a)`.

Not here: the dominated-convergence limit giving `C_w = ‖w‖²/(240π²)`, the comparison of the `B₀`
integral with the Gaussian logarithm, and the covariance completion to `π/√det Σ_qq`.
-/

noncomputable section

namespace FNE.PaperIII.Prop1Steps

open Real MeasureTheory Set intervalIntegral

/-- The time-smoothing moment: `∫₀^∞ ω^a e^{-τ²ω²} dω = Γ((a+1)/2) τ^{-(a+1)} / 2` (the
substitution `x = τω`). -/
theorem gauss_moment {a τ : ℝ} (ha : -1 < a) (hτ : 0 < τ) :
    ∫ ω in Ioi (0 : ℝ), ω ^ a * exp (-(τ ^ 2) * ω ^ (2 : ℝ)) =
      Gamma ((a + 1) / 2) * τ ^ (-(a + 1)) / 2 := by
  rw [integral_rpow_mul_exp_neg_mul_rpow (by norm_num) ha (by positivity)]
  have : (τ ^ 2) ^ (-(a + 1) / 2) = τ ^ (-(a + 1)) := by
    rw [← rpow_natCast, ← rpow_mul hτ.le]; congr 1; push_cast; ring
  rw [this]; ring

/-- At order `s` the weight `ω^{4-s}` gives `Γ((5-s)/2) τ^{-(5-s)}/2`, the scaling behind
`D_s ∼ √(2 U C_w Γ((5-s)/2)) τ^{-(5-s)/2}` for `1 ≤ s < 5`. -/
theorem deficit_moment {s τ : ℝ} (hs : s < 5) (hτ : 0 < τ) :
    ∫ ω in Ioi (0 : ℝ), ω ^ (4 - s) * exp (-(τ ^ 2) * ω ^ (2 : ℝ)) =
      Gamma ((5 - s) / 2) * τ ^ (-(5 - s)) / 2 := by
  rw [gauss_moment (by linarith) hτ]; ring_nf

/-- The square root of that moment scales as `τ^{-(5-s)/2}`. -/
theorem sqrt_scaling {s τ : ℝ} (hτ : 0 < τ) :
    √(τ ^ (-(5 - s))) = τ ^ (-(5 - s) / 2) := by
  rw [sqrt_eq_rpow, ← rpow_mul hτ.le]; ring_nf

/-- `Γ(5/2) = 3√π/4`. -/
theorem gamma_five_halves : Gamma (5 / 2) = 3 * √π / 4 := by
  have h := Real.Gamma_nat_add_half 2
  norm_num at h
  exact h

/-- The null-width fourth moment: `∫₀^∞ A⁴ e^{-κA²} dA = 3√π/(8κ^{5/2})`. -/
theorem null_fourth_moment {κ : ℝ} (hκ : 0 < κ) :
    ∫ A in Ioi (0 : ℝ), A ^ (4 : ℝ) * exp (-κ * A ^ (2 : ℝ)) = 3 * √π / (8 * κ ^ (5 / 2 : ℝ)) := by
  rw [integral_rpow_mul_exp_neg_mul_rpow (by norm_num) (by norm_num) hκ]
  norm_num
  rw [gamma_five_halves, rpow_neg hκ.le]
  field_simp
  ring

/-- The `s = 5` endpoint: integrating `1/ω` up to `1/τ` gives `log(1/τ)`. -/
theorem log_endpoint {τ : ℝ} (hτ : 0 < τ) :
    ∫ ω in (1 : ℝ)..(1 / τ), ω⁻¹ = log (1 / τ) := by
  rw [integral_inv_of_pos (by norm_num) (by positivity)]
  simp

/-- The `B₀` integrand at `b = 1`: `b³(1/3 − b²/5) = 2/15`. -/
theorem endpoint_coeff : (1 : ℝ) ^ 3 * (1 / 3 - 1 ^ 2 / 5) = 2 / 15 := by norm_num

/-- The one-dimensional transverse Gaussian: `∫ e^{-a x²} = √(π/a)`. -/
theorem transverse_gauss (a : ℝ) : ∫ x : ℝ, exp (-a * x ^ 2) = √(π / a) :=
  integral_gaussian a

end FNE.PaperIII.Prop1Steps
