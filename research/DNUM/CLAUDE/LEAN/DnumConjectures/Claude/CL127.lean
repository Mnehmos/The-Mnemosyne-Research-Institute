import DnumConjectures.Common.StaticSpherical

/-!
# CL-127-PROVED — proper-mass bound on gravitational redshift

Lineage: **CLAUDE-DNUM** (verification layer). Ledger: `SHARED/CLAIMS_LEDGER.md` CL-127
(conjecture, E82) superseded by CL-127-PROVED (E83). The paper proof is in
`MATH/CL127_proof.md` (unrefereed; checked symbolically and numerically by E86). Prior art is
snippet-level only ("recalled"); no novelty claim.

Status for Lean: **proved on paper, not yet proved in Lean.** Every `sorry` below is an
open formalization target, not an open mathematical question.

Targets, in suggested order:

1. `calibration_slope_v`, `calibration_slope_u`, `b_zero` — **proved in Lean** (these
   confirm the encoding of §4 Steps 1–2 matches the paper).
2. `beta_pos` — one-variable cubic positivity on `(0, 1]` (`nlinarith`/`polyrith`, or
   interval splitting at `√2/4`).
3. `calibration_nonneg` — the pointwise claim of §4 (Steps 1–3).
4. `cl127` — §5, integration of the calibration along a `Profile`.
5. `lnD_le_two_sqrt_two_Mp` — the corollary `M_p ≥ R_c ln D / (2√2)`.
-/

namespace Dnum.Claude.CL127

open Real

/-- `k = √2/4`. -/
noncomputable def k : ℝ := Real.sqrt 2 / 4

/-- The `x`-part of the calibration, `b(0) = 0`. -/
noncomputable def b (x : ℝ) : ℝ :=
  x - Real.log (1 - x) + 3 * Real.sqrt 2 * Real.sqrt (1 - x)
    - Real.sqrt 2 * (2 - x) / (4 * Real.sqrt (1 - x)) - 5 * Real.sqrt 2 / 2

/-- `b′(x)`, stated explicitly (checked against `deriv b` by target `b_deriv`). -/
noncomputable def b' (x : ℝ) : ℝ :=
  1 + 1 / (1 - x) - (3 * Real.sqrt 2 / 2) / Real.sqrt (1 - x)
    - (Real.sqrt 2 / 8) * x / (1 - x) ^ ((3 : ℝ) / 2)

/-- The calibration `Φ(x, z) = −k z/√(1 − x) + b(x)`. -/
noncomputable def Phi (x z : ℝ) : ℝ := -k * z / Real.sqrt (1 - x) + b x

/-- `∂Φ/∂x`. -/
noncomputable def Phi_x (x z : ℝ) : ℝ := -k * z / (2 * (1 - x) ^ ((3 : ℝ) / 2)) + b' x

/-- `∂Φ/∂z`. -/
noncomputable def Phi_z (x : ℝ) : ℝ := -k / Real.sqrt (1 - x)

/-- Lagrangian `L = (u + z)/(1 − x) − 2√2 u/√(1 − x)`; `∫ L ds ≤ 0` is the theorem. -/
noncomputable def Lag (x z u : ℝ) : ℝ :=
  (u + z) / (1 - x) - 2 * Real.sqrt 2 * u / Real.sqrt (1 - x)

/-- `Ġ = Φ_x ẋ + Φ_z ż − L` evaluated on the structure equations (2.1). -/
noncomputable def Gdot (x z u v : ℝ) : ℝ :=
  Phi_x x z * (u - x) + Phi_z x * zRHS x z u v - Lag x z u

/-- `β = −b′`, written in `σ = √(1 − x)`. -/
noncomputable def beta (σ : ℝ) : ℝ :=
  (-8 * σ ^ 3 + 11 * Real.sqrt 2 * σ ^ 2 - 8 * σ + Real.sqrt 2) / (8 * σ ^ 3)

/-! ### Pointwise targets -/

/-- `b′` is the derivative of `b` on `x < 1`. -/
theorem b_deriv {x : ℝ} (hx : x < 1) : HasDerivAt b (b' x) x := by
  sorry

theorem b_zero : b 0 = 0 := by
  unfold b; simp; ring_nf

/-- Step 1: `∂Ġ/∂v = 2Φ_z = −√2/(2√(1 − x)) < 0`. -/
theorem calibration_slope_v {x z u v w : ℝ} :
    Gdot x z u v - Gdot x z u w = 2 * Phi_z x * (v - w) := by
  unfold Gdot Dnum.zRHS; ring

/-- Step 2: with `v = u`, `Ġ` is affine in `u` with slope exactly `1`. -/
theorem calibration_slope_u {x z u w : ℝ} (hx : x < 1) :
    Gdot x z u u - Gdot x z w w = u - w := by
  have h1 : 0 < 1 - x := by linarith
  have hss : Real.sqrt (1 - x) ^ 2 = 1 - x := Real.sq_sqrt h1.le
  have h32 : (1 - x) ^ ((3 : ℝ) / 2) = (1 - x) * Real.sqrt (1 - x) := by
    rw [show ((3 : ℝ) / 2) = 1 + 1 / 2 by norm_num, Real.rpow_add h1, Real.rpow_one,
      Real.sqrt_eq_rpow]
  have hs : 0 < Real.sqrt (1 - x) := Real.sqrt_pos.mpr h1
  unfold Gdot Dnum.zRHS Phi_x Phi_z Lag b' k
  rw [h32]
  field_simp
  have h2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  nlinarith [h2, hss]

/-- Step 3, constant term: `β(σ) > 0` for `σ ∈ (0, 1]` (minimum `√2/8` at `σ = √2/4`). -/
theorem beta_pos {σ : ℝ} (h0 : 0 < σ) (h1 : σ ≤ 1) : 0 < beta σ := by
  sorry

/-- **Calibration inequality** (`MATH/CL127_proof.md` §4): `Ġ ≥ 0` at every DEC state.
Equality only at the stiff state `x = z = u = v = ½` (§7). -/
theorem calibration_nonneg {x z u v : ℝ} (hx0 : 0 ≤ x) (hx1 : x < 1)
    (hz : |z| ≤ u) (hv : |v| ≤ u) : 0 ≤ Gdot x z u v := by
  sorry

/-! ### Integral theorem -/

/-- **CL-127-PROVED.** For every static spherical horizonless DEC configuration around a
flat cavity (smooth class, `Dnum.Profile`): `ln D ≤ 2√2 ∫ dM_p / r`. -/
theorem cl127 (P : Dnum.Profile) : P.lnD ≤ 2 * Real.sqrt 2 * P.Kp := by
  sorry

/-- Corollary: `M_p ≥ R_c ln D / (2√2)` (`R_c = 1`). This is the lower end of the
OQ-89 bracket `1/(2√2) ≤ κ_DEC`. -/
theorem lnD_le_two_sqrt_two_Mp (P : Dnum.Profile) : P.lnD ≤ 2 * Real.sqrt 2 * P.Mp := by
  sorry

end Dnum.Claude.CL127
