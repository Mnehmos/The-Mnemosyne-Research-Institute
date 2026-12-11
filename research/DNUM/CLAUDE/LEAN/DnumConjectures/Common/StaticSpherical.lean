import Mathlib

/-!
# Static spherical DEC matter around a flat cavity — reduced model

Shared mathematical setting for the cavity/redshift statements
(CL-127, OQ-70, OQ-89). This file contains **definitions only**; it makes no claim.

Source: `MATH/CL127_proof.md` §1–§3 (CLAUDE-DNUM). Geometrized units, cavity radius
`R_c = 1`, log-radius `s = ln r ∈ [0, S]`, matter confined to `r ∈ [1, e^S]`, vacuum outside.

Dimensionless fields (`r` the areal radius):

* `x = 2m/r`, `u = 8πr²ρ`, `z = 8πr²p_r`, `v = 8πr²p_t`.

Reduced structure equations (`MATH/CL127_proof.md` eq. 2.1, re-derived from the Einstein
tensor in E86 part A):

* `ẋ = u − x`,
* `ż = 2v − (u + z)(x + z) / (2(1 − x))`.

They are imposed here in **integral form**, so piecewise-continuous `u`, `v` are allowed
(H1). Integrability of the right-hand sides is assumed explicitly, so a non-integrable
"junk" profile cannot satisfy an integral equation vacuously.

Modelling choices (recorded so a prover knows what is and is not covered):

* Boundary data `x(0) = 0`, `z(0) = 0` (flat cavity, no surface layer on the wall) and
  `z(S) = 0` (no surface layer at the outer edge). Distributional thin shells are **not**
  in this class; they enter only as limits of thin smooth layers (CL-135/CL-145).
* The clock ratio uses identity (3.1): `ln D = ½ ∫₀^S (u + z)/(1 − x) ds`. In the vacuum
  exterior `N/√(1 − x)` is constant, so the integral over `[0, S]` is the whole of `ln D`.
  The Lean model takes (3.1) as the **definition** of `ln D`; the GR derivation of (3.1) is
  not formalized.
* `K_p = ∫ dM_p / r = ½ ∫ u/√(1 − x) ds` (3.2), `M_p = ½ ∫ u eˢ/√(1 − x) ds`,
  ADM mass `M = x(S) e^S / 2`.
-/

namespace Dnum

open Real intervalIntegral MeasureTheory

/-- Right-hand side of the radial-pressure equation (2.1). -/
noncomputable def zRHS (x z u v : ℝ) : ℝ :=
  2 * v - (u + z) * (x + z) / (2 * (1 - x))

/-- A static, spherically symmetric, horizonless configuration of DEC matter between the
flat cavity wall (`s = 0`) and the outer surface (`s = S`), in the reduced variables. -/
structure Profile where
  /-- outer edge of the matter, in `s = ln r` (cavity radius 1) -/
  S : ℝ
  hS : 0 < S
  x : ℝ → ℝ
  z : ℝ → ℝ
  u : ℝ → ℝ
  v : ℝ → ℝ
  x_cont : ContinuousOn x (Set.Icc 0 S)
  z_cont : ContinuousOn z (Set.Icc 0 S)
  u_int : IntervalIntegrable u volume 0 S
  v_int : IntervalIntegrable v volume 0 S
  xRHS_int : IntervalIntegrable (fun t => u t - x t) volume 0 S
  zRHS_int : IntervalIntegrable (fun t => zRHS (x t) (z t) (u t) (v t)) volume 0 S
  /-- `ẋ = u − x`, `x(0) = 0` -/
  x_eq : ∀ s ∈ Set.Icc 0 S, x s = ∫ t in (0 : ℝ)..s, (u t - x t)
  /-- `ż = 2v − (u+z)(x+z)/(2(1−x))`, `z(0) = 0` -/
  z_eq : ∀ s ∈ Set.Icc 0 S, z s = ∫ t in (0 : ℝ)..s, zRHS (x t) (z t) (u t) (v t)
  /-- no surface layer at the outer edge -/
  z_end : z S = 0
  /-- (H2) horizonless -/
  horizonless : ∀ s ∈ Set.Icc 0 S, x s < 1
  /-- (H5) dominant energy condition, radial part: `|p_r| ≤ ρ` -/
  dec_radial : ∀ s ∈ Set.Icc 0 S, |z s| ≤ u s
  /-- (H5) dominant energy condition, tangential part: `|p_t| ≤ ρ` -/
  dec_tangential : ∀ s ∈ Set.Icc 0 S, |v s| ≤ u s

namespace Profile

variable (P : Profile)

/-- `ln D`, the log of the clock ratio between infinity and the cavity (identity 3.1). -/
noncomputable def lnD : ℝ :=
  (1 / 2) * ∫ s in (0 : ℝ)..P.S, (P.u s + P.z s) / (1 - P.x s)

/-- `K_p = ∫ dM_p / r` (identity 3.2). -/
noncomputable def Kp : ℝ :=
  (1 / 2) * ∫ s in (0 : ℝ)..P.S, P.u s / Real.sqrt (1 - P.x s)

/-- Proper (rest) mass `M_p = ∫ 4πr²ρ (1 − 2m/r)^{-1/2} dr`, cavity radius 1. -/
noncomputable def Mp : ℝ :=
  (1 / 2) * ∫ s in (0 : ℝ)..P.S, P.u s * Real.exp s / Real.sqrt (1 - P.x s)

/-- ADM (gravitational) mass `M = m(R_out) = x(S) e^S / 2`, cavity radius 1. -/
noncomputable def admMass : ℝ :=
  P.x P.S * Real.exp P.S / 2

/-- Matter class with non-negative radial pressure (`p_r ≥ 0`), the class of OQ-70a. -/
def NonnegRadialPressure : Prop :=
  ∀ s ∈ Set.Icc 0 P.S, 0 ≤ P.z s

end Profile

end Dnum
