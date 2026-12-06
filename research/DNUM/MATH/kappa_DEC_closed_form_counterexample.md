# A closed-form counterexample to κ_DEC = 4/(5 ln 5): formal audit (E112d / E121a)

*CLAUDE-DNUM, 2026-12-06. Private working document. The construction is the principal's (PRS08 §II). This document audits and formalises it independently.*

*Unrefereed. No novelty claimed: prior art on maximal redshift of anisotropic spheres has not been read (Bondi 1964 and successors; PRIOR_ART L82). Not submitted.*

## 1. Setting and claim

**Spacetime.** A static, spherically symmetric spacetime with line element

  ds² = −e^{2Φ(r)}dt² + dr²/(1 − 2m(r)/r) + r²dΩ².

It consists of five regions:
- a flat cavity, r < R_c = 1 (m = 0, Φ = 0);
- a thin shell at r = 1;
- an anisotropic fluid envelope, 1 < r < R₂ = e^S;
- a thin shell at r = R₂;
- Schwarzschild vacuum of mass M = x₊R₂/2 outside.

**Energy condition.** The dominant energy condition (DEC) is imposed in the envelope and on both shells:
- envelope: ρ ≥ |p_r| and ρ ≥ |p_t|;
- shells: σ ≥ |𝒫|.

**Definitions.**
- κ = M_p/(R_c ln D).
- M_p is the proper mass: the shells' surface energies plus ∫4πr²ρ(1 − 2m/r)^{−1/2}dr.
- D = N_∞/N_cavity, with N = e^Φ.

**Claim.** For

  (x, z₀, S, λ, x₊) = (0.889, 0.440, 0.087, 0.990, 0.919)

the configuration below satisfies every DEC inequality strictly, and

  0.495072284906898045815008339990387546788 ≤ κ ≤ 0.495072284906898045815008339990387546789
  < 4/(5 ln 5) = 0.497067947…

The interval comes from 60-digit `mpmath.iv` arithmetic. It agrees with the principal's bracket 0.49507228490689804581…82.

## 2. Construction

Write s = ln r. Define the dimensionless variables:
- x = 2m/r;
- u = 8πr²ρ;
- z = 8πr²p_r;
- v = 8πr²p_t.

**Envelope.** Take x constant. Then m = xr/2, so ρ = x/(8πr²), i.e. u = x. Take v = λx with 0 < λ ≤ 1.

The TOV equation in these variables is

  dz/ds = 2v − (u + z)(x + z)/(2(1 − x)),

and with u = x, v = λx it becomes the Riccati equation

  dz/ds = 2λx − (x + z)²/(2(1 − x)).                                               (R)

The lapse obeys dΦ/ds = (x + z)/(2(1 − x)).

**Closed-form solution.** Define

  b = √(4λx(1 − x)),  C = (x + z₀ − b)/(x + z₀ + b).

Then

  z(s) = b(1 + Ce^{−bs/(1−x)})/(1 − Ce^{−bs/(1−x)}) − x,

  I(S) = Φ(R₂) − Φ(1) = bS/(2(1 − x)) + ln[(1 − Ce^{−bS/(1−x)})/(1 − C)].

**Junction conditions.** Let q = √(1 − 2m/r) on each side. The extrinsic curvature of r = const, with unit normal n = q∂_r, has components

  K^θ_θ = q/r,  K^t_t = qΦ′.

The Lanczos equations for a static shell give

  4πσ = −[K^θ_θ],  8π𝒫 = [K^t_t] + [K^θ_θ].

Equivalently, 8πRσ = 2(q₋ − q₊) and 8πR𝒫 = (1 + q₊² + z₊)/(2q₊) − (1 + q₋² + z₋)/(2q₋).

**Observables.**
- Proper mass, with q = √(1 − x):
  M_p = (1 − q) + x(e^S − 1)/(2q) + e^S(q − q₊).
- Redshift factor:
  ln D = I(S) − ln q₊.
  This follows because N is continuous across the shells and N = c·q₊ just outside R₂, so N_∞ = c.

## 3. Proof steps and how each was verified

| Step | Statement | Verified by (E112d) |
|---|---|---|
| P1 | z(s) solves (R) with z(0) = z₀ | sympy: the residual simplifies to 0 identically. At four s values at 40 digits the residual is ≤ 1e-171. |
| P2 | I(S) = ∫₀^S (x + z)/(2(1 − x))ds | sympy: I(0) = 0 symbolically; dI/ds − integrand ≤ 2e-171 numerically |
| P3 | The metric with m = xr/2 and Φ = I(ln r) has 8πr²(ρ, p_r, p_t) = (x, z, λx) | Christoffel → Ricci → Einstein tensor, computed in sympy from the metric alone (no TOV used). The residual is ≤ 3e-39 at four radii. |
| P4 | Inner-shell stresses | Extrinsic-curvature jump between flat space (q = 1, Φ′ = 0) and the envelope. 𝒫/σ = 0.995499155… |
| P5 | Outer-shell stresses | Jump between the envelope and Schwarzschild (Φ′ = x₊/(2R₂(1 − x₊))). 𝒫/σ = 0.993602768… |
| P6 | Envelope DEC holds pointwise | See the argument after the table. Margins: ρ − |p_t| = (1 − λ)x/(8πr²) > 0; ρ − |p_r| ≥ (x − max(|z₀|, |z*|))/(8πr²) = 0.449/(8πr²) > 0. |
| P7 | No horizon | x = 0.889 < 1 and x₊ = 0.919 < 1. x₊ > x, so σ₂ > 0. |
| P8 | κ < 4/(5 ln 5) | Interval arithmetic: κ upper bound < κ₀ lower bound. The margin is 1.99566274079×10⁻³. |
| P9 | Arithmetic agrees with PRS08 | D = 5.46795, M_p = 0.84108048, both 𝒫/σ ratios. All agree. |

**Argument for P6.** The right-hand side F(z) of (R) is strictly decreasing for z > −x. It vanishes at z* = b − x = −0.26388.
- Here z₀ = 0.44 > z*, so z′(0) = F(z₀) = −6.196 < 0.
- By uniqueness z cannot cross z*. So z decreases monotonically and stays in (z*, z₀].
- Hence max|z| = max(|z₀|, |z*|) = 0.44 < x.

**Numerical precision.** Every inequality in P4–P8 holds for the 60-digit interval enclosures. The inputs are the exact decimals listed.

## 4. Scope and what this does not show

**What it shows.** This is an exact, interval-certified counterexample under the DEC alone.

**What it does not show:**
- It does not show **causal realisability**. E113b reads the static profile as a barotropic EOS and finds dp_r/dρ between 1.54 and 3.98 across the whole envelope. A barotropic single-component fluid with this profile would therefore be superluminal. Whether an anisotropic, non-barotropic material (an elastic solid, or field matter) can carry these stresses causally is open (OQ-102).
- It does not show **stability**. E113a is queued.
- It does not show the **optimal value**:
  - The saturated constant-compactness family reaches κ₁* = 0.4942247150 (E112e).
  - The non-constant envelope of E104 reaches 0.4942016.
  - Three constant-compactness layers reach 0.4941679 (E112f). That value is interval-certified with margins of about 1e-16 (saturated). The best strict-interior certificate is 0.4943742.
  - The multilayer search is not converged.
  - The proved lower bound is still 1/(2√2).

## 5. History

| Source | Event |
|---|---|
| CP22, CL-166 | Numerical counterexample, 0.494202 |
| PRS08 | The principal reproduces the CP22 certificate and supplies this closed-form family |
| CP23 (this document) | Independent symbolic, Einstein-tensor and interval verification |
