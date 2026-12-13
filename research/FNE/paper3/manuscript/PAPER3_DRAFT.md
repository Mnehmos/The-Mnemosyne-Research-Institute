# The resource cost of fermionic negative null stress: energy-constrained bounds for the free Dirac field

*Draft v0.1, 13 December 2026. Not for submission. Status markers in square brackets are removed before release.*

**Author:** Levario Ramirez (independent researcher)

## Abstract

For the free Dirac field in four-dimensional Minkowski space, the null stress T_vv sampled at a fixed transverse point
with double-null smearing is unbounded below. Two-fermion states already violate the published fermionic double-smeared
null energy bound.

We determine how physical resources restore a finite bound, and at what rate the bound degrades as the resource grows.
For an expected light-front momentum budget ⟨P_u⟩ ≤ P, the most negative attainable sampled stress is −2√(S P)(1 + o(1)),
for every mass. Here S is an explicit spectral constant of a one-dimensional operator built from the sampling functions.
Every state obeys a bound within a factor √3 of this asymptote. The constant receives equal contributions from particles
and antiparticles.

The other resources give different laws:
- a fixed particle number gives an exact linear law;
- a cutoff on each mode's momentum gives a linear law in the cutoff;
- spectral cutoffs, higher moments and total-energy budgets reproduce the √P law.

For genuinely four-dimensional sampling, an energy-moment budget ⟨H^s⟩ ≤ M (s ≥ 1) yields a finite bound if and only if a
vacuum response integral J_s is finite. For product sampling this is a Sobolev condition H^{(4−s)/2} on the temporal
profile. At s = 1, the pair-creation contribution is bounded sharply by 2√(⟨H⟩ ⟨Ω, T H⁻¹ T Ω⟩), which yields an
inverse-square short-time law.

## 1. Introduction

[To write]
- Quantum energy inequalities: Ford–Roman, Fewster–Eveson; Dirac: Fewster–Mistry, Smith, Dawson–Fewster.
- Null energy and SNEC/DSNEC: Fliss–Freivogel and coauthors; Fragoso–Guo (SciPost Phys. Core 8, 045 (2025)).
- Fermionic one-particle negativity: Vollick.
- State-dependent and energy-dependent QEIs: Fewster–Osterbrink; Fewster–Kontou. **Must be positioned carefully:
  energy budgets restoring bounds are not new in principle; our contribution is sharp rates and constants for the
  Dirac null stress.**
- A companion paper establishes that the unconstrained fixed-transverse-point inequality fails.

## 2. Setting and notation

[Port from THEOREMS_2D.md §0–1.]
- Conventions: v = t + z, u = t − z, a = (E − p_z)/2, b = (E + p_z)/2, T_vv = Re ψ†A i∂_vψ, A = (1 − α_z)/2.
- Resource operators: P_u, P_v, H, N.
- Light-front reduction:
  - Lemma 2.1 (spin decoupling);
  - Lemma 2.2 (product structure M ⊗ G, antiparticle copy, pair kernel, mass compression).

## 3. Lieb–Thirring and Berezin–Lieb estimates on the Hardy space

- Lemma 3.1 (Rumin-type kinetic inequality, constant π/3).
- Lemma 3.2 (semiclassical lower bound).
- Conjecture 3.3 (sharp constant π), with numerical evidence.

## 4. Momentum and energy budgets at a fixed transverse point

- Theorem 4.1 (A1, global bound): ⟨T(f)⟩ ≥ −2√(3 S ⟨P_u⟩) − C_B.
- Theorem 4.2 (A2, asymptotics): mass-independent coefficient 2√S.
- Theorem 4.3 (B1–B5): particle number (exact, linear); mode cutoff (linear); spectral cutoff, moments and total energy
  (√ law). [B3–B5 proofs: concentration lemma, to be written out in full.]
- Table of constants at unit widths:
  - one-particle 3.2353e-4;
  - √P coefficient 4.8603e-4 (charge-restricted 3.4368e-4);
  - rigorous 8.418e-4;
  - mode-cutoff slope 5.166e-4;
  - comparison with the bound −1/(96π³) = −3.3595e-4.

## 5. Energy moments for four-dimensional sampling

- Proposition 5.1: covariant pair spectral density (π/30)(k·P)⁴.
- Theorem 5.2: finiteness iff J_s < ∞ (s ≥ 1); Sobolev form for product sampling.
  [Sufficiency depends on the energy-assisted particle bound proved in the companion paper on replacement inequalities;
  cite it.]
- Theorem 5.3: sharp pair-sector bound at s = 1.
- Corollary 5.4: inverse-square short-time law.
  [Particle-sector uniformity: Lemma U proven; the instantaneous trace bound is a proof draft.]

## 6. Sharp, sufficient and conjectural

| result | status |
|---|---|
| √P exponent; coefficient 2√S as a lower bound on the attainable negativity | proven |
| upper constant | within √3; sharp under Conjecture 3.3 |
| particle-number and mode-cutoff laws | exact |
| energy-moment threshold | proven for s ≥ 1; open for s < 1 |
| pair-sector coefficient | sharp at s = 1; within 2^{(s−1)/2} for s > 1 |

Open:
- Gaussian-support classification at fixed mean energy (requires FNE-006/-007 material);
- the square-root-logarithmic null-width divergence (unverified, source not available);
- non-Gaussian states in the covariance estimates.

## 7. Limitations

- Free field only.
- No interacting or curved-space statements.
- All numerical constants are floating-point quadrature, converged to the digits shown, not interval-certified.
- Literature review is incomplete.

## Acknowledgements and disclosure

This work was carried out by Levario Ramirez, an independent researcher without formal institutional training in
mathematical physics. General-purpose AI assistance was used extensively for derivations, numerical checks and drafting.
All claims are stated with their proof status. The results have not been peer reviewed. Errors are the author's
responsibility, and expert scrutiny is explicitly invited.

## References

[To compile; verified entries only.]
