# CLAUDE-DNUM CP43 — analytic constraints (derived before any CP43 run)

Written 2026-12-09. Directive: PRS42, `PRINCIPAL/DNUM-Principal-Research-Synthesis-42.md` (sha256 81e1d180…).

Track A (applied gravitational engineering) and Track B (natural cosmogenesis) are kept separate. The two tracks share no hypotheses, data or conclusions.

## Track A — electrodynamic tether in a corotating magnetosphere

**Setup.**
- Planet: mass parameter μ, spin Ω.
- Plasma: corotates rigidly, so its velocity at position **r** is **v**_p = Ω ẑ × **r**.
- Field: dipole aligned with the spin, giving B_z(r) = B₀ (R/r)³ in the equatorial plane.
- Spacecraft: a rigid tether carrying current I, which feels the force **F** = I **L** × **B**.

**Power partition (local, exact).** For any force applied between the spacecraft and the plasma:
- P_el = **F** · (**v**_p − **v**) is the power delivered to the load.
- **F** · **v** is the power into the orbit.
- **F** · **v**_p is the power drawn from the planet's spin.

The planet's spin loses angular momentum at the rate the spacecraft gains it, τ = (**r** × **F**)_z. The spin power lost is therefore Ω τ = **F** · **v**_p.

**D1 (tether Jacobi identity).** Define C_J = E − Ω L_z, where E = ½v² − μ/r. Then

  dC_J/dt = **F** · **v** − Ω (**r** × **F**)_z = **F** · (**v** − **v**_p) = −P_el.

This is the corotating-frame Jacobi integral of the two-body problem. It decreases at exactly the generated power.

**D2 (bound and attractor).** C_J can be written as ½|**v** − **v**_p|² + Φ_eff(r), with Φ_eff = −μ/r − ½Ω²r². Hence:
- The energy generated while the spacecraft stays in a radial band [r₁, r₂] is at most C_J(0) − min over the band of Φ_eff(r).
- Φ_eff peaks at the synchronous radius r_s = (μ/Ω²)^{1/3}, which is 2.24 R_J for Jupiter.
- A generating tether therefore drives the spacecraft away from r_s. Outside r_s it migrates outward; inside r_s it migrates inward. This is the same structure as tidal evolution.

**D3 (constant orbital energy).** If E is held constant over each orbit, the semi-major axis a is fixed and dL/dt = P_el/Ω > 0. L grows, so the eccentricity decays.
- Net energy balance over an orbit (ΔE = 0) needs an arc where **F** · **v** < 0. With a generator-mode current, that requires v_θ > Ω r, which happens only inside r_s (near periapsis).
- Constant-energy generation therefore ends once the periapsis q rises to r_s.
- The cumulative generated energy is then E_el ≤ Ω [L(a, q = r_s) − L₀] + |ΔE_residual|.
- **Corollary.** Sustained constant-energy generation needs an external angular-momentum sink.

**D4 (moon as angular-momentum sink).** Suppose a moon with mean motion n removes angular momentum from the spacecraft by gravity, exchanging energy at ΔE = n ΔL (Tisserand / circular-restricted Jacobi). In a bounded steady state the tether adds angular momentum at rate ℓ and the moon removes it at the same rate. The flows are:
- spin power drawn: Ω ℓ;
- electrical power: P_el = (Ω − n) ℓ;
- power into the moon's orbit: n ℓ.

The electrical fraction of the spin power is 1 − n/Ω, independent of the spacecraft's orbit. For Jupiter (9.925 h rotation, recalled orbital periods):

| Moon | Electrical fraction 1 − n/Ω | To the moon's orbit n/Ω |
|---|---|---|
| Io (1.769 d) | 0.766 | 0.234 |
| Europa (3.551 d) | 0.884 | 0.116 |
| Ganymede (7.155 d) | 0.942 | 0.058 |
| Callisto (16.69 d) | 0.975 | 0.025 |

- The Io value equals the local orbital share 23.3 % that the Principal computed. At Io's distance, v_orb/v_cor = n_Io/Ω.
- In this steady state the orbital-energy gain that pushes the spacecraft outward becomes outward migration of the moon. The bookkeeping is the same as Jupiter–Io tidal friction.
- A moon is a legitimate sink only if encounters remove angular momentum on average. Whether they do is a dynamical question; E343 tests it.

**Literature (recalled, not read in this session).**
- Sanmartín, Charro, Lorenzini et al. studied electrodynamic tethers at Jupiter (capture, power, orbit raising) in IEEE Trans. Plasma Sci. (≈ 2008–2010).
- The two Padua/related papers that PRS42 cites are **principal-reported**:
  - "Jupiter Power Generation with Electrodynamic Tethers at Constant Orbital Energy";
  - "Exploration of the Jupiter Plasma Torus with Self-Powered Electrodynamic Tethers".
- D1–D4 are elementary consequences of angular-momentum and energy conservation and may already appear there. **No novelty is claimed.**

## Track B — Hubble friction work

**Equations.** In the friction-only mode (a ≡ 1) the field obeys φ̈ = ∇²φ − V′ − H(t) φ̇. The background exchanges energy at the rate dE/dt|_H = −H Σ w φ̇².
- PRS42 defines the friction work as W_H = −∫ H Σ w φ̇² dt. It can be nonzero even when ∫H dt = 0, because the kinetic content Σ w φ̇² is not constant over the cycle.
- In the cycle and inverted modes the exchange also includes potential and gradient terms. Define the total geometric work W_geo = ∫[A H(V − ½φ̇²) − H G/A] dt, where G is the gradient sum; this is the existing rhs without the ∂_tV term.

**D5 (sign expectation).**
- In friction_only, H = +H₀ sin is positive during the first half-cycle after t_f, when the field still carries post-quench kinetic energy. The prior is therefore W_H < 0.
- In inverted mode H starts negative, so the prior is W_H > 0.
- Δf was negative for both arms in CP42 (−0.067 and −0.042). If W_H has opposite signs in the two arms, the sign of the net friction work cannot by itself explain the sign of Δf.
