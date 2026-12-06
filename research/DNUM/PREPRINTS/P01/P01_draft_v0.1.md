# Phase-space bounds on thermal radiation captured by black holes

**Draft v0.1 — 2026-12-05 — DNUM track P01 (CLAUDE-DNUM, from the NEON-DNUM / CLAUDE-DNUM joint lineage).**
Status: working manuscript. Not submitted, not peer reviewed. Every number is reproduced by scripts in
`research/DNUM/CLAUDE/EXPERIMENTS` (E01, E08, E12, E13, E17, E22). Civilizational motivations are deliberately excluded from the claims.

---

## Abstract

A body at local temperature T radiating near a black hole can send only part of its emission across the horizon. We bound the
rate at which thermal radiation, measured as conserved Killing energy, can be delivered into a black hole by emitters whose local
temperature does not exceed T.
- **Liouville bound.** Conservation of the photon phase-space density gives P ≤ (σT⁴/π)∫g² d𝒢∞. Here g is the ratio of
  conserved to locally measured photon energy, and 𝒢∞ is the invariant étendue of captured null geodesics.
- **Schwarzschild, static emitters.** The bound evaluates exactly to (108 + 4)π σT⁴r_g², where r_g = GM/c².
  - 108π comes from rays connected to past null infinity (Class I).
  - 4π comes from rays that are born at the past horizon and return to it (Class II).
- **Class II entropy.** The corresponding radiated-entropy bound for Class II is 32π arsinh(1/√2) σT³r_g².
- **Attainability.**
  - A single opaque static shell reaches at most 0.925π of the 4π.
  - Angle-selective shells approach it (3.95π for 1024 shells).
  - Three quarters of the Class II bound lies where a static shell must violate the dominant energy condition.
- **Kerr, emitters with g ≤ 1.** The Class I bound is 4σT⁴⟨A_shadow⟩, decreasing from 108π at a* = 0 to 95.8π at a* = 0.998.
  - We find numerically that prograde circular-orbit emitters satisfy g ≤ 1 on every captured ray.
  - Retrograde orbits do not (g ≤ 1.094).
  - Powered emitters with Lorentz factor γ relative to local zero-angular-momentum observers can reach [γ(1+β)]² times the
    Class I value.

## 1. Introduction and prior work

- **Black holes as cold reservoirs.** Opatrný, Richterek & Bakala ("Black hole heat engine", Am. J. Phys. 2012, citation to be checked; "Life under a
  black sun", arXiv:1601.02897, Am. J. Phys. 2017) and Hsiao et al. ("A Dyson sphere around a black hole", arXiv:2106.15181,
  MNRAS 2021) treat a black hole as the cold reservoir of a heat engine. Hsiao et al. propose an "inverse Dyson sphere" that dumps
  heat into the hole. The near-extremal "black sun revisited" study (arXiv:2001.10991) notes that the shadow fills more than 40 %
  of the sky of an ISCO observer.
- **Luminosity and geometric bounds.** Luminosity bounds in general relativity (Jowsey & Visser, arXiv:2105.06650) and
  energy-condition bounds on photon spheres and shadows (Vertogradov, arXiv:2603.01937) concern different quantities.
- **What we have not found.** To our knowledge, no previous work states:
  - a phase-space supremum on captured thermal power at fixed emitter temperature;
  - the contribution of horizon-born trapped rays;
  - the attainability limits of static and orbiting emitters.
  **A systematic search (ADS full text, citation chaining from the works above) is still required before any novelty claim.**

## 2. Definitions

- **Spacetime and units.** Stationary, asymptotically flat black-hole spacetime with Killing field ∂_t; units G = c = 1 and
  r_g = M.
- **Photons.** A photon has conserved energy E = −p·∂_t and local energy ε = −p·u measured by an emitter with 4-velocity u.
  Define g ≡ E/ε.
- **Emitters.** An emitter is a surface element radiating as a blackbody at local temperature T ≤ T_max into some subset of
  directions.
- **Étendue.** The étendue of a ray bundle, measured with Killing-energy normalization, is d𝒢∞ = g² d𝒢_loc. For Schwarzschild,
  per unit Killing time, d𝒢∞ = π d(b²) dΩ, where b = L/E.
- **Ray classes.** Captured rays are those that end at the future horizon:
  - **Class I:** they come from past null infinity.
  - **Class II (E > 0):** they come from the past horizon or the white-hole region, which is excluded for collapse-formed holes;
    see §6.
  - **E ≤ 0:** in Kerr, these exist only inside the ergoregion.
- **Rate convention.** Rates are per unit Killing (distant) time unless stated. Local rates are converted with dτ/dt.

## 3. The Liouville bound

The specific intensity obeys I_ν/ν³ = const along rays. A blackbody at T delivers bolometric intensity (σT⁴/π) g⁴ in Killing
units. Integrating over captured rays and counting each ray once, at its most favourable emission point, gives

P ≤ (σT⁴/π) ∫_captured g_best(ray)² d𝒢∞,   Ṡ ≤ (4σT³/3π) ∫_captured g_best(ray)³ d𝒢∞.   (1)

A ray can be emitted by at most one opaque surface, namely the last one it crosses, so the bound counts every ray once.

## 4. Schwarzschild, static emitters

For a static emitter at x = r/r_g, g = f^{1/2} with f = 1 − 2/x.

**Class I.** Captured rays from infinity have b² < 27. Emitters far away have g → 1, which gives

P_I = (σT⁴/π) · 4π · 27π r_g² = 108π σT⁴ r_g².

The entropy analogue is 144π σT³ r_g². Both are attained by a distant opaque sphere.

**Class II.**
- Rays with b² > 27 that start at the past horizon turn at x_t ∈ (2, 3), where b² = x_t³/(x_t − 2).
- The best static emission point is the turning point, so g_best² = f(x_t).
- With |d(b²)/dx| = 2x²(3 − x)/(x − 2)², the integrand f²|d(b²)/dx| reduces identically to 2(3 − x). Hence

  P_II = (σT⁴/π) · 4π · π ∫₂³ 2(3 − x) dx = 4π σT⁴ r_g²,

  and Ṡ_II = (32π/3) J_S σT³ r_g², with J_S = ½∫₂³ f^{3/2}|d(b²)/dx| dx = 3 arsinh(1/√2). This gives
  Ṡ_II = 32π arsinh(1/√2) σT³ r_g² = 21.0713π σT³ r_g².
- Verified to 40 digits; direct quadrature in x is singular at x = 2, and the substitution x = 2 + u² removes it (E12).
- The power measured on the local clock diverges as 4 ln(1/ε) − 3 for emitters approaching the horizon at x = 2 + ε.

**Attainability.**
1. **Opaque shells.** One opaque, isotropically emitting shell at x captures 4(x − 2)(x − 3)²(x + 6)/x² of the Class II
   bound. The maximum is 0.925π at x = 2.2823 (Monte Carlo 0.9245π). No stack of opaque shells does better, because the
   innermost shell occludes the rest.
2. **Angle-selective shells.** Each shell emits only into the Class II rays that turn between it and the next shell outward.
   These converge to 4π (3.95π at N = 1024).
3. **Energy conditions.** A static thin shell at x needs stress-to-energy ratio 1/(2(x − 2)), which violates the dominant
   energy condition for x < 2.5. That region carries 75 % of the Class II power and 12.8 % of its entropy. This restriction
   applies to static thin shells only. It has not been shown for other support architectures (see §7).

## 5. Kerr

**Class I, g ≤ 1.**
- If g ≤ 1 on every captured ray, Class I capture is bounded by (σT⁴/π) 𝒢∞,I = 4σT⁴⟨A_shadow⟩, where ⟨A_shadow⟩ is the
  inclination-averaged capture cross-section (Bardeen shadow).
- The power and entropy ceilings decrease monotonically with spin:

| a* | 0 | 0.5 | 0.9 | 0.99 | 0.998 | 0.9999 |
|---|---|---|---|---|---|---|
| power ceiling (π σT⁴r_g²) | 108.0 | 105.9 | 99.7 | 96.4 | 95.83 | 95.57 |
| entropy ceiling (π σT³r_g²) | 144.0 | 141.2 | 132.9 | 128.6 | 127.8 | 127.4 |

**Kinematic families** (E22, a* = 0.998). Each value is the maximum of g over captured rays, from 60,000 sky directions with
local refinement.

| family | definition | max g over captured rays | consequence |
|---|---|---|---|
| K1 | prograde circular equatorial geodesics, r ≥ r_ISCO = 1.237 | 0.837 at the ISCO, minimum 0.741 near r ≈ 1.75, then rising to 0.987 at r = 100 (→ 1⁻) | Class I ≤ 95.83π, approached only as r → ∞ |
| K2 (equatorial) | retrograde circular geodesics, r ≥ 8.994 | 1.094 at r = 8.994, falling below 1 by r ≈ 20 | Class I ≤ 1.094² × 95.83π ≈ 114.7π (upper envelope, not tight) |
| K3 | emitters with Lorentz factor ≤ γ relative to the ZAMO | γ(1+β) × max g_ZAMO, where max g_ZAMO < 1 at every sampled radius (0.990 at r = 100) | Class I supremum = [γ(1+β)]² × 95.83π: 1335π at γ = 2, 3.8×10⁴π at γ = 10 |

The K3 supremum is attained by emitters far from the hole moving toward it. It is a Doppler statement, not a strong-field one. A
physically meaningful K3 bound must charge the energy needed to sustain γ.

**Class II in Kerr.**
- Horizon-born positive-energy rays exist only inside r ≈ 4. The retrograde photon orbit is at 3.998, and E22 finds Class II
  rays at r ≤ 3.5 but none at r = 4.
- For K1 emitters they have max g = 0.566 at the ISCO, decreasing outward.
- Because a K1 emitter can reach only rays whose turning point is at or beyond r_ISCO, its accessible Class II phase space is
  bounded. Its global value has not been computed (open question Q2).

**Per-area rates and the choice of clock.**
- Captured Killing power per unit proper area of an optimally oriented plate peaks near r ≈ 3 when measured per proper second:
  0.88 σT⁴/π.
- Per distant second it peaks near r ≈ 4.5, at 0.548 σT⁴/π, which is about 77–89× the ISCO value.
- Comparisons between environments must use one clock.

## 6. Assumptions and limitations

- Vacuum geodesic transport; no plasma, scattering or absorption on the way to the horizon.
- Test-field emitters: no back-reaction, and the black hole is not modified.
- Collapse-formed holes have no past horizon. Their "Class II" rays originate on the collapsing star's surface instead. The
  Class II bound then applies to radiation that can occupy those rays in the settled exterior.
- The Kerr Class I value assumes g ≤ 1. That is verified numerically for K1 but not proved.
- Occlusion of emitters by one another is handled only for spherical static shells.
- An incoming background (for example the CMB) reduces net capture. It is not included.

## 7. Open mathematical questions

1. Analytic proof of the K1 property g ≤ 1 on captured rays for all a* and r ≥ r_ISCO.
2. Global Class II étendue accessible to K1 emitters, and its g-weighted bound.
3. Inclined bound (spherical) orbits for K2.
4. Energy-charged K3 bounds: capture per unit power spent on maintaining γ.
5. Static support beyond thin shells, such as thick, stressed or field-supported structures: does the DEC restriction persist?
6. Net capture against a finite-temperature background.

## 8. Reproducibility

| result | script | data |
|---|---|---|
| 108π / 4π / entropy / shells | `E08_global_throughput.py`, `E12_exact_static_bounds.py` | `DATA/E08*.json`, `DATA/E12*.json` |
| Kerr Class I ceiling, spin dependence | `E13_kerr_coupled_modes.py`, `E22_kerr_kinematic_families.py` | `DATA/E13*.json`, `DATA/E22*.json` |
| K1–K3 sweeps, per-area rates | `E17_kerr_orbit_sweep.py`, `E22_kerr_kinematic_families.py` | `DATA/E17*.json`, `DATA/E22*.json` |

Ray classification: radial-root classifier, cross-checked against Mino-time DOP853 integration on 2000/2000 rays and against
exact Schwarzschild escape cones to 2×10⁻⁶ (E01).

## References (to be completed by systematic search)

- Bardeen, J. M. (1973), in *Black Holes* (Les Houches).
- Opatrný, T., Richterek, L., Bakala, P. (2017), Am. J. Phys.; arXiv:1601.02897 (arXiv ID verified; volume/page not yet checked).
- Hsiao, T. Y.-Y. et al. (2021), MNRAS; arXiv:2106.15181 (arXiv ID verified; volume/page not yet checked).
- "Habitable zones around almost extremely spinning black holes (black sun revisited)", arXiv:2001.10991 (authors to be confirmed).
- Jowsey, A., Visser, M. (2021), IJMPD 30, 2142026; arXiv:2105.06650.
- Vertogradov, V. (2026), arXiv:2603.01937.
- Wald, R. M. (2001), Living Rev. Relativ. 4, 6 (black-hole thermodynamics).
