# CLAUDE-DNUM CP42 — pre-registration

Written 2026-12-09, before any CP42 run, and committed before execution.

**Directive.** Verification Order 24, archived verbatim in `PRINCIPAL/DNUM-Verification-Order-24.md` (sha256 53bb884a…). No attachment was received.

**Missing inputs (recorded, not reconstructed).**
- The QGC Campaign 7 findings named in VO24 §7 are absent from the repository. No file mentions Campaign 7, collective elasticity or transverse-traceless under-constraint.
- No ITI material is present.
- MS 83 requests both. §7 is therefore investigated independently from the field equations; the QGC claims are not reviewed.

**Analytic constraints.** D1–D6 in `CLAUDE/VALIDATION/CP42_analytic_constraints.md`, derived first.

**Experiment numbers.**
- E315–E345 were checked unused: no files, no registry rows.
- CP41's *proposed* E315–E323 are handled as follows:
  - E320 is **adopted** (multi-flyby transport: extended to infrastructure).
  - E317 is **adopted** (material shell: folded into E319).
  - E322 is **adopted** (C200_19 neighbourhood).
  - E315, E316, E318, E321 and E323 are **not attempted** in CP42 and remain proposed.
- New experiments are E324–E333.

**Rules.**
- Verdicts are T/F as registered. Post-hoc analyses are labelled post hoc. Failed and invalid runs are kept.
- CP41 accounting failures (E310a, E306b) are **not** re-scored: any audit rerun is post hoc and does not change a CP41 verdict.
- Only numpy, scipy, mpmath and matplotlib; 4 cores.
- Every engineering result gives its reservoir, sustaining input, extraction path and the conventional comparison.

## Track A — engineering

### E324 — CP41 audit (independent re-implementations; post hoc by construction)
- **E324a.** E310 rerun with per-component absolute tolerances (work states scaled). Reports whether the 1e-10 accounting is attainable. The CP41 verdict E310a = F stands either way.
- **E324b.** E306 at rtol 1e-9 vs 1e-11: D and the post-hoc dust difference change by < 1 % of the difference itself.
- **E324c.** E311 SI cross-check: one configuration integrated directly in SI units (no mapping), compared with the addendum map P/m = P̂ (p/Σ)^{3/2} R^{1/2}, to 1e-6 relative.
- **E324d.** E313 flyby with an independent integrator (Radau): ΔE_probe agrees with DOP853 to 1e-8 relative; closure < 1e-10.
- **Pass:** a–d each reported. **H42-A** (CP41's major conclusions survive audit) is T iff b, c and d pass. The a outcome is reported, not scored.

### E320 — gravity-assist transportation infrastructure (adopted)
- **E320a (Earth–Mars cycler closure).**
  - Circular coplanar orbits (*recalled* a_Mars = 1.5237 AU; S = 1/(1/1 − 1/1.8809) yr).
  - Find the one-synodic-period cycler (an Aldrin type: transfer angle 2π·frac(S) + 2π) by solving r(±ν₁) = 1 AU and time-of-flight = S.
  - Compute δ_req at Earth and δ_max (r_p = R_E + 200 km), and the maintenance Δv.
  - **Prediction:** δ_req > δ_max, so maintenance Δv > 0, but < 1 km/s per synodic period. The orbit reaches Mars (aphelion ≥ 1.5237 AU).
- **E320b (boarding cost).** Δv_board from LEO (r₀ = R_E + 400 km) to the cycler v∞, and from low Mars orbit. **Prediction:** ≥ 3 km/s from LEO, so payload propellant is proportional to payload mass unless momentum exchange is used.
- **E320c (planet back-reaction).** Fractional change in Earth's orbital energy per tonne-year of unbalanced traffic. Also the momentum-bank condition with balanced traffic (exact zero, by construction of the accounting).
- **E320d (3-body check).** Full Sun–Earth–probe integration of one cycler Earth encounter at the required r_p. The flyby turn agrees with the patched-conic δ to 5 %.
- **E320e (Jovian network).** Maximum turn and Δv per flyby at Io, Europa, Ganymede and Callisto (*recalled* μ, R and orbital radii) for v∞ = 2–8 km/s, compared with the Δv between moon orbits (Hohmann). Report the number of flybys needed per transfer.
- **E320f (lunar).** Δv that one lunar flyby gives an Earth-escape trajectory (v∞,Moon from a TLI orbit) vs the chemical alternative.
- **E320g (comparison).** Propellant mass fraction per tonne delivered for a chemical stage (I_sp 450 s), electric (I_sp 3000 s, specific power 50 W/kg, *recalled*) and cycler + chemical boarding.
- **H42-1** (a recurring gravity-assist service exists that removes propellant for the reused vehicle but not for the payload unless traffic is momentum-balanced) is T iff E320a finds a closed cycler with maintenance < 1 km/s per cycle, AND E320b ≥ 3 km/s, AND E320d holds.

### E325 — natural reservoirs and accessible power
- **E325a (tidal model check).** Angular-momentum bookkeeping with P_d = 3.7 TW reproduces lunar recession 3.8 cm/yr and ΔLOD 2.3 ms/century to 30 % (both *recalled*).
- **E325b (extraction response).** Adding P_x ∈ {0.1, 1, 10} TW changes the recession and spin-down in proportion (P_d + P_x)/P_d. Report the Δ(LOD) after 10⁴ yr of extraction.
- **E325c (classification).** For ≥ 10 reservoirs give E_rec, P_nat, P_acc (named coupling), τ = E_rec/P_acc and the stability/change induced. Classes: practical-now / engineering-conceivable / astrophysical-only / inaccessible.
- **E325d (Jovian EDT).** EMF per km for a tether at Io's orbit, plus current-limited power. **Prediction:** P per tether ≤ 1 MW for 10 km and ≤ 10 A (*recalled* collection order).
- **H42-2** ("large reservoir ≠ useful plant": no reservoir with E_rec > 1e30 J offers P_acc > 1 TW through a named present-day coupling) is T iff E325c shows it.

### E326 — gravitational optics
- **E326a (wave gain).** The Fresnel–Kirchhoff on-axis integral with the lensing phase, evaluated analytically via Γ functions (mpmath) and numerically by direct quadrature with a Gaussian taper, reproduces G = 2πβ/(1 − e^{−2πβ}) to 1e-6 relative. A solar occulter changes G by < 1e-3.
- **E326b (radiance).** Ray-trace a uniform circular source through a point lens: image surface brightness equals source surface brightness to 1e-6 (Liouville).
- **E326c (geometric area).** Ray-traced A_eff for a receiver of diameter D at z ≥ z_f matches π b D to 2 %.
- **E326d (applications).** Solar lens for:
  1. imaging an Earth-like exoplanet at 30 pc (image size, pixel resolution);
  2. power from Alpha Cen A (*recalled* flux).
  Also focal distances of Jupiter and Earth lenses, and the equivalent mirror diameter √(4 A_eff/π). Comparison: transit time to 650 AU at 20 AU/yr vs a 50 km mirror.
- **H42-3** (gravitational lensing provides scientific angular resolution and collecting area unavailable to mirrors, but no energy advantage) is T iff E326a–c pass and the E326d Alpha Cen power < 1 kW for D = 1 m.

### E319 — radiation-shell scaling (incl. adopted E317)
- **E319a (direct SI scaling).** The E311 model integrated in SI at 4 (T, Σ, R) combinations. Fitted exponents of P/m vs p, Σ and R are 1.5, −1.5 and 0.5 (each ± 0.05) at fixed dimensionless drive.
- **E319b (load-coupling optimum).** Heat-driven arm, b scanned over 2 decades: P_load peaks at an interior b. Report P̂_max at amplitude ≤ 0.01.
- **E319c (gas vs photons).** Same shell model with an ideal-gas working fluid (U ∝ V^{−2/3}) at equal T and wall limits. Ratio P_gas/P_rad at T = 2000 K ≥ 1e6.
- **E319d (wall-limited ceiling).** The maximum P/m over T ≤ T_wall (q_max = 1e7 W/m², R_w ∈ {0.999, 0.9999}), Σ ≥ 1.6e-3 kg/m², strain ≤ 1 %, with the elastic stiffness bound. Reported with and without heater/radiator system mass (*recalled* 10 kg/kW-class radiators).
- **H42-6** (low specific power is intrinsic: with system mass included, the radiation shell stays < 1 % of a conventional gas heat engine of equal T and wall limits) is T iff E319c ≥ 1e6 and the E319d system-mass P/m < 10 W/kg.

### E327 — collective gravitational response (independent; QGC Campaign 7 absent)
- **E327a (dispersion).** A finite-difference 1+1D integration of □h = (16πG/c⁴)μ h + η-damping (dimensionless) reproduces ω² = c²k² + ω_c² and the amplitude damping rate 8πGη/c² to 1e-3.
- **E327b (slab phase).** A GW crossing a slab of shear modulus μ and thickness L picks up phase Δφ = ω_c² L/(2ck) in the WKB limit. Numerical vs analytic to 1 %.
- **E327c (physical scales).** ω_c for steel, Earth mantle, white-dwarf and neutron-star crust (*recalled* μ). Δφ for an LIGO-band GW crossing the Earth. Causality bound ω_c ≤ √(16πGρ).
- **E327d (frame dragging).** The orbit-averaged polar-orbit Lense–Thirring rate for GP-B reproduces ≈ 39 mas/yr (*recalled*) to 10 %. Also the lab rotor value.
- **H42-4** (collective organisation changes the physical TT response only through anisotropic stress, bounded by ω_c² ≤ 16πGρ; no engineering-relevant modification) is T iff E327a–d pass.

### E328 — gravitational engine and technology atlas v2
- E314 + CP42 rows (≥ 26 architectures) with the 9 VO23 fields, P_acc and a C9 verdict.
- **H42-0 (standing):** no architecture produces net work without a named reservoir.

## Track B — natural cosmogenesis (separate; VO24 §8)

Apparatus: E297 `run()` unchanged for the cycle and STATIC arms. New modes live in a copy (`E329_c200_modes.py`), whose `cycle` mode must reproduce E297 bit-for-bit on (seed 6000, +1, dtfac 1) before any new run (E329-0).

| ID | Content | Runs |
|---|---|---|
| E329 | **Independent replication**: STATIC vs C200_19 with new seeds 7000–7015 × η ± (32 pairs) | 64 |
| E330 | **dt/4**: STATIC, C200_19, seeds 6000–6015 × ± | 64 at 4× cost |
| E322 | **Neighbourhood** (adopted): (P, a_max) ∈ {150, 200, 250} × {1.7, 1.9, 2.1} minus (200, 1.9); seeds 7000–7007 × ± (16 pairs, STATIC from E329) | 128 |
| E331 | **Mechanism controls**, seeds 7000–7015 × ±: CONST_A (a ≡ 1.311 after t_f), FRICTION_ONLY (a ≡ 1, friction H(t)φ̇), INVERTED (a = exp[−c(1 − cos)], contraction first) | 96 |

**Registered tests**
- **E329a.** Independent C200_19 − STATIC significant (> 2 SE), negative sign. **Prediction: F** (M4: selection is the leading hypothesis given the non-monotone P dependence).
- **E330a.** At dt/4 the E297-seed effect stays within 2 combined SE of the dt/2 value (−0.044 ± 0.008).
- **E322a.** ≥ 3 of the 8 neighbourhood arms significant with the same sign. **Prediction: F.**
- **E331a.** CONST_A reproduces ≥ 50 % of the paired C200_19 effect (M1).
- **E331b.** FRICTION_ONLY reproduces ≥ 50 % (M2).
- **E331c.** INVERTED has the same sign as C200_19 (> 2 SE).
- Mechanism verdicts are reported only if E329a is T; otherwise they are reported as effects of size ≤ noise.
- **H42-5** (the C200_19 effect is a genuine, robust dynamical effect) is T iff E329a ∧ E330a.
- **H42-7** (no persistent geometry from the existing graph architecture; carried) is *not* retested. VO24's "alternative mechanisms" are addressed in the CP43 plan only.

## Hypotheses

| ID | Statement | Track | Test |
|---|---|---|---|
| H42-0 | No net work without a named reservoir | A | all |
| H42-A | CP41's major conclusions survive independent audit | A | E324 |
| H42-1 | Cyclers remove propellant for reused mass only, unless traffic is momentum-balanced | A | E320 |
| H42-2 | Large reservoir ≠ accessible power | A | E325 |
| H42-3 | Lensing: resolution/area advantage, no energy advantage | A | E326 |
| H42-4 | Collective organisation affects TT gravity only via stress, ≤ free-fall rate | A | E327 |
| H42-5 | C200_19 is a genuine, robust effect | B | E329, E330 |
| H42-6 | The radiation shell's low specific power is intrinsic | A | E319 |
