# CLAUDE-DNUM CP41 — pre-registration

Written 2026-12-08, before any CP41 run; committed before execution.

**Directive.** Verification Order 23 (Revised), archived verbatim in `PRINCIPAL/DNUM-Verification-Order-23-Revised.md`. No attachment was received.

**Analytical constraints.** Derived first, in `CLAUDE/VALIDATION/CP41_analytic_constraints.md` (C1–C9). The thresholds below come from them.

**Experiment numbers.** E302–E325 were checked unused: no files in CLAUDE/EXPERIMENTS, DATA or FIGURES, and none in `SHARED/EXPERIMENT_REGISTRY.md`.
- CP40 *proposed* (did not run) E302–E307.
- This checkpoint adopts E302, E303 and E306 with their proposed meanings.
- E304, E305 and E307 stay reserved as proposed and are **not attempted** in CP41.
- New experiments start at E308.

**Rules**
- Verdicts are T/F as registered; post-hoc analyses are labelled post hoc; failed and invalid runs are kept.
- Only numpy, scipy, mpmath and matplotlib. Hardware: 4 cores, about 15 GB.
- Every engine carries the VO23 §4 accounting fields:
  1. reservoir;
  2. initialization energy;
  3. sustaining power;
  4. extracted work;
  5. efficiency;
  6. gravitational back-reaction;
  7. stability and lifetime;
  8. material and energy-condition requirements;
  9. scaling and feasibility.
- **Labels on every result.** Each result is labelled on three axes:
  - *self-consistent* vs *prescribed background* vs *test-particle/linearised*;
  - *natural* vs *artificial* standard;
  - *gravitational channel* vs *gravity passive*.
- Recalled constants: G = 6.6743e-11, c = 299792458, M_sun = 1.98847e30 kg, σ_SB, a_rad (as in E300).

## Track A — artificial gravitational engines (VO23 §2–§5)

### E306 — self-consistent back-reacting gravitational work cycle (extends E299)
- **Model (C8).** Flat FRW, 8πG = 1. Components:
  - reservoir: scalar φ with mass m = 1;
  - working field: N_k = 24 modes χ_k, k ∈ [0.25, 3] comoving, minimally coupled, massless, coupled to φ only through a;
  - load: damping γ, with dissipated energy fed into a radiation fluid ρ_L;
  - evolution by ä/a = −(ρ + 3p)/6 (constraint not imposed).
- **Arms**
  - φ₀ ∈ {0.05, 0.1, 0.2, 0.4} (H/m from ≈ 0.02 to 0.16);
  - γ ∈ {0, 0.03, 0.1};
  - χ initial amplitudes 1e-3 (classical seed);
  - run t ∈ [0, 200].
- **Controls**
  - (i) *prescribed*: χ evolved in the a(t) of the φ-only solution, i.e. E299-style with no back-reaction;
  - (ii) *no reservoir oscillation*: φ replaced by a radiation fluid of the same initial ρ, so the background is smooth.
- **E306a (constraint).** max_t |H² − ρ/3|/(ρ/3) < 1e-6 in every self-consistent run.
- **E306b (accounting).** The covariant-conservation residual of each component, integrated over the run, is < 1e-6 of its scale. Total load energy delivered satisfies ∫γΣχ̇²a³dt ≤ −Δ(φ comoving energy budget), where the budget is a³ρ_φ plus the expansion work ∫p_φ d(a³). Registered: T.
- **E306c (back-reaction).** Load work under self-consistent and prescribed evolution agree within 1 % at φ₀ ≤ 0.1. Report the difference at φ₀ = 0.4.
- **E306d (scaling).** Transfer fraction per φ oscillation vs H/m. Registered prediction: log–log slope 2 ± 0.7 over the φ₀ range (C8). F otherwise (reported).
- **E306e (oscillation is the channel).** Load work with oscillating φ exceeds control (ii) by > 10 × its SE (seed-averaged over 4 random χ phases).
- **H41-1** is T iff E306a, E306b and E306e hold.

### E308 — mass-quadrupole GW engines: rotors, rotating stars, binaries
- **Code checks**
  - E308a: numerical third time-derivative of Q_ij for a rotating dumbbell (spectral differentiation) reproduces (32/5)(G/c⁵)ΔI²Ω⁶ to 1e-8.
  - E308b: the Peters–Mathews Ṗ_b for the Hulse–Taylor binary, from recalled orbital elements (P_b = 0.322997448918 d, e = 0.6171340, m_p = 1.438 M_sun, m_c = 1.390 M_sun), agrees with the recalled GR prediction −2.40e-12 to 1 %.
- **E308c (material limit).** Maximise P_GW over solid rotors (bar or dumbbell; ρ and σ_y for steel, Ti alloy, carbon fibre, hypothetical 50 GPa material) at mass ≤ 10⁶ kg. Registered prediction: P_GW,max < 1e-20 W for all current materials.
- **E308d (accounting).** For each engine: reservoir (rotational or orbital energy), P_GW, lifetime E/P, and GW-transmission efficiency to a receiver at r = λ (C3 upper bound).
- **E308e (compact systems).** P_GW/(c⁵/G) for NS–NS and BH–BH binaries at a = 10 GM/c² and at ISCO, versus compactness. Registered: the scaling with (GM/Rc²)⁵ holds over the range to 5 % (slope 5 ± 0.25).
- **H41-4** is T iff E308c holds and the lab GW-transmission efficiency is < 1e-30.

### E309 — compact-object extraction engines: accretion, Kerr rotation, Penrose, Geroch
- **E309a.** ISCO specific energy found by numerical minimisation of the Kerr equatorial effective potential matches the Bardeen–Press–Teukolsky closed form to 1e-8 for a* ∈ {0, 0.5, 0.9, 0.99, 0.998}.
- **E309b.** Accretion efficiency η(a*) runs from 0.0572 to 0.423 (a* → 1 limit, approached numerically).
- **E309c.** Extractable rotational fraction 1 − M_irr/M at a* = 1 equals 1 − 1/√2 to 1e-12.
- **E309d.** Penrose split.
  - Numerically maximise the energy gain over equatorial decays at r ∈ (r_+, 2M] for a* = 1 − 1e-6.
  - Maximum efficiency (E_out − E_in)/E_in = 0.207 ± 0.003 (*recalled* (√2 − 1)/2).
- **E309e.** Geroch lowering: work fraction 1 − √(1 − 2M/r) as a function of how close the box gets (proper distance ℓ from the horizon).
- **E309f (accounting).** Reservoir = accreted rest mass or rotational energy. Report:
  - initialization: hole mass and the E300 constraint;
  - sustaining: feeding rate per watt;
  - lifetime: spin-down time at a given extraction power;
  - energy conditions: none violated, ordinary matter only.
- **H41-5** is T iff E309a–d hold.

### E310 — near-field gravitational resonator and tidal engine
- **Model.** Two point masses m on springs, separated by d. The driver is forced at the load's resonance; the coupling is Newtonian gravity only; the load has damping b.
- **E310a (accounting).** Driver work = ΔE_mech + load work + driver losses, to 1e-10 relative (symplectic integrator plus exact work integrals).
- **E310b (scaling).** Load power ∝ d⁻⁶ (slope −6 ± 0.3) and ∝ A² (slope 2 ± 0.1) in the linear regime, matching C4 to 10 %.
- **E310c (comparison).** Same geometry, electrostatic coupling with 1 μC charges: P_EM/P_grav reported (prediction > 10²⁰ for 1 kg masses).
- **E310d (tidal engine, natural).** Earth's rotational reservoir from recalled I = 8.04e37 kg m² and Ω; recalled tidal dissipation 3.7 TW; spin-down lifetime and Δ(length of day) per century (recalled observed ≈ 2.3 ms/century for comparison, to 30 %).
- **H41-6** is T iff E310a and E310b hold.

### E311 — actively controlled radiation-supported shell (extends E296)
- **Model.** Flat-space dynamics with Newtonian self-gravity and a GR quasi-static check against E296.
  - Shell: radius R(t), mass m_s, controlled tension σ(t).
  - Interior photon gas: energy U, adiabatic with injection Q_in(t) and leakage L = ε(c/4)aT⁴·4πR².
  - Optional rotation: angular momentum J of the shell.
  - Load: damper b on Ṙ.
  - EOM: m_s R̈ = 4πR²p − 8πσR − Gm_s(M_rad + m_s/2)/R² + J²/(I R) − bṘ, with I = (2/3)m_sR².
- **Arms**
  - (i) free decay;
  - (ii) tension-pumped (σ modulated at 2ω₀, parametric);
  - (iii) heat-driven: Q_in pulsed in phase with compression, leak ε as the cold side;
  - (iv) rotating;
  - (v) injection plus controlled leakage tracking a set-point (active stabilisation).
- **E311a (accounting).** Actuator work + Q_in = ΔE + load work + leak, to 1e-9 relative, in every arm.
- **E311b (no free work).** Arms (i) and (iv): load work ≤ initial stored energy (mechanical + radiation + tension + rotation). Arm (ii) with Q_in = 0 and ε = 0: over full cycles, load work ≤ actuator work (C6 reversibility).
- **E311c (heat engine).** Arm (iii): W_load/Q_in ≤ 1 − T_min/T_max over the cycle. Report the achieved fraction of Carnot.
- **E311d (sustained oscillation).** Arms (ii), (iii) and (v) reach a steady state with constant amplitude (±5 % over the last 20 cycles) while delivering load power > 0.
- **E311e (power density).** At the E300 limits (T ≤ 2000 K and T ≤ 6.5e4 K with active cooling; carbon-fibre shell at 5 GPa), report the maximum load power per shell mass. Registered prediction: < 1 W/kg at T ≤ 2000 K.
- **E311f (GR).** Birkhoff check: the exterior mass is constant during pulsation (trivial in the model; stated). Redshift factor on leaked power at 2M/R up to 0.5 from E296 interiors.
- **H41-3** is T iff E311a–d hold and E311e < 10⁻³ × 10³ W/kg at T ≤ 2000 K.

### E312 — coupled gravitational–electromagnetic systems
- **Content**
  - Gertsenshtein conversion probability (C7) for lab, pulsar and magnetar parameters;
  - the gravitational mass of EM field energy for lab magnets and lasers;
  - photon-sphere and lensing concentration of radiation by a mass M: the concentration factor at an Einstein ring, from recalled lensing magnification formulas (point-lens magnification A = (u² + 2)/(u√(u² + 4)), *recalled*).
- **Registered.** Lab conversion probability < 1e-20. Gravitational lensing *does* provide unbounded geometric concentration without material optics (point-lens A → ∞ as u → 0), but needs a mass ≥ M_sun-class at AU-scale distances for useful Einstein radii. Reported, not a verdict.
- **H41-7** is T iff the lab conversion is < 1e-20.

### E313 — applications: propulsion, storage, radiation management, environments
- **Propulsion**
  - Gravity assist by 3-body integration (planet + Sun + probe, restricted).
  - Δv equals the patched-conic prediction to 5 %.
  - **E313a (accounting):** the planet's energy change equals minus the probe's to 1e-10 relative in the full 3-body integration.
  - Report Δv per encounter vs a chemical stage (I_sp = 450 s, *recalled*).
  - GW rocket thrust per watt = 1/c, the same as a photon rocket (*derived*).
- **Storage.** Specific energy (J/kg) of Kerr rotation (0.293c²) vs flywheel (σ/ρ bound), pumped hydro, Li-ion (recalled ~0.9 MJ/kg), fusion, antimatter. The round-trip bound comes from the area theorem.
- **Radiation management.** A horizon as a perfect absorber at T_H. Reuse E300 numbers.
- **Controlled environments.** Mass needed for 1 g surface gravity at radius R (M = gR²/G) vs a rotating habitat (Ω = √(g/R)), plus the tidal gradient tolerance.
- **E313b.** The distinct-advantage table (C9 criterion), one row per mechanism.
- **H41-8** is T iff ≥ 1 gravitational mechanism meets the C9 distinct-advantage criterion with closed accounting. Prediction: T for gravity assists (already used) and compact-object conversion (not engineerable at present).

### E314 — gravitational engine architecture atlas
- A compilation of E299, E306 and E308–E313.
- ≥ 14 architectures × 9 accounting fields, plus feasibility class (conventional / speculative-engineering / astrophysical-only / rejected) and distinct-advantage verdict.
- **H41-0 (standing, artificial track): no architecture produces net work without depleting a named reservoir.** The test is falsified if any closed simulation shows load work exceeding reservoir depletion beyond its numerical residual.

## Track B — natural cosmogenesis (VO23 §6), kept separate

### E302 — E297 dt/2 ensemble
- STATIC and C200_19 at dtfac = 0.5, 32 paired seeds as E297.
- **E302a.** The paired Δf(C200_19 − STATIC) at dt/2 is significant (> 2 SE) with the same sign as at dt.
- **E302b.** Its mean is within 2 combined SE of the dt value (−0.028).
- **H41-9** is T iff E302a and E302b hold.

### E303 — accepted-move-matched geometric protection
- Torus L = 16 (N = 256), β = 0.
- Kernels: uniform; k_s with ξ = 0.5, 1 and 2.
- Each run continues until A = 10N **accepted** moves (proposal cap 4e7). Metrics are recorded at accepted counts {N, 2N, 5N, 10N}: ⟨d⟩/⟨d⟩₀, Spearman ρ, connectivity, d_s.
- 3 seeds each.
- **E303a.** At equal accepted moves (A = 5N), k_s at ξ = 1 keeps ⟨d⟩/⟨d⟩₀ above the uniform value by > 0.1 in 3/3 seeds. This would be *structural* selection (protection beyond slowing).
- **E303b.** Same at A = 10N.
- **H41-10** is T iff E303a and E303b hold. Prediction: T (short-span moves perturb distances less per move).
- Runs that hit the proposal cap are reported as capped and excluded from the verdict.

## Hypotheses

| ID | Statement | Track | Test |
|---|---|---|---|
| H41-0 | No architecture produces net work without depleting a named reservoir (energy creation rejected) | artificial | all |
| H41-1 | Self-consistent gravitational coupling transfers energy from a scalar reservoir to a load with closed accounting; φ's oscillation is the channel | artificial | E306 |
| H41-3 | An actively controlled radiation shell sustains driven oscillations and delivers work to a load within Carnot, at power density ≤ 1 W/kg (T ≤ 2000 K) | artificial | E311 |
| H41-4 | Material-limited GW emitters are negligible (< 1e-20 W; transmission efficiency < 1e-30) | artificial | E308 |
| H41-5 | Compact-object extraction (accretion, Kerr, Penrose) reproduces the recalled limits; up to 42 % of rest mass | artificial | E309 |
| H41-6 | Near-field gravitational coupling transfers power with closed accounting and C4 scaling | artificial | E310 |
| H41-7 | GW→EM conversion is negligible in the laboratory | artificial | E312 |
| H41-8 | At least one gravitational mechanism has a distinct functional advantage with closed accounting | artificial | E313 |
| H41-9 | The E297 C200_19 effect survives dt/2 | natural | E302 |
| H41-10 | Distance-suppressed switching preserves metric structure per accepted move (not only by slowing) | natural | E303 |

H41-2 is not a hypothesis: Birkhoff (C2) is a theorem, stated as a constraint.

## Not attempted (registered)
- Full numerical relativity (non-spherical dynamics, binary mergers).
- Nonradial shell stability (proposed E305).
- Quantum particle production in E306 (classical modes only).
- Blandford–Znajek magnetospheres (scaling only, recalled).
- E304 and E307.
