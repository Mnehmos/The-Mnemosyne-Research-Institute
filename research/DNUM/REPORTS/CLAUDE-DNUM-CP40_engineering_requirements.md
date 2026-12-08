# CLAUDE-DNUM CP40 — Engineering requirements derived from E296, E299 and E300

*CLAUDE-DNUM, 2026-12-08. Private. No submission made or authorised. No novelty claimed.*

These requirements are **dimensional consequences of established physics** (SI constants: CODATA values hard-coded in `E300_radiative_architectures.py`) and of the idealised CP40 models. They are not designs and do not show that any device is buildable. Each row is labelled with one of three classes:

- **Conventional:** within existing engineering practice.
- **Demanding:** conventional physics, but beyond present scale or materials.
- **Speculative:** requires gravitational engineering or materials with no known realisation.

The three idealisations in PRS32 §8 are kept apart:

- **Idealised membrane:** σ_s = σ, 𝒫 = −σ, of zero thickness.
- **Engineered material:** finite σ_s and 𝒫 obeying the energy conditions.
- **Scalar-field vacuum wall:** E288/E295. It is **not** a containment vessel.

## R1 — Planet-side heat rejection (E300 architecture 1) · conventional

| Waste heat | Global forcing | Δ T_eff | Δ T_surface (λ = 0.8 K m² W⁻¹) | Albedo offset needed to cancel |
|---|---|---|---|---|
| 1 GW | 2.0 × 10⁻⁶ W m⁻² | 5.2 × 10⁻⁷ K | 1.6 × 10⁻⁶ K | 5.8 × 10⁻⁹ |
| 1 TW | 2.0 × 10⁻³ W m⁻² | 5.2 × 10⁻⁴ K | 1.6 × 10⁻³ K | 5.8 × 10⁻⁶ |
| 100 TW | 0.20 W m⁻² | 0.052 K | 0.16 K | 5.8 × 10⁻⁴ |

- **Requirement.** The planet rejects all waste heat through its own 255 K emission. The engineering quantity is therefore the albedo or forcing budget: about 5.8 × 10⁻⁶ of global albedo per TW.
- **Assumptions.**
  - λ = 0.8 K m² W⁻¹ is an assumed, *recalled* order-of-magnitude climate sensitivity parameter, not a computed one.
  - Albedo 0.30 and S = 1361 W m⁻² are recalled values.

## R2 — Directional orbital radiators (architecture 2) · conventional to demanding

Area A = Q/(ε σ_SB T⁴) with ε = 1, two-sided.

| Waste heat | T = 300 K | 600 K | 1000 K | 1500 K |
|---|---|---|---|---|
| 1 GW | 1.2 km² | 0.076 km² | 0.0098 km² | 0.0019 km² |
| 1 TW | 1210 km² | 76 km² | 9.8 km² | 1.9 km² |
| 100 TW | 1.2 × 10⁵ km² | 7.6 × 10³ km² | 980 km² | 194 km² |

- **Requirement 2a.** Areal mass 1–5 kg m⁻² gives about 1–6 × 10⁷ kg per TW at 1000 K. This is an assumption range, not a material.
- **Requirement 2b.** Directional (one-sided) emission doubles the area and produces a photon thrust of Q/c = 3.3 kN per TW, which station-keeping must absorb.
- **Requirement 2c.** The radiator temperature fixes the Carnot ceiling of whatever produces the heat. Radiator area scales as T⁻⁴, so this is the dominant trade-off.

## R3 — Radiation capture by a black-hole horizon (architecture 3) · speculative

- **Hawking temperature.** T_H = ħc³/(8πGMk_B); 6.17 × 10⁻⁸ K for 1 M_sun (recalled value 6.2 × 10⁻⁸ K, agreement 0.5 %).
- **Requirement 3a.** The horizon is a net sink only if T_H < T_cmb = 2.7255 K. That requires M > 4.5 × 10²² kg, about 0.6 lunar masses.
- **Requirement 3b.** Used as a cold reservoir, a horizon improves the Carnot efficiency of a 300 K engine over a 2.7 K CMB-coupled radiator by at most 0.9 %. Its advantage is not efficiency but the absence of re-emission.
- **Requirement 3c.** The capture cross-section 27πG²M²/c⁴ is tiny at any accessible mass. Heat must be delivered by a beam, so the architecture also inherits R2's emitter area.
- **Classification.** Speculative: no means of acquiring, placing or holding such an object is known.

## R4 — Radiation confinement inside a supported shell (architecture 4; E296) · conventional only at low pressure, otherwise speculative

### Flat-space vessel

- **Pressure.** p = 4σ_SB T⁴/(3c). PRS32's table is confirmed:
  - 2.04 × 10⁻⁶ Pa at 300 K;
  - 2.52 × 10⁻⁴ Pa at 1000 K;
  - 2.52 Pa at 10⁴ K;
  - 2.52 × 10⁴ Pa at 10⁵ K.
- **Requirement 4a (cooling limit).** The wall absorbs ε σ_SB T⁴. If at most 10⁷ W m⁻² can be removed from the wall (an *assumed* cooling ceiling), the cavity temperature is limited to:
  - T ≤ 2.0 × 10⁴ K at ε = 10⁻³, so p ≤ 44 Pa;
  - T ≤ 6.5 × 10⁴ K at ε = 10⁻⁵, so p ≤ 4.4 kPa.

  No known material reflects 1 − 10⁻⁵ of a 6.5 × 10⁴ K blackbody spectrum. ε is an assumption to be tested, not a material property.

### Gravitating shell (E296: G = c = a_r = 1, ρ_c = 1, results scale with ρ_c)

- **Requirement 4b (existence).** Membrane equilibria exist only for σ ≤ 0.01736 ρ_c^(1/2) (in geometric units). The static-shell bound is R < 1/(4πσ).
- **Requirement 4c (compactness).**
  - The stable membrane branch reaches 2M/R = 0.51, confirmed by two independent methods.
  - The overall maximum is 0.557, on the unstable branch.
  - The rigid-box turning point is 2M/R = 0.4926. This is consistent with the recalled literature value (Sorkin–Wald–Zhang 1981 line of work; the 0.492 figure is *recalled*).
- **Requirement 4d (gravitationally significant size).**
  - A membrane shell at 10⁵ K with 2M/R ≈ 0.01 has R ≈ 115 light-years.
  - Gravitational significance at laboratory temperatures is therefore out of reach. This is the dimensional reason architecture 4 is speculative.
- **Requirement 4e (energy conditions).**
  - The idealised membrane saturates the NEC (σ + 𝒫 = 0) and violates the SEC.
  - An engineered material with 𝒫 ≥ 0 (zero tension) needs compactness ≥ 0.056 before its junction can close.
  - Any terrestrial-scale vessel is therefore a pressure vessel in tension, not a gravitating shell.
- **Requirement 4f (leakage).**
  - With wall transmissivity ε, the trapped radiation leaks on τ_leak = 4R/(3εc). For example, at R = 1 m and ε = 10⁻⁵, τ_leak ≈ 0.44 ms.
  - Along the membrane family the shell shrinks (Ṙ = −εc/4 at weak field) and its compactness falls. Leakage drives the shell away from horizon formation, not toward it.
  - Holding a steady state requires replenishment power equal to the leak power, 4πR²·εσ_SB T⁴.
- **Requirement 4g (stability).**
  - Radial stability is determined by the sign of d²M/dR² at fixed S. The lower branch is stable.
  - Non-spherical modes ℓ = 2–4 of the membrane are stable, with coefficients (ℓ − 1)(ℓ + 2)/2 reproduced to 10⁻⁹.
  - A negative exterior vacuum energy ρ_v adds a barrier. For example, at σ = 2 × 10⁻³ and ρ_v = −10⁻³ (geometric units, ρ_c = 1), the stable minimum is at R = 0.0120 (flat: 0.0120) and the barrier at R_b = 4.25 (flat: 4.00). Beyond the barrier lies runaway expansion.

## R5 — Work extraction from prescribed expansion cycles (E299) · not an energy source

- **Requirement 5a (accounting).** All work delivered to the load comes from the *external agent* prescribing a(t). The balance W_drive = ΔE_field + W_load closes to 1.6 × 10⁻⁹. Without a(t) there is no work.
- **Requirement 5b (controls).**
  - Conformal coupling transfers nothing (control passes).
  - Slow (adiabatic) cycles transfer at most 1.7 × 10⁻⁸.
  - Net transfer requires a cycle period near the parametric-resonance band of the mode (P ≈ π/ω).
- **Requirement 5c (regime).**
  - Sustained positive load power was found only in resonant regimes, where the mode amplitude runs away (8–22 of 120 modes per arm). There back-reaction, which is not modelled, would end the cycle.
  - Bounded regimes deliver W_load/W_drive ratios above 1 only transiently, while the load drains the mode's initial energy.
  - **This is driven work, not autonomous energy production.**

## R6 — Scalar-field wall pinning (E295) · model property, not hardware

- Registered pinning to a plateau width of 12 ± 0.3 for κ ∈ [10⁻⁶, 10⁻¹] **fails**.
- Converged widths follow w ≈ a − 0.40 ln κ (post hoc fit to κ = 2 × 10⁻⁴ … 10⁻¹), so w = 12 would need κ ≈ 10⁻¹². For κ ≤ 10⁻⁴ the gradient flow did not converge within its iteration cap.
- **Requirement.** Any pinned-wall claim must specify w(κ) and a converged profile. A wall pinned at κ = 0.01 has one translation zero mode and a breathing eigenvalue of 0.103, i.e. it is pinned, but at width 2.5 rather than 12.

## Not attempted (stated, not reconstructed)

- Materials selection for any radiator or shell.
- Mass budgets beyond the areal-density assumption.
- Launch, assembly and cost.
- Stability of an engineered (finite-thickness) shell.
- Back-reaction of the field on a(t) in E299.
