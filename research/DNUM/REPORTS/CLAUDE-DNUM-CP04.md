# CLAUDE-DNUM Checkpoint 04 — Directive 06: orbiting radiators, velocity diagnostics, ballast exergy, robust control, comparative advantage

**Date:** 2026-12-05 · **Inputs:** DNUM collective synthesis of NEON CP03 and Universal Research Directive 06
(archived in `NEON/DIRECTIVES/`); CLAUDE CP03.
**Executed:** E17, E18, E18b, E19, E20, E21. Every number comes from `DATA/E17`–`E21` (JSON plus log).
Counterexamples are in `CLAUDE/COUNTEREXAMPLES/C04_synthesis_CP03_and_Directive06.md`. Reproduction is in
`CHECKPOINTS/CLAUDE-DNUM-CP04.md`.

## 1 · Summary

| Directive 06 item | Result | Status |
|---|---|---|
| 1 Foundation | The directive cites CLAUDE CP02; CLAUDE CP03 already answers several items | Noted (C04-10) |
| 3 112π theorem | Settled in CP03 (exact; supremum approachable only with angle-selective emitters). Preliminary prior-art search below | Ready for P01 drafting |
| 4 Kerr orbiting bound | Per-area class split at 8 radii, a* = 0.998. E ≤ 0 channels vanish outside the ergosphere (r ≥ 2) as required. Global bound still needs a velocity field | Partial (OQ-16) |
| 5 Penrose actuators | Stable outside the ISCO; no station-keeping *at* the ISCO. Recoil < plasma drag unless n ≲ 1 cm⁻³; GW irrelevant below ~10²⁴ kg | Qualified |
| 6 Spectral state transitions | Suppression depends on Θₑ (not A/γ²). Hardness is degenerate in (Θₑ, γ); shape breaks it only for γ ≳ 4 | Diagnostic needs independent Θₑ |
| 7 Ballast lifecycle | Re-cooling costs 3.1× the absorbed heat (H₂). Natural supply 10²–10⁵× short | Net advantage only for naturally cold, dissipationless delivery |
| 8 H12 | N2 (time-dilated archive) has no advantage over cryogenic storage. N3 cold compute wins only if m_g ≳ 73 kg/W | Two node classes fail break-even |
| 9 H13 | Concentration raises flux-limited detectability (N_det ∝ N^{−1/2} at fixed L_tot) unless emission is suppressed | Counterexample to H13 as stated |
| 10 Control | MPC holds ≤ 389.0 K in every compound fault; the NEON law is marginal (390.01 K); fixed shed fails (394.8 K). The bench is practical (≈ 20 kg/h LN₂) | Verified |
| 11 Preprints | Qualification matrix in §8 | — |
| Synthesis §5 | "(1−β)/(1+β) → 1 for relativistic infall" is wrong (→ 1/(4γ²)) | Refuted |
| Synthesis §3 | 1.489×10²⁹ W arithmetic correct, but it uses 112π. Use 108π, or 95.8π for a* = 0.998 | Qualified |

## 2 · Orbiting Kerr radiators (E17)

The radiator is a one-sided flat plate whose normal maximizes captured étendue (1,500 trial normals, 1.2×10⁵-ray sky),
on prograde equatorial circular orbits with a* = 0.998.

| r / r_g | captured Π (sr) | E ≤ 0 part (sr) | captured Killing (σT⁴/π) | μ dl (self-powered) |
|---|---|---|---|---|
| 1.237 (ISCO) | 3.03 | 1.65 | 0.077 | +4.73 |
| 1.5 | 2.87 | 1.14 | 0.33 | +4.99 |
| 2.0 | 2.55 | 0 | 0.66 | +5.57 |
| 3.0 | 2.00 | 0 | 0.88 | +6.48 |
| 6.0 | 1.01 | 0 | 0.68 | +8.67 |
| 10 | 0.50 | 0 | 0.40 | +10.7 |

- **Helical identity.** It closes to machine precision at every radius.
- **Captured Killing power.** It peaks near r ≈ 3, where Penrose channels are gone and capture is still large.
  Inside the ergosphere, negative-energy channels cancel part of the captured energy. The ISCO value differs from
  CP02's 0.051 because the optimal normal is degenerate between Π and Killing power. Here the normal maximizes Π.
- **Stability.** κ_r² > 0 and κ_z² > 0 for all r > r_ISCO; at the ISCO κ_r² = 0 and dl/dr = 0.
- **Drift.** A self-powered radiator always gains l, so it migrates outward. For Σ = 1 kg/m² at 300 K this takes
  ≈ 6×10⁶ yr per Δl ~ l.
- **Disturbance budget.**
  - The recoil scale is 1.5×10⁻⁶ Pa.
  - Drag at 10⁷ cm⁻³ and 0.1c is 15 Pa. Recoil wins only below 1 cm⁻³ (0.1c) or 100 cm⁻³ (0.01c).
  - GW torque matches recoil only for ≥ 1.9×10²⁴ kg stations.

## 3 · Can spectral hardness measure inflow speed? (E18, E18b)

E18 uses exact angle-dependent transforms, Maxwell–Jüttner electrons (inverse-CDF sampler) and inward-Lambertian seeds.

**Suppression F(γ) = X_out(γ)/X_out(1).**

| γ | Θₑ = 0.25 | 0.5 | 1 | 2 | 4 | 8.43 |
|---|---|---|---|---|---|---|
| 1.5 | 0.287 | 0.254 | 0.247 | 0.252 | 0.259 | 0.262 |
| 4 | 0.130 | 0.064 | 0.032 | 0.024 | 0.028 | 0.032 |
| 8.905 | 0.118 | 0.054 | 0.019 | 0.0070 | 0.0040 | 0.0046 |

- **Not separable.** The factor is not a universal A/γ² law: at high γ, cool electrons are suppressed far less. Hardness
  constrains a (Θₑ, γ) combination.
- **Equal-mean pairs.** The energy-weighted log-width separates moving hot gas from static cooler gas: 0.55 vs 0.40 dex
  at γ = 8.9, and 0.53 vs 0.43 at γ = 4. At γ = 2 they cannot be distinguished (0.50 vs 0.48).
- **Falsifiable prediction.** At fixed independently measured Θₑ, a drop in inflow γ from ~9 to ~1 hardens the
  scattered returning radiation by 1/F = 200–250 for Θₑ ≳ 4. The same drop gives only 8–50 for Θₑ ≲ 1.
- **Caveat.** These are single-scattering, monochromatic-seed, flat-space numbers. Multiple scattering and GR transport
  (OQ-17) are needed before P02.
- **MC uncertainty (E18b, 8 seeds × 10⁶ at Θₑ = 8.43, γ = 8.905).** X_out = 8.28 ± 0.10 (beam), 6.00 ± 0.10 (Lambertian)
  and 4.08 ± 0.05 (isotropic); single runs scatter by 3–5 %. **Self-correction to CP03:** its Lambertian 6.63 was a
  +2σ draw. No CP03 conclusion changes; NEON's 3.6 remains excluded for the beam at > 40σ.

## 4 · Cold-ballast lifecycle (E19)

| ballast | Δh (MJ/kg) | Δs (kJ/kg/K) | W_min to re-cool at 300 K | entropy uptake per J vs 300 K radiator |
|---|---|---|---|---|
| H₂ (normal) | 3.96 | 53.7 | 12.1 MJ/kg (3.07×Δh) | 3.05× |
| para-H₂ | 4.46 | 57.0 | 12.6 MJ/kg (2.83×Δh) | 2.88× |
| water (approx.) | 0.74 | 3.60 | 0.34 MJ/kg (0.46×Δh) | 1.10× |

- **Re-cooling.** Passive re-cooling by radiation at 20 K needs 5.1×10⁴× the area of rejecting the waste heat at 300 K,
  and 10⁸× at 3 K. Ballast therefore cannot be recycled at a gain.
- **Supply.** The preserved requirement is 1.587×10⁻³ M☉/yr (10²⁶ W, 1 MJ/kg). That is ~160× the commonly quoted
  Sgr A* Bondi rate and ~10⁵× the near-horizon inflow (order-of-magnitude literature values, not audited). The CMZ
  molecular reservoir (~5×10⁷ M☉) would last ~3×10¹⁰ yr if it could be delivered, but delivery meets the CP03
  de-orbit barrier.

## 5 · Thermal control under compound faults (E20)

| scenario | fixed 58 % shed | NEON law (2 K) | MPC (2 K) |
|---|---|---|---|
| nominal | 384.2 K / 59.4 % | 388.0 / 64.7 % | 388.0 / 64.0 % |
| ε_r(fault) 10 % worse | **393.1** / 59.4 % | 388.0 / 57.9 % | 388.0 / 57.6 % |
| compound (noise 1 K, bias 1 K, Ĝ +10 %, ε −10 %) | **393.1** / 59.4 % | 389.95 / 59.0 % | 388.9 / 57.9 % |
| compound + 2 % pump heat | **394.8** / 59.4 % | **390.01** / 57.4 % | 389.0 / 56.2 % |

Entries are worst peak T_e / fault-window work. Every controller delivers ≥ 99.5 % recovery work.

- **Ranking.** Closed-loop control is necessary; MPC buys about 1 K of robustness for 1–2 points of work.
- **Caveat.** The MPC was given the pump-heat model, and the NEON law was not.
- **Bench practicality.** Heat reaching the LN₂ shroud is 1.02–1.13 kW, which boils off 18.5–20.5 kg/h of LN₂. The
  plate is ≈ 1.2 m square. Both are within standard thermal-vacuum facilities. No cost is estimated.

## 6 · Comparative advantage and concentration (E21)

- **Cold computing (N3).** Under a mass budget, ops/kg peak at T* = (3Σ_r/(εm_gσ))^{1/4}. Cold (≤ 30 K) computing is
  optimal only if power systems weigh ≳ 73 kg/W (Σ_r = 1 kg/m²). With realistic m_g of 10⁻⁵–10⁻² kg/W the optimum is
  280–1,560 K. With beamed power, cold computing wins iff T_c < η_link × 300 K. Reversible computing is not modelled.
- **Time-dilated archiving (N2).** The ISCO gives ×10.8, but cryogenic storage gives ×10¹⁷–10¹⁵¹ for 1 eV activation
  energies, and retrieving from the ISCO costs 2.9×10¹⁶ J/kg. There is no advantage for thermally driven decay.
- **Latency.** ISCO→10 r_g at Sgr A* takes 177 s; to 1 pc, 3.3 yr; to the Sun, 2.7×10⁴ yr.
- **H13.** At fixed total luminosity, flux-limited Euclidean counts scale as N^{−1/2}, so concentration makes activity
  *more* detectable unless the emission is captured (C04-6).
- **Not executed.** The full directed-network optimization and the H13 population models need cost data and
  population priors that the program has not specified. The break-even conditions above are what can be computed
  without invented inputs (OQ-19, OQ-21).

## 7 · Prior art (preliminary search; not yet systematic)

| Track | Closest prior work found | Relation |
|---|---|---|
| P01 | Jowsey & Visser, "Reconsidering maximum luminosity" (arXiv:2105.06650): exterior geometry alone does not cap luminosity. Eddington capture sphere (Wielgus et al.; Vieira & Wielgus). Capture cross-section 27πM² and Kerr shadow area (Bardeen 1973) | P01's bounds are fixed-*temperature* étendue bounds, not luminosity bounds. They rest on standard capture cross-sections; novelty, if any, is in the Class II integral and the attainability analysis |
| P02 | Blandford & Payne 1981; Titarchuk et al. (astro-ph/9702092); Laurent & Titarchuk (astro-ph/9808015); Niedźwiecki & Zdziarski 2006; plunging-region bulk Comptonization and polarization (arXiv:2504.15486); nonthermal plunging-region emission (arXiv:2206.12018); returning radiation | The optically thin, single-scattering *down*-filtering of hot-electron Comptonization by inflow was not found as such. It must be checked against GRMC plunging-region papers before any novelty claim |
| P03 | Penrose-process limits (Wald); rocket-driven Penrose extraction (arXiv:2601.19616); radiation-reaction evolution of Kerr circular orbits (gr-qc/9512018, gr-qc/9910091) | Photon-recoil orbital evolution of radiators was not found; the search is shallow |

A systematic search (ADS full-text, citation chaining) is a publication blocker for every track.

## 8 · Preprint qualification matrix

| | P01 Radiative phase-space bounds | P02 Velocity-selective Compton filtering | P03 Industrial thermodynamics | P04 Comparative advantage / accessibility |
|---|---|---|---|---|
| **Statement** | Static Schwarzschild, fixed local T: P∞ ≤ (108 + 4)π σT⁴r_g²; Ṡ_II ≤ 32π ln((1+√3)/√2) σT³r_g²; Kerr Class I 4σT⁴⟨A_sh⟩ | Escaping single-scattered gain in inflow ≈ A F(γ, Θₑ), F ≪ 1, non-separable | Conditional bounds: ballast, transformer, recoil, thermal guard | Break-even conditions for node specialization; detectability scaling |
| **Evidence** | Exact (40-digit), MC ray trace, finite structures | Flat-space MC ± 3–5 %; GR O(τ) transport (CP02) | Mixed analytic and numerical | Closed forms in stated parameters |
| **Independent verification** | NEON derivation + CLAUDE numerics agree | NEON analytic coefficient refuted; mechanism confirmed | Partial | None |
| **Blockers** | Systematic prior art; Kerr Class II with a kinematic constraint | GR multiple scattering; broadband seeds; prior art; observational forward model | Ablation model, supply audit, controller proof | Cost data, population priors |
| **Readiness** | **Draftable** (static part) | Needs one more experiment class | Not yet | Not yet |

## 9 · Open questions

- **New.** OQ-21: H13 population model with explicit priors and survey selection. OQ-22: Θₑ-independent velocity
  diagnostics (polarization, line features). OQ-23: athermal decay channels that could justify time-dilated archives.
- **Updated.** OQ-16 has a per-area radius sweep; the global bound is still open. OQ-17 now carries the degeneracy
  result. OQ-18 is open. OQ-19 has the break-even forms done; the network optimization is open.

![overview](../FIGURES/CLAUDE-DNUM-CP04_overview.png)
