# CLAUDE-DNUM Checkpoint 05 — Audit of NEON CP05, the CP05 synthesis and Directive 07

**Date:** 2026-12-05 · **Role:** computational verification layer.

**Inputs.**
- NEON-DNUM CP05, "Kinematic Closure of Kerr Radiative Bounds, the Tail-On Escape Compton Theorem, and Strategic Consolidation
  Around DNUM-H17". SHA-256 `20bc5a50…81669`; NEON states no simulations were run.
- The collective synthesis of NEON CP05, Universal Research Directive 07, and the "established open questions" note.
- A re-rendered copy of NEON CP03 with byte-different PDF but identical text.
- **No NEON CP04 has been supplied.**

**Executed:** E22–E25, plus a targeted prior-art check and a first P01 manuscript draft
(`PREPRINTS/P01/P01_draft_v0.1.md`). Counterexamples are in `CLAUDE/COUNTEREXAMPLES/C05_NEON_CP05_and_synthesis.md`. Commands and
checksums are in `CHECKPOINTS/CLAUDE-DNUM-CP05.md`.

**Classification key (Directive 07 item 12):**
- **PA** — established prior art;
- **AN** — analytically derived;
- **CV** — computationally verified;
- **CS** — conditionally supported;
- **RF** — refuted;
- **SP** — speculative.

![overview](../FIGURES/CLAUDE-DNUM-CP05_overview.png)

## 1 · Summary

| NEON CP05 / synthesis claim | Verdict | Class | Key number |
|---|---|---|---|
| OQ-03 rule 1: matched comparisons use distant-clock work ΓP_loc | **VERIFIED** | AN | 10²⁶ W ↔ 1.0791×10²⁷ W local at the ISCO |
| OQ-03 rule 2: P_supply,∞ = ΓP_loc + ΩL̇_γ | **REFUTED** (missing factor Γ) | AN + CV | 0.147 vs exact 0.0629 P_loc; correct form Γ²P_loc + ΩL̇_γ,∞ |
| Conjecture K1: g ≤ 1 on all captured rays of prograde circular emitters | **SUPPORTED** (numerical, 20 radii) | CV | max g 0.837 at ISCO, 0.741 minimum, → 1⁻ |
| K1 Class II confined to r_ISCO ≤ r ≤ r_ph and finite | **QUALIFIED** (r_ph must be the *retrograde* photon orbit, 3.998) | CV + AN | max g_II 0.566 |
| K2 retrograde/inclined orbits may give g > 1 | **CONFIRMED** (equatorial retrograde) | CV | 1.094 at r = 8.994; inclined not run |
| K3 γ_ZAMO ≤ γ_max envelope | **DERIVED** | AN + CV | sup = [γ(1+β)]² × 95.83π (1335π at γ = 2); Doppler-trivial |
| "r ≈ 3 r_g gives 11.4× the ISCO" | **QUALIFIED** (proper clock) | CV | distant-clock peak r ≈ 4.5 (0.548), 77–89× ISCO |
| Tail-On escape kinematics (μ_fl > β; outward-electron selection) | **VERIFIED** in the hot, fast regime | CV | 89–100 % of escaping energy from μ_e > 0.9 at Θₑ = 8.43, γ = 8.9 |
| Two-component law X_out ≈ c₀ + c₁⟨γₑ²βₑ²⟩/γ² ("theorem") | **APPROXIMATE**; coefficients depend on Θₑ | CV | rms 19–22 %, max 56 % |
| Joint spectral + polarization velocity test | **CONDITIONAL**: correct sign, 1–3 % for broad seeds; not general (Chan et al. 2025) | CV + PA | beam: −6.4 % vs ≈ 0; Lambertian: −1.9 % vs −0.9 ± noise |
| P01 prior-art positioning | **INCOMPLETE**: omits cold-sink precedents | PA | Opatrný et al. 2017; Hsiao et al. 2021 |
| H17 matched-power atlas | **REDUCED** to one inequality; slingshot transport is a category error | AN | m_g,BH ≤ m_g,★(4Γ − 1)/3; impossible at r < 1.686 |
| Bench v2.0: pump feedforward + 3 K margin | **PEAK VERIFIED; GATES FRAGILE** | CV | ≤ 388.95 K; 63 %/75 % fail at ε_fault −10 % |
| Synthesis explorers (1.274×10²⁹ W; 2.08×10⁵³ J; K = 2.873) | **VERIFIED** | AN | — |
| T* ≈ 300–1,000 K | **QUALIFIED** | AN | NEON's own sweep spans 28–1,557 K |
| H19 jet interception | **COUNTER-EVIDENCE** on anchoring | AN | 3.7 kg/W at 1 kpc from M87* vs 5.6×10⁻⁷ at 1 AU from the Sun |
| H20 cascade integration | **BOUNDED** | AN | ΣW ≤ mc²(1 − E_final) |
| H21 control leverage | **SPECULATIVE** toy | AN + SP | Λ ≈ 6.5×10⁻³ τ/t_g; MAD saturation caps authority |
| H18, H22 | **NOT EXECUTABLE** without cost data | — | — |

## 2 · Kerr kinematic families (E22; V05-A)

**Method.**
- a* = 0.998, with 60,000 directions per emitter.
- The 40 best directions are refined with 4,000-ray cones.
- Classes are assigned with the CP01–CP04 radial-root classifier, with forward and backward fates.

**Families.**
- **K1, prograde circular.** Max g over captured rays is 0.837 at the ISCO (reproducing CP02). It falls to 0.741 at r ≈ 1.75,
  then rises monotonically to 0.987 at r = 100. NEON's conjecture holds on every sample. Its stated reason, monotonic approach
  to 1, does not, because the curve has an interior minimum. Class II (E > 0) rays exist only for r ≲ 3.5–4, with max g
  0.566 → 0.37.
- **K2, retrograde equatorial.** g = 1.094 at the retrograde ISCO (8.994), > 1 out to r ≈ 20, then 0.99 beyond. Class I ≤
  114.7π (envelope). Inclined spherical orbits were not run.
- **K3, ZAMO-boosted.** Max g_ZAMO < 1 at every radius sampled (0.60–0.99; 0.93 at r = 1.08 inside the ergoregion). Boosting
  along a ray multiplies g by γ(1+β), so the Class I supremum is [γ(1+β)]² × 4σT⁴⟨A_shadow⟩. It is attained far from the hole by
  emitters moving toward it. It is not a strong-field result; a useful K3 bound must charge the power that holds γ.

**Clock.**
- Per proper second, the best-normal plate's captured Killing power per unit area peaks at r ≈ 3 (0.88 σT⁴/π; E17, NEON).
- Per distant second it peaks at **r ≈ 4.5 (0.548)**.
- The K2 retrograde ISCO gives a similar 0.554.

**Spin.** The Class I ceiling decreases monotonically:
- power: 108π (a* = 0), 105.9π (0.5), 99.7π (0.9), 96.4π (0.99), 95.83π (0.998), 95.57π (0.9999);
- entropy: 144π → 127.4π σT³r_g².

## 3 · Tail-On escape and polarimetry (E23; V05-B)

- **Exact kinematics.** The escape cone and its fluid-frame image μ_fl > β are confirmed.
- **Electron selection.** The fraction of escaping energy scattered by electrons with μ_e > 0.9 is 1.00 / 0.98 / 0.89 (beam,
  Lambertian, isotropic) at Θₑ = 8.43, γ = 8.9. It is 0.25 / 0.11 for Lambertian seeds at Θₑ = 1 / 0.25 (baseline 0.05). NEON's
  mechanism is the right explanation of the hot-gas ordering beam > Lambertian > isotropic.
- **Averaged law.** It is not exact: the best global fits leave 19–22 % rms and up to 56 % residuals, and per-Θₑ fits show c₀ and
  c₁ drifting with Θₑ (Lambertian c₀ +0.38 → −3.1).
- **Polarization.** The sign of NEON's prediction is right: static gas is more polarized. The size of the effect, however:
  - is 6 % (17 % at grazing escape) for beamed seeds;
  - is only 1–3 % for Lambertian seeds;
  - vanishes for γ = 2, where the equal-mean static gas is hot (Θₑ ≈ 3).
- **Literature.** GR modelling of *cold* bulk-plunging flows with disk seeds (Chan, Begelman & Dexter 2025) finds up to 7–8 %
  unresolved polarization from the plunging region. Infall does not generically depolarize.
- **Caveats.** Flat space, single scattering, monochromatic unpolarized seeds; no Faraday rotation or synchrotron polarization.
  GR multiple-scattering polarized transport remains the P02 blocker.

## 4 · Frame accounting, H17–H21 (E24; V05-C, Directive 07 items 5–9)

- **OQ-03 closure, with one correction (C05-1).** The correct distant-clock external supply is Γ²P_loc + ΩL̇_γ,∞. It equals
  e_orb Γ P_loc for a comoving isotropic emitter (0.06292 P_loc at the ISCO).
- **H17 break-even.** With mass-optimal radiators and matched distant-clock power, a Kerr-powered node at radius r wins only if
  m_g,BH ≤ m_g,★(4Γ(r) − 1)/3. This is impossible for r < 1.686, which includes the ISCO; at r = 3 it needs 0.36×. The
  slingshot "architecture" is not a power source.
- **H19 anchoring.** m/P = d²/(cGM) = x²GM/c⁵. Jet collectors match the solar anchoring cost only within 1 AU·√(M/M☉): 0.39 pc
  for M87*, i.e. inside the collimation zone.
- **H20.** Total extracted Killing energy ≤ mc²(1 − E_final), whatever the number of stages.
- **H21.** In the BZ toy, Λ ≈ 6.5×10⁻³ τ_retain/t_g. Λ > 1 needs flux retained for more than 154 t_g. MAD saturation
  (φ ≈ 50; jet efficiency ≈ 220 %) caps control authority. Order of magnitude only.

## 5 · Benchtop v2.0 (E25; V05-D)

| fault conductance | gate | NEON v2.0 (3 K margin) | MPC (3 K margin) |
|---|---|---|---|
| 22 kW/K (22 W/K bench) | peak ≤ 390 K | ≤ 388.95 K in all scenarios | ≤ 388.03 K |
| | ≥ 63 % work | passes nominal/noise/bias (63.8–64.7 %); fails ε −10 % (57.0 %) and compound (58.1 %) | fails noise (62.1 %) and bias (62.8 %) as well |
| 45 kW/K | ≥ 75 % work | passes nominal/noise/bias (77.8–78.7 %); fails ε −10 % (68.8 %), compound (70.0 %), compound + pump (67.1 %) | 75.9–77.0 % nominal; fails the same cases |

- Robust gates need G ≥ 41.9 kW/K (63 %, ε −10 %) and ≥ 141 kW/K (75 %).
- If pump heat scales with G, neither is reachable at any G ≤ 10⁶ W/K.
- **Recommendation.** Specify a measured ε_fault tolerance before using the gates, or demote the 75 % tier to a target.
- All of these are simulated qualifications, not measured performance.

## 6 · Prior art (targeted; not systematic)

- **Verified to exist:**
  - arXiv:2603.01937 (Vertogradov 2026: horizon, photon-sphere and shadow bounds under energy conditions);
  - arXiv:2604.21886 (Dyson Minds 2025 workshop: SETI around black holes);
  - arXiv:2504.15486 (Chan, Begelman & Dexter, ApJ 985, 2025).
- **Added to P01's closest prior art:**
  - Opatrný, Richterek & Bakala, "Life under a black sun" (arXiv:1601.02897), with its reverse Dyson sphere that dumps waste
    heat into a black hole;
  - Hsiao et al. 2021 (arXiv:2106.15181), inverse Dyson sphere;
  - the "black sun revisited" study (arXiv:2001.10991).
- **Not found:** the "May 2026 Nature Reviews Physics" review cited in the synthesis.
- **Gap:** no work found that states a phase-space supremum with a Class II term and an attainability analysis.

## 7 · Preprint qualification

| | P01 bounds | P02 Compton filtering | P03 industrial | P04 identifiability | P05 thermal bench |
|---|---|---|---|---|---|
| Status | **Draft v0.1 written** | Mechanism verified; law approximate; polarization contrast small | Parameterized bounds only | Framework | Simulation |
| Blockers | Systematic prior art (incl. the cold-sink literature); proof of K1; K1 Class II global value; inclined K2 | GR polarized multiple scattering; broadband seeds; comparison with Chan et al. 2025 | Cost data; ablation; supply audit | Population priors; inverse-problem model | Measured ε_fault; pump-heat model |
| Readiness | Drafting | One experiment class away | Not yet | Not yet | Spec revision needed |

## 8 · Open questions

- **Closed with correction:** OQ-03 (rule 2 corrected).
- **Partly closed:** OQ-16 (K1 supported, K3 derived, K2 equatorial envelope); OQ-17 / OQ-22 (kinematics verified, polarization
  contrast quantified).
- **New:**
  - OQ-24 proof of K1;
  - OQ-25 K1 Class II global étendue;
  - OQ-26 inclined K2 orbits;
  - OQ-27 energy-charged K3 bound;
  - OQ-28 GR polarized transport versus Chan et al.;
  - OQ-29 ε_fault tolerance and pump-heat scaling for the bench gates;
  - OQ-30 flux-retention timescales for H21.

## 9 · Provenance

- NEON CP05 and the CP03 re-render are archived read-only with SHA-256 sums in `NEON/THEORY/PROVENANCE_CP05.md`.
- The synthesis and Directive 07 are transcribed (abridged; numbers exact) in `NEON/DIRECTIVES/`.
- Every number above comes from `DATA/E22`–`E25` (JSON plus log).
- The E22 ISCO plate value (0.066) differs from E17 (0.077) because E22 uses 300 trial normals instead of 1500. The ratios
  quoted use both.
