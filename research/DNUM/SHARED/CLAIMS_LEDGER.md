# DNUM Claims Ledger

Claim IDs: **H01-xx / H02-xx / H03-xx** are historical DNUM Checkpoints 01–03; **N01-Cxx** is NEON-DNUM CP01; **CL-xx** are new
CLAUDE-DNUM results. "Evidence" points to an experiment ID in `EXPERIMENT_REGISTRY.md`.

**Verdicts:** REPRODUCED (independent computation agrees within stated uncertainty) · TIGHTENED (agrees and sharpened) ·
CONSISTENT (no contradiction; weaker test) · DISCREPANT (small unexplained difference) · REFUTED (contradicted by
computation or arithmetic) · UNTESTED · OPEN.

**Classes:** [EXACT] analytic identity or theorem · [NUM] numerical result under stated model · [COND] conditional engineering or
scenario model.

## Historical claims

| ID | Claim (source) | Class | Verdict | CLAUDE-DNUM evidence |
|---|---|---|---|---|
| H01-01 | a=0.998 prograde ISCO emitter: 58.80% isotropic photons escape; 5.850% of proper power per distant second; clock 0.09267; mean escaping shift 1.0735 (CP01) | NUM | REPRODUCED | E01-C, 2 seeds × 2²² rays: 58.79±0.02% / 58.81±0.02%; 5.848 / 5.850 ±0.003%; shift 1.0733; clock 0.0926703 (exact) |
| H01-02 | a=0.999999: 55.014% / 0.4131% (CP01) | NUM | REPRODUCED | E01-C: 54.97±0.02% (2σ low) / 0.4129% |
| H01-03 | Inward Lambertian: 43.5% photons, 4.737% power (CP01) | NUM | REPRODUCED | E01-C: 43.49±0.02%, 4.738±0.003% |
| H01-04 | Inward emission at r ≤ r_ISCO cannot reach within 40.83° of either pole; ≥24.3% of sky (CP01/CP02) | EXACT | **TIGHTENED** | E01-E v2: supremum attained → cap = 40.830500° exactly, sky 24.3353%. Same for off-equatorial launches. Direct integration: 2830 escaping rays, none beyond 44.5° from the equator plane bound |
| H01-05 | Rotational reservoir 27.1%, 1.94×10⁵³ J at Sgr A* (CP01) | EXACT | REPRODUCED | E01-A: 0.270886; 1.936×10⁵³ J |
| H01-06 | Schwarzschild clock 10⁻⁴ orbit lies 177 m above photon orbit; 102 s / 0.010 s e-fold (CP01) | EXACT | REPRODUCED | E01-A: 177.2 m; 102.4 s |
| H01-07 | ~34 proper days per distant year at the a=0.998 ISCO (CP01) | EXACT | REPRODUCED | 33.85 d |
| H01-08 | Sgr A* r=20 filtered 300 K shell: area 1.75×10²³ m², capacity 4.40×10²⁴ W, 916 K for 1 L☉ (CP01) | EXACT | REPRODUCED | E02-C: 1.754×10²³, 4.404×10²⁴ W, 916.0 K |
| H01-09 | Ballast 7.03×10⁷ kg/s for 20 TW at 0.3 MJ/kg; 0.0213 M☉/yr per L☉ (CP01) | EXACT | DISCREPANT (5%) | Straight division: 6.67×10⁷ kg/s; 0.0203 M☉/yr. Consistent factor 1.054 unexplained (possibly a delivery-loss factor) |
| H01-10 | 12-ring at 1000 r_g: period 45.3 d, binding 1.07×10⁴⁶ J; Peters 4.88 Gyr / 488 kyr (CP01) | EXACT | REPRODUCED | E02-E: 45.31 d; 1.072×10⁴⁶ J; 4.878 Gyr; 487.8 kyr |
| H01-11 | Equal-ring stability boundary m/M → 2.299/N³ (CP01) | NUM | REPRODUCED | E03-A: μ_crit N³ = 2.2990 at N=200; but 2.453 at N=7, 2.354 at N=12 (finite-N coefficient higher); N ≤ 6 unstable for all μ |
| H01-12 | 12 × 10 M☉ around 4×10⁶ M☉ passes linear screening and a 40-orbit control (CP01) | NUM | REPRODUCED | E03-B: μ = 2.5×10⁻⁶ ≪ μ_crit(12) = 1.36×10⁻³; 40 orbits, max deviation 6×10⁻⁶, ΔE/E 10⁻¹¹ |
| H01-13 | 300 K, 1 L☉ isotropic source: 1.08 mJy at 10 µm at Sgr A* (CP01) | EXACT | REPRODUCED | E02-F: 1.083 mJy (d = 8.178 kpc) |
| H01-14 | Earth intercepts 1.74×10¹⁷ W (CP01) | EXACT | REPRODUCED | 1.735×10¹⁷ W |
| H02-01 | Two isotropic runs 59.19% / 58.39% bracket 58.8% (CP02) | NUM | CONSISTENT | Our ±0.02% runs sit at 58.8%. CP02's spread (±0.4%) is larger than expected for its ray counts; not resolvable without its archive |
| H02-02 | Sufficient exclusion 37.3388° for inward emission at r ≤ 1.316970655 (CP02) | EXACT | **TIGHTENED** | E01-E v2: supremum attained at r_t = r₀ → 37.338821°. CP02's "sufficient" bound is exact |
| H02-03 | 14° aperture centred 22° retrograde-of-inward captures all directions at the ISCO (CP02) | EXACT | REPRODUCED | E01-G: 0 / 2,117,152 escapes; minimum radial-potential margin 0.850 > 0; min launch E = 0.0688 > 0; first escapes only when widened to 31° |
| H02-04 | 1 MW node: 2,771 m² collector, 1,439 m² radiator (1 AU); 693 m² at 0.5 AU (CP02) | COND | DISCREPANT (2–5%) | E06-B: 2,634 / 658 m² from stated inputs (5% factor unexplained); radiator 1,404 m² with a 7% transfer-loss term |
| H03-01 | Stationary rain-density control: 6.96×10⁻⁷ escaping/injected Killing power, ṁ₀=10⁻⁶ (CP03) | NUM | REPRODUCED (cutoff-dependent) | E01-T: (6.963±0.022)×10⁻⁷ at near-horizon cutoff h=10⁻³. Values 5.62 / 6.96 / 7.07 ×10⁻⁷ for h = 10⁻², 10⁻³, 10⁻⁴; converged ≈ 7.1×10⁻⁷ |
| H03-02 | Radial rain: (1.505±0.034)×10⁻¹⁰; ~4,600× suppression (CP03) | NUM | REPRODUCED | E01-T, independent method (first-order path quadrature): (1.424±0.059) and (1.504±0.063) ×10⁻¹⁰, 2 seeds. Cutoff-insensitive (1.424×10⁻¹⁰ at h = 10⁻²…10⁻⁴). Quadrature-converged (48 vs 24 panels). Emission-law insensitive (Lambertian 1.419×10⁻¹⁰). Suppression ≈ 4,700× |
| H03-03 | Hot-stream bound: 2.31×10²⁶ W enthalpy accepts entropy of only 6.60×10¹⁹ W at 300 K (CP03) | EXACT | REPRODUCED | E02-E: 2.309×10²⁶ W; 6.602×10¹⁹ W (Ṁ_a = 0.2 × 10⁻⁶ Ṁ_Edd) |
| H03-04 | B ≈ 48 G gives magnetic energy ≈ rest energy at 6 r_g in the rain case (CP03) | EXACT | REPRODUCED | E02-F: 47.8 G with the B²/4π = ρc² convention |
| H03-05 | 0.5 AU redundant-loop fault table (404.64 / 397.49 / 391.68 / 386.16 K) (CP03) | NUM | UNTESTED | CP03 model and parameters not in the archive. NEON's surrogate disagrees (see N01-C15) |
| H03-06 | H ≈ 20.85 best quiet lifecycle value (CP03 2,160-point grid) | COND | UNTESTED | Grid inputs not archived. Agree with NEON that it is a grid optimum, not a bound |
| H03-07 | Matched natural and engineered injections are indistinguishable on 2 days of EHT closure phases (CP03) | NUM | UNTESTED | E05 not executed this checkpoint. The TV bound (power ≤ α + TV) is a standard identity [EXACT] |

## NEON-DNUM CP01 claims

| ID | Claim | Class | Verdict | Evidence |
|---|---|---|---|---|
| N01-C01 | K = (log₁₀P − 6)/10; 10²⁶ W → K = 2.0 | EXACT | REPRODUCED | identity |
| N01-C02 | a=0.998 ISCO 1.23697 r_g; clock 0.092670 | EXACT | REPRODUCED | E01-A; NEON script line 1 (verbatim run) |
| N01-C03 | Heat pumping above T_c is suboptimal unless area-constrained; "T_rad,opt < T_c" | EXACT | **PARTLY REFUTED** | Conclusion holds for CP03 parameters. "T_opt < T_c" is unphysical: the optimum is the corner T = T_c. Exact criterion: pumping helps iff μ_HK σ_A > F_cap(T_c)/(4η−1); E02-D scan confirms both sides of the threshold (C01-4) |
| N01-C04 | Theorem 1: M ≳ 1.7×10⁸ M☉ disposes of 10²⁶ W at 300 K through a 14° cone with zero pump work | COND | **REFUTED** | (i) Arithmetic: NEON's own script gives 5.49×10⁸ M☉. (ii) Premise: the 14° cone is not limiting; the ISCO admits a 74.8° all-capture cap and Π_cap = 3.03 sr (16.5×). (iii) 𝒢δ = 1 is arbitrary; replaced by the Liouville ceiling P ≤ (σT⁴/π) g²_max G_∞, giving the necessary condition M ≳ 1.7×10⁷ M☉ for infinity-connected channels (C01-1…3). Horizon-born channels open (OQ-01) |
| N01-C05 | T_e ~ 5×10¹⁰ K electrons amplify escaping energy ~10³× (A = 1+4Θ+16Θ²), threatening cold-infall containment (→ 1.76×10⁻⁷) | NUM | **REFUTED for infall; CONFIRMED for held gas** | E01-T, Maxwell–Jüttner first-order transport in the same flow and aperture. Rain: 9.0×10⁻¹¹ (Θ=1.69), **1.18×10⁻⁹** (Θ=8.43; seed 2: 1.19×10⁻⁹), 4.74×10⁻⁹ (Θ=16.9). So ×8.3, not ×1172, and 150× below NEON's 1.76×10⁻⁷. Static-ZAMO gas: 4.6×10⁻⁵ / **1.09×10⁻³** / 4.36×10⁻³ (×1570). The formula A is also inexact: exact gain is 1+(4/3)⟨γ²β²⟩ (−14% at Θ=1) |
| N01-C06 | Lifecycle H ≈ 20.85 is a grid optimum, not a bound; UMBH / high-T / reversible logic can exceed it | COND | CONSISTENT, with a new constraint | Any escape route must respect the Liouville ceiling (C01-3). Not quantified for H this checkpoint |
| N01-C07 | Natural nuclear clusters can serve as distributed infrastructure without mega-scale assembly | COND | UNTESTED | No dynamical capture or station-keeping simulation yet (E03-C planned) |
| N01-C08 | Ballast: 10²⁰ kg/s ≈ 1,585 M☉/yr, >10¹¹× Sgr A* supply | EXACT | **REFUTED (arithmetic, 10⁶)** | 1.59×10⁻³ M☉/yr; 1.6×10⁵× a 10⁻⁸ M☉/yr supply. Verdict "not viable at 10²⁶ W" survives (C01-6) |
| N01-C09 | Carnot lift 300 K → 10⁹ K costs ≥ 3.3×10⁶ Q̇ | EXACT | REPRODUCED | 3.33×10⁶ |
| N01-C10 | 1,500 K loads: 625× flux, 15.1 kW/m² through the 14° cone | EXACT | REPRODUCED (arithmetic) | 15.12 kW/m². The 14° premise is conservative (see N01-C04) |
| N01-C11 | Reversible logic with ξ = 10⁻⁷: 10¹⁹ W fits under Sgr A*'s 5.3×10²¹ W; "H_eff ~ 10⁶" | COND | CONSISTENT / definitional concern | Arithmetic true. H_eff mixes workload-equivalent power into a metric defined on P_useful, so it is not comparable to CP03's H. NEON should define a matched-workload metric (OQ-06) |
| N01-C12 | ISCO tidal acceleration ∝ M⁻²; 6.25×10⁸ from Sgr A* to 10¹¹ M☉ | EXACT | REPRODUCED | (10¹¹/4×10⁶)² = 6.25×10⁸. "Eliminates structural bottlenecks" untested |
| N01-C13 | t_GW = 4.88 Gyr at 1000 r_g (4×10⁶ + 10 M☉) | EXACT | REPRODUCED | 4.878 Gyr |
| N01-C14 | 300 K waste photons (~10¹³ Hz) are absorbed by synchrotron self-absorption and re-emitted at ~230 GHz | NUM | **REFUTED as stated** | E02-F: τ_SSA per r_g ≤ 7×10⁻⁸ at the 300 K Wien peak (all cases). The flow is optically thin, and SSA rivals Thomson only for σ ≳ 1, r ≲ 2, ν ≲ 10¹³ Hz. It is a second interaction channel of the same order as Thomson, not absorption (C01-7) |
| N01-C15 | §8 0.5 AU two-node fault model (implied: 30 s guard keeps electronics safe) | NUM | **REFUTED / inconsistent with CP03** | Verbatim run: 456.3 K unguarded, 400.9 K guarded (784 s > 390 K). Off-equilibrium initial condition. Needs ≤ 60% load or G_backup ≥ 7×10⁴ W/K (C01-8) |
| N01-C16 | Gaia BH1: 9.62 M☉, ~478 pc, non-accreting | — | CONSISTENT (literature) | Matches El-Badry et al. (2023) as recalled; not recomputed |
| N01-C17 | MAD states halt infall and drive outflows that destroy aberration trapping | COND | **SUPPORTED as the dominant risk** | E01-T: removing inflow (static-ZAMO control) raises leakage 4,900× cold and ~10⁶× hot (Θ=8.43) relative to rain. Velocity structure, not T_e, controls containment |
| N01-C18 | Multi-messenger discriminants (polarization, coherence, SED shelf, LISA multipoles) | COND | UNTESTED | Hypotheses; no injection yet |
| N01-C19 | §3.1: per-sink capacity 3.3×10¹⁰ W explains CP02's ~5.5×10¹⁶ W for 10⁴ sinks | EXACT | **INCONSISTENT** | 10⁴ × 3.31×10¹⁰ = 3.3×10¹⁴ W, 166× below the CP02 figure (C01-9, OQ-07) |

## New CLAUDE-DNUM results

| ID | Result | Class | Evidence |
|---|---|---|---|
| CL-01 | Polar blind-zone caps of CP01/CP02 are suprema, attained by rays turning tangentially at r₀ (not merely sufficient) | EXACT (numerically certified) | E01-E v2 |
| CL-02 | At the a=0.998 ISCO (orbiting frame) the largest all-capture cap is 74.8°, and the best planar captured projected solid angle is 3.03 sr, of which 0.69 sr is past-infinity-connected | NUM (0.41° grid) | E01-H |
| CL-03 | Liouville capture ceiling P_rest ≤ (σT⁴/π) g²_max G_∞ for infinity-connected channels. G_∞ = 108π² r_g² (a=0), 0.887 × that at a=0.998 | EXACT (theorem) + NUM (G_∞) | E02-AB, C01-3 |
| CL-04 | Exact heat-pump optimality criterion μσ_A > F_cap(T_c)/(4η−1) | EXACT | E02-D |
| CL-05 | Hot-electron leakage in rain is only ×(0.6–33) over cold for Θ_e = 1.7–17, but ×(66–6,300) in held (ZAMO) gas | NUM (O(τ), ṁ₀=10⁻⁶) | E01-T |
| CL-06 | Static-ZAMO leakage is sensitive to the near-horizon cutoff (±20%); rain is not | NUM | E01-T |
| CL-07 | Kerr shadow areas: 75.9–79.6 r_g² (a=0.9), 73.3–76.6 r_g² (a=0.998), across inclinations | NUM | E02-A |

---

## Checkpoint 02 additions (2026-12-04): NEON-DNUM CP02, collective synthesis, Directive 04

### NEON-DNUM CP02 claims (analytical; NEON executed no code)
| ID | Claim | Class | CLAUDE-DNUM verdict | Evidence |
|---|---|---|---|---|
| N02-A1 | Class II horizon-trapped channels are 100% accessible in collapse-formed holes (Birkhoff/Kerr uniqueness) | THEOREM (claimed) | **PROOF INVALID; CONDITIONAL RESULT HOLDS** | Birkhoff is spherical; collapsing rotating exteriors are not exactly Kerr. Capture is a future-segment property, so accessibility holds for settled exteriors (δ-close to Kerr), except near the separatrix. The claimed "dark past sky" fails in Kerr: 4.69 of 5.18 sr of the ISCO orbiter's captured directions see the external sky (C02-2, E08-F) |
| N02-A2 | Static Schwarzschild infrastructure cannot exceed the 108π σT⁴ r_g² ceiling via Class II rays | THEOREM (claimed) | **FORMULAS VERIFIED; CONCLUSION AMENDED** | Shell formulas match numerics to 10⁻⁶. The global bound over distributed static radiators at local T is (108+4)π σT⁴ r_g² (Class II adds exactly 4π). At fixed *Tolman* temperature there is no bound, but static material support is impossible (C02-4, C02-5, E08-A–D) |
| N02-A2s | Entropy throughput Ṡ∞ = 108π(1−2/x)^(3/2) σT³ | EXACT | **RELABEL** | This is reservoir entropy Q/T. Radiated entropy is 4/3 larger (E08-A) |
| N02-A2k | Kerr orbiters exceed g ≤ 1 via Doppler boosting (g_max > 1) and E < 0 channels | COND | **REFUTED (g_max); REFRAMED (E<0)** | g_max over captured rays at the a=0.998 ISCO is 0.837. The 2.34 sr "Class II" is 0.66 sr horizon-born E>0 plus 1.68 sr E≤0 (Penrose) channels, which pump Killing energy into the radiator's orbit (C02-3, E08-E) |
| N02-B | Linear mixing f = (1−φ) f_rain + φ f_held; doubling at φ ≈ 1.08×10⁻⁶; f ≥ 10⁻⁶ at φ ≥ 9.2×10⁻⁴ | ANALYTIC | **ARITHMETIC REPRODUCED; EXACT AT O(τ) FOR φ = ELECTRON FRACTION; LOCATION-BLIND** | Heterogeneous transport is additive (shell sum 1.094×10⁻³ vs full 1.093×10⁻³). For this aperture only gas inside r_ISCO matters; gas at r < 1.1 gives 61% of the leakage (C02-6, E10) |
| N02-C | Ballast 1.59×10⁻³ M☉/yr; Ṁ/Ṁ_Edd = 1.8×10⁻², 1.1×10⁻⁵, 7.2×10⁻⁷ | EXACT | **REPRODUCED** | units_audit.py, test_units.py |
| N02-C' | Ballast "reinstated as physically viable" for SMBH/UMBH | COND | **UNTESTED (feasibility not established by Eddington ratios)** | C02-9 |
| N02-F | Escaping peak at ~83 eV (300 K × mean gain 1,140); soft X-ray tail | NUM (inferred) | **REFUTED FOR INFALL; ROUGHLY RIGHT FOR HELD GAS** | Escaping spectra: rain is 93% IR, peak 0.22 eV, conditional mean gain ×4.8. Held gas peaks ≈ 45 eV with 9.8% in 0.3–2 keV (C02-7, E10-D) |
| N02-G1 | Exact pre-fault steady state 343.13 / 371.70 K | EXACT | **REPRODUCED** | E11, units_audit.py |
| N02-G2 | Fault radiator equilibrium ≈ 364 K at 60% load | EXACT | **MINOR DISCREPANCY** | 359.8 K recomputed (ε = 0.78, Q_sol = 472.6 kW) |
| N02-G3 | P_guard ≤ 0.58 P_nom at G = 2.2×10⁴ W/K holds Te ≤ 390 K | NUM (claimed) | **CONFIRMED** | Peak 384.2 K; exact limit 0.629 P_nom; tolerable delay 67.8 s (E11) |
| N02-G4 | G ≥ 4.2×10⁴ W/K at 0.95 P_nom holds Te ≤ 390 K | NUM (claimed) | **REFUTED** | Peak 408.4 K. Needs G ≥ 2.23×10⁵ W/K for the fault phase alone, and no G suffices once the recovery overshoot is included, unless recovery is capped (C02-8) |

### Collective synthesis (NEON CP02 review) and Directive 04
| ID | Claim | CLAUDE-DNUM verdict | Evidence |
|---|---|---|---|
| S02-1 | Ballast = 1,587 M☉/yr; CLAUDE CP01 and NEON CP02 off by 10⁶ | **REFUTED (the synthesis is off by 10⁶; its own widget shows 1.59×10⁻³)** | C02-1; test_units.py |
| S02-2 | Ballast/Eddington: 17,800×, 11.3×, 0.72× | **REFUTED (each ×10⁶ too high)** | C02-1 |
| S02-3 | A1 should be conditional on a settled Kerr exterior | **AGREED, with the added Kerr dark-sky failure** | C02-2 |
| S02-4 | Radiated entropy carries a 4/3 factor | **AGREED** | E08-A |
| S02-5 | "Getting closer reduces distant-frame throughput" | **TRUE ONLY AT FIXED LOCAL T; REVERSED AT FIXED TOLMAN T** | C02-5 |
| S02-6 | Linear mixing needs a spatially resolved kernel | **AGREED; kernel delivered** | E10 |

### New CLAUDE-DNUM results (CP02)
| ID | Result | Class | Evidence |
|---|---|---|---|
| CL-08 | Global Killing-power bound for any static Schwarzschild radiators at local T ≤ T: P∞ ≤ 112π σT⁴ r_g² (Class II integral exactly 1/2) | EXACT | E08-B |
| CL-09 | Radiated-entropy bound: Class I 144π, Class II 21.07π (σT³ r_g²); rest-frame captured power is log-divergent | EXACT/NUM | E08-B |
| CL-10 | Static thin shell in Schwarzschild needs p/σ = 1/(2(x−2)): violates DEC for x < 2.5; real materials need x ≳ 8×10⁸ | EXACT (Israel junction) | E08-C |
| CL-11 | At fixed Tolman temperature, inward shells inside 3 r_g give P∞ = 4πx²σT∞⁴/(1−2/x). With a material cap T_max the optimum is P* = 4x*²(T_max/T∞)² π σT∞⁴ r_g² at x* = 2/(1−(T∞/T_max)²) | EXACT | E08-D |
| CL-12 | ISCO orbiter (a=0.998) captured étendue: Class I 0.693, Class II(E>0) 0.661, E≤0 1.678 sr; g_max 0.837; net captured Killing 0.051 σT⁴/π | NUM | E08-E |
| CL-13 | Spatial containment kernel: for the certified aperture only r < r_ISCO matters; near-horizon held gas is 2.2× more potent per unit optical depth | NUM (O(τ)) | E10 |
| CL-14 | Escaping hot-scattered spectra: infall stays IR (median 0.12 eV); held gas peaks ≈ 45 eV | NUM | E10-D |
| CL-15 | Thermal: recovery-overshoot failure mode; capped recovery fixes it. Matched-workload ranking thermostat > fixed shed. Dominant sensitivities: ε_fault, A_r, baffle leakage | NUM (energy closure ≤ 1.2×10⁻⁹) | E11 |

### Self-corrections to CLAUDE-DNUM CP01
| CP01 statement | Correction |
|---|---|
| "Holding 390 K requires keeping ≤ 60% of the load" | Exact limit 62.9% (30 s delay), 63.2% (instant) |
| "Measure the electronics thermal capacitance and the response latency first" | **Wrong for this model.** The guarded peak is insensitive to C_e (−0.33 K per +10%) and delay (+0.08 K per +10 s). Measure fault-state ε_r, A_r and baffle leakage first (C02-8) |
| "Only 0.69 sr ... the rest are horizon-born or E ≤ 0 rays" | Now split: 0.66 sr horizon-born with E > 0, 1.68 sr E ≤ 0 |

## NEON CP03 (received 2026-12-05) — CLAUDE-DNUM CP03 verdicts
| ID | Claim | CLAUDE-DNUM verdict | Evidence |
|---|---|---|---|
| N03-1 | Class II radiated-entropy supremum = 32π ln((1+√3)/√2) σT³r_g² | **VERIFIED** (10⁻⁴¹; double 1.1×10⁻¹⁶) | E12-B |
| N03-2 | Rest-frame Class II power ~ 4 ln(1/ε) | **VERIFIED; exact form 4 ln(1/ε) − 3** | E12-C |
| N03-3 | 75 % of the 4π Class II bound is DEC-forbidden; ≤ 1π remains | **VERIFIED**; entropy share in DEC zone 12.8 % | E12-D |
| N03-4 | 112π unattainable (occlusion, DEC, materials) | **TRUE for finite structures; supremum approached by angle-selective shells; opaque stacks ≤ 0.925π** | E12-E, C03-4 |
| N03-5 | H09: reversible cycle zero net work; δ_loss < 3.4×10⁻¹⁰ | **VERIFIED; helical accounting 1.20×10⁻¹⁰; hot-fluid bypass closed for 300 K heat** | E13-D |
| N03-6 | Helical identity on CP02 channels | **VERIFIED** (≤ 6×10⁻¹⁵) | E13-B |
| N03-7 | Coupled modes: torque-balanced removes recoil; Penrose = station-keeping | **ARITHMETIC VERIFIED; ORBITAL READING QUALIFIED** (self-powered station gains l in every mode) | E13-C, C03-3 |
| N03-8 | Escaping gain A/(4γ²) exact | **COEFFICIENT REFUTED** (MC 8.15 vs 3.59); γ⁻² scaling confirmed | E14, C03-1 |
| N03-9 | Isotropic seeds escape the filter | **REFUTED** (single scattering: 4.22) | E14, C03-2 |
| N03-10 | MAD eruption hardening diagnostic | **UNTESTED** (OQ-17) | — |
| N03-11 | Ballast Δh rock 0.18 / water 0.78 / H₂ 4.0 MJ/kg | **H₂ VERIFIED (3.96); water consistent (≈0.74); rock unverified** | E15-A |
| N03-12 | Plunge 440 s / 8.2 d from 10 r_g | **UNDERSTATED ×1.51** (664 s / 12.5 d) | E15-B, C03-5 |
| N03-13 | Ablation 18 m / 290 m | **LOWER BOUND ONLY** (ions, ram: up to 1.3 km / 22 km) | E15-D, C03-6 |
| N03-14 | De-orbit barrier 1.41 km/s | **VERIFIED** (conditional on dissipation) | E15-E |
| N03-15 | N5 Liouville ceiling 1.27×10³¹ W at M87* | **INCONSISTENT with 6.5×10⁹ M☉ (1.436×10³¹ W)** | E15-F |
| N03-16 | Recovery law eliminates overshoot | **VERIFIED; = CP02 thermostat as k_p→∞; needs ≥ 2 K margin** | E16 |
| N03-17 | 1:1000 benchtop dynamically similar | **VERIFIED** | E16 benchtop |
| N03-18 | Acceptance ≥ 75 % fault work at 22 W/K | **INFEASIBLE** (max 66.6 %; needs ≥ 41 W/K) | E16, C03-7 |

### New CLAUDE-DNUM results (CP03)
| ID | Result | Class | Evidence |
|---|---|---|---|
| CL-16 | One opaque static shell captures 4(x−2)(x−3)²(x+6)/x² of Class II (max 0.925π at x = 2.2823); no opaque stack does better | EXACT + MC | E12-E |
| CL-17 | Kerr Class I ceiling for g ≤ 1 emitters = 4σT⁴⟨A_shadow⟩: 95.83π at a* = 0.998 | NUM (Bardeen) | E13-E |
| CL-18 | Self-powered ISCO radiator: μ dl = −L̇ + lΠ > 0 for every emission mix | EXACT | E13-C |
| CL-19 | Single-scattering escaping gain in rain ≈ A/(1.75γ²) (beam); escaping power suppressed 3×10⁶ at γ = 8.9 | MC | E14 |
| CL-20 | Steady-state thermostat bound during the 0.5 AU fault: 62.3 % at 22 kW/K; 75 % needs 41 kW/K | EXACT (model) | E16 |

## Collective synthesis of NEON CP03 and Directive 06 (received 2026-12-05) — CLAUDE-DNUM CP04 verdicts
| ID | Claim | CLAUDE-DNUM verdict | Evidence |
|---|---|---|---|
| S03-1 | (1−β)/(1+β) → 1 for highly relativistic infall | **REFUTED** (→ 1/(4γ²)) | C04-1 |
| S03-2 | Capacity 1.489×10²⁹ W at 1 % (6.5×10⁹ M☉, 300 K) | **ARITHMETIC VERIFIED; uses unattainable 112π** (108π: 1.44×10²⁹; a*=0.998: 1.27×10²⁹) | C04-3 |
| S03-3 | Penrose mode table (mass/spin directions) | **VERIFIED; all three modes spin the hole down** | C04-4 |
| S03-4 | Spectral hardness may diagnose inflow velocity | **CONDITIONAL**: degenerate with Θₑ; shape separates only γ ≳ 4 | E18, C04-2 |
| H12 | Gravitational comparative advantage | **PARTLY COUNTER-EVIDENCED**: N2 time-dilated archive and N3 cryo-compute fail break-even under stated cost models; full network not run | E21, C04-7 |
| H13 | Concentration → observational sparsity | **COUNTEREXAMPLE**: flux-limited counts ∝ N^(−1/2); concentration raises detectability unless emission suppressed | E21-E, C04-6 |

### New CLAUDE-DNUM results (CP04)
| ID | Result | Class | Evidence |
|---|---|---|---|
| CL-21 | Orbiting radiator (a*=0.998): E≤0 channels vanish at r ≥ 2; captured Killing power peaks near r ≈ 3; self-powered radiators drift outward at every radius | NUM | E17 |
| CL-22 | Radiation recoil exceeds plasma drag only for n ≲ 1 cm⁻³ (v_rel 0.1c); GW torque irrelevant below ~10²⁴ kg | EXACT scalings | E17 budget |
| CL-23 | Escaping-gain suppression in inflow is Θₑ-dependent (γ = 8.9: 0.0040–0.118) | MC (±3–5 %) | E18, E18b |
| CL-24 | Re-cooling H₂ ballast with 300 K rejection costs 3.07× its absorbed heat | EXACT (CoolProp) | E19 |
| CL-25 | Mass-optimal irreversible compute temperature T* = (3Σ_r/(ε m_g σ))^(1/4) | EXACT (model) | E21-A |
| CL-26 | MPC holds ≤ 389.0 K under compound faults; fixed shed fails at ε_r −10 % | NUM | E20 |

### Self-correction to CLAUDE-DNUM CP03
| CP03 statement | Correction |
|---|---|
| X_out(Lambertian, γ=8.905) = 6.63 | 8-seed mean 6.00 ± 0.10 (6.63 was a +2σ draw); beam 8.28 ± 0.10; isotropic 4.08 ± 0.05. Conclusions unchanged |
| "coefficient ≈ A/(1.75γ²)" | Valid only at Θₑ = 8.43; the suppression is Θₑ-dependent (E18) |

## NEON CP05 and its collective synthesis (received 2026-12-05) — CLAUDE-DNUM CP05 verdicts
| ID | Claim | CLAUDE-DNUM verdict | Evidence |
|---|---|---|---|
| N05-1 | OQ-03 rule 1: matched comparisons on distant-clock work ΓP_loc; 1/Γ = 10.791 | **VERIFIED** | E24-A |
| N05-2 | OQ-03 rule 2: P_supply,∞ = ΓP_loc + ΩL̇_γ | **REFUTED** (missing Γ; correct Γ²P_loc + ΩL̇_γ,∞) | E24-A, C05-1 |
| N05-3 | Conjecture K1: g ≤ 1 on all K1 captured rays | **NUMERICALLY SUPPORTED** (not proved) | E22, C05-3 |
| N05-4 | K1 Class II finite, confined to r_ISCO ≤ r ≤ r_ph | **QUALIFIED** (retrograde r_ph = 3.998; value not computed) | E22 |
| N05-5 | K2 retrograde orbits reach g > 1 | **CONFIRMED** (1.094) | E22 |
| N05-6 | K3 scaling envelope P_max(a*, γ_max) | **DERIVED**: [γ(1+β)]² × 95.83π, Doppler-trivial | E22, C05-5 |
| N05-7 | r ≈ 3 r_g gives 11.4× the ISCO per area | **QUALIFIED** (proper clock; distant-clock peak r ≈ 4.5, 77–89×) | E22, C05-2 |
| N05-8 | Tail-On escape kinematics and electron selection | **VERIFIED** (hot, fast regime) | E23-B |
| N05-9 | Two-component law X_out ≈ c₀ + c₁⟨γₑ²βₑ²⟩/γ² | **APPROXIMATE** (rms 19–22 %, Θₑ-dependent coefficients) | E23-A, C05-6 |
| N05-10 | Polarization breaks the Θₑ–γ degeneracy | **CONDITIONAL** (correct sign; 1–3 % for broad seeds; not general) | E23-C, C05-7 |
| N05-11 | P01 prior-art positioning complete | **INCOMPLETE** (omits Opatrný et al.; Hsiao et al.) | C05-8 |
| N05-12 | Bench v2.0 law + gates at 22 / 45 W/K | **PEAK VERIFIED; GATES FAIL at ε_fault −10 %** | E25, C05-9 |
| N05-13 | T* ≈ 300–1,000 K | **QUALIFIED** (own sweep 28–1,557 K) | E24-B |
| S05-1 | Explorers: 1.274×10²⁹ W; 2.08×10⁵³ J; 5.42×10³⁴ W; K = 2.873 | **VERIFIED** | E24-B |
| H17 | Gravitational infrastructure substitution | **CONDITIONAL**: m_g,BH ≤ m_g,★(4Γ − 1)/3; impossible inside r = 1.686 | E24-D, C05-10 |
| H19 | Jet interception | **COUNTER-EVIDENCE (anchoring)**: m/P = x²GM/c⁵ | E24-C, C05-11 |
| H20 | Cascade integration | **BOUNDED**: ΣW ≤ mc²(1 − E_final) | E24-F, C05-13 |
| H21 | Control leverage | **SPECULATIVE**: Λ ≈ 6.5×10⁻³ τ/t_g | E24-E, C05-12 |
| H18, H22 | Functional geography; computational productivity | **NOT EXECUTABLE** without cost data | — |

### New CLAUDE-DNUM results (CP05)
| ID | Result | Class | Evidence |
|---|---|---|---|
| CL-27 | Class I ceiling (g ≤ 1) vs spin: 108π → 95.57π (a* 0 → 0.9999); entropy 144π → 127.4π | NUM (Bardeen) | E22-E |
| CL-28 | K3 supremum [γ(1+β)]² × 4σT⁴⟨A_sh⟩, attained far from the hole | EXACT + NUM | E22-C |
| CL-29 | Distant-clock per-area capture peaks at r ≈ 4.5 (a* = 0.998, K1) | NUM | E22-D |
| CL-30 | Matched distant-clock break-even m_g,BH ≤ m_g,★(4Γ − 1)/3 | EXACT (model) | E24-D |
| CL-31 | Statite anchoring m/P = x²GM/c⁵ | EXACT | E24-C |
| CL-32 | Bench v2.0 robust gates need G ≥ 41.9 kW/K (63 %) and ≥ 141 kW/K (75 %) at ε_fault −10 % | NUM (model) | E25 |

## Added at CLAUDE-DNUM CP06 (2026-12-05)

| ID | Claim | Class | Verdict / evidence |
|---|---|---|---|
| P01-T2 | Captured-ray g ≤ 1 for all stable prograde circular emitters iff a ≥ a* = 0.9509791804174512 (WORK/P01 CP08) | EXACT | **VERIFIED** E26, E26b; closes OQ-24 |
| P01-DEC | DEC-restricted Class II: π (power), 2.6911π (entropy); totals 109π, 146.69π; single shell 0.68π | EXACT (shell model) | **VERIFIED** E26-C |
| CL-05-ERR | CP05 "K2 envelope ≤ 114.7π" and K3 power [γ(1+β)]² × 95.83π used a g² weight; fixed-screen weight is g⁴ | — | **ERRATUM** C06-1: 137.2π uniform, 96.45π ray-wise (WORK); K3 power [γ(1+β)]⁴ × 95.83π |
| N06-1 | Delay law τ_d,crit/τ = arccos(−1/K)/√(K²−1) | EXACT (PA) | **VERIFIED** E26c |
| N06-2 | Spin specialisation: low spin +69 % disposal per plate area; mechanisms; "do not co-locate" | — | ratio verified; mechanisms and architecture **SPECULATIVE** |
| N06-3 | No prior publications of the threshold | — | **UNVERIFIABLE** |
| CL-33 | Landauer–Tolman invariance: bits per distant second ≤ P_∞/(kT_∞ ln 2) at any static depth with a Tolman sink | EXACT | E27-I1 |
| CL-34 | Stable-orbit clock dilation ≤ 10.8× at a = 0.998 (30.5× at 0.9999) | EXACT | E27-I2 |
| CL-35 | Thomson-Eddington feeding of a Hawking source fails below ≈ 3.8×10¹⁰ kg (P ≈ 2.4×10¹¹ W) | OoM | E27-I3 |
| CL-36 | 10 M☉ ring members around Sgr A* need ≳ 10³ r_g for Gyr survival; N ≲ 100 | EXACT (Peters, E03) | E27-I4 |
| S06-1 | Synthesis widgets: 3.398×10²⁷ W (10⁹ M☉, 300 K, 1 %); Sgr A* 10 % rotational stock at 10³⁶ W lasts 6.59×10⁸ yr | — | **VERIFIED** E28-A |
| H31 | Coupled source–sink advantage | — | **COUNTER-EVIDENCE as stated**: horizon sink rate ∝ M² vs stock ∝ M; stock processing via own horizon takes 10¹⁷–10²⁶ yr at ≤ 3,000 K; black-sky gain is 1/(1 − (T_bg/T)⁴) ≈ 1 in the field. Survives only in bright environments (C06S-2) |
| H32 | Gravitational machinery rather than habitation | — | **CONDITIONAL**: reduces to H17 plus E24/E27-I1 (C06S-3) |
| H33 | Mass-specialised black-hole network | — | **SPECULATIVE**: needs a transport cost model; beaming apertures 10⁵–10⁸ m (C06S-3) |
| H34 | Natural infrastructure substitution | — | **SPECULATIVE**: testable against WORK H24 break-even (C06S-3) |
| CL-37 | Own-horizon disposal time of the rotational stock t = f_rot Mc²/(112πσT⁴r_g²) ∝ 1/(MT⁴) | EXACT | E28-B |
| CL-38 | Black-sky disposal gain over an ambient sky at T_bg: 1/(1 − (T_bg/T)⁴) per unit étendue | EXACT | E28-B |

## Added at CLAUDE-DNUM CP07 (2026-12-05)

| ID | Claim | Class | Verdict / evidence |
|---|---|---|---|
| S06A-1 | Addendum: Sgr A* ceiling 5.575×10²⁴ W, 1.184×10²¹ yr; 2.91× at T_bg/T = 0.9; "stock ≠ rate" | AN | **VERIFIED / ACCEPTED** (C07-1) |
| H35 | Environmental radiative contrast | AN+CV | **CONDITIONAL, NARROW**: needs in-band brightness in nearly all directions within ~25 r_g; none of 6 modelled natural environments qualifies (C07-2) |
| H36 | Functional separation | AN | **CS**: power beams, waste heat does not; remote shadow share 27(r_g/D)² (C07-4) |
| H31 (rev.) | Coupled source–sink as rates | AN | **NARROWED**: shadow = bounded bonus radiator of area 4⟨A_sh⟩; Sgr A* shadow-cooled useful output 0.022–219 L☉ for 300–3000 K (C07-3) |
| H32 | Machinery not habitation | — | **MERGED** into H17 (per addendum) |
| CL-39 | Hole sink ≡ ideal dark-sky radiator of area 4⟨A_sh⟩ (339 r_g² Schwarzschild, 301 r_g² at a = 0.998) | EXACT | E29-C |
| CL-40 | Static radiator in an isotropic T_∞ background: sky outside the shadow at T_∞/√f; shadow fraction 1/10/25/40 % at r = 25.0/7.40/4.45/3.41 | EXACT | E29-A |
| CL-41 | Accretion vs fusion energy per unit fuel: 8.0× (a = 0) to 45× (a = 0.998) | EXACT | E30 |
| CL-42 | Power per unit central mass: holes and stars both Eddington-capped (6.32 W/kg, Thomson) | EXACT | E30 |
| P01-v0.2 | Corrected manuscript with all reviewer fixes | — | `PREPRINTS/P01/P01_v0.2.md/.pdf`; human review outstanding |

## CLAUDE CP08 (2026-12-05) — Directive 14 screens
| ID | Claim | Status | Evidence |
|---|---|---|---|
| CL-43 | One-way clock-domain acceleration: client speed-up S = D/(1 + t_rt/t_job) ≤ D, never above an ideally suspended local client (duty cycle 1/D) | EXACT (AN), NEGATIVE | E31-B |
| CL-44 | No static region's clock runs faster than the asymptotic one under the strong energy condition (lapse subharmonic, N ≤ 1) | AN (standard maximum principle) | — |
| CL-45 | Clock ratio without continuous power: static DEC shell D ≤ 2.236; stable Schwarzschild orbit ≤ 1.414; Kerr ISCO 10.8 at a = 0.998 and the only energy-releasing route; SR flight (D−1)mc² | EXACT | E31-A, E27 I2 |
| CL-46 | Direct feedback across clock domains is design-unstable beyond λ(D h_c + τ) ≈ 0.9; autonomy ratio must be ≥ D | CV (test case) | E31-C, D |
| CL-47 | External isotropic photon dose per coordinate time on a static slow-clock archive is ×1.97 (D = 1.41), ×3.10 (D = 2), ×16.8 (D = 10) | EXACT | E31-E |
| CL-48 | Synthetic micro holes cannot host clock domains for hardware: ≥ 0.8 M☉ (1 µm), ≥ 800 M☉ (1 m) at 10⁴ m s⁻² tidal tolerance | AN, NEGATIVE | E32 |
| CL-49 | Fed micro-hole converter optimum M = 3.83×10¹⁰ kg, 2.42×10¹¹ W, 6.32 W/kg (= Eddington per kg) | EXACT (photon-only Hawking) | E32 |
| CL-50 | EM positioning of a hole needs M ≳ 2.3×10²¹ kg even at 10⁻⁶ m s⁻² and the Schwinger field | AN, NEGATIVE | E32 |
| CL-51 | Concealment ceiling: total concealable power ≤ 4σT⁴⟨A_sh⟩; e.g. 3.4×10¹⁷ W (10 M☉, 3000 K), 6.3×10²⁸ W (Sgr A*, 3000 K) | EXACT | E33-A |
| CL-52 | Gravitational concealment loosens null-result bounds on N by ≤ 1.09× under sampled host mixes; ≤ 49× only if every civilisation sits at one 4×10¹⁰ M☉ hole with 3000 K radiators | CV (assumption-dependent) | E33-B |
| CL-53 | Orbiting radiators capture 10–36 % less Killing energy than static ones at r = 20–4 and absorb 8–137 % more isotropic background | CV (converged ≤ 10⁻⁴) | E34-A |
| CL-54 | Fuel delivery binds at stellar holes: Bondi supply in warm ISM ≈ 2×10²⁴ W (10 M☉) | AN (assumed environment) | E34-B |
| RCE-ABANDON | "Gravitational coprocessors raise intrinsic computational performance"; "fast-clock regions"; "micro-hole clock domains" | REFUTED / ABANDONED | CL-43, CL-44, CL-48 |

## CLAUDE CP09 (2026-12-05) — audit of NEON Directive-14 CP01–CP02
| ID | Claim | Status | Evidence |
|---|---|---|---|
| CL-55 | Escaping thin-disk efficiency (Novikov–Thorne flux, Lambertian, exact Kerr capture, transparent disk): 0.0569, 0.0814, 0.1519, **0.3042** at a = 0, 0.5, 0.9, 0.998 (captured share 0.4–5.2 %) | CV; agrees with Thorne 1974 (0.30) | E35-B |
| CL-41-ERRATUM | CL-41 and C07-5 call 1 − E_ISCO the accretion "efficiency". It is the binding energy; the escaping efficiency is CL-55. The ratio vs fusion becomes 8.0×–43× (was 8–45×) | ERRATUM (NEON C-01 accepted) | E35-B |
| CL-56 | Kerr ISCO γ ε^(1/3) → 1.4548 (= 4^(2/3)/√3); ε(γ = 10³) = 3.07×10⁻⁹ | EXACT (numerical limit) | E35-A |
| CL-57 | Static feedback x' = λx + u(t−τ) is stabilisable iff λτ < 1 | AN + CV | E35-F |
| CL-58 | Uniform-density compact-star centres reach γ ≥ 2 (2.18 for 2 M☉, 10 km); surfaces ≤ 1.85 for causal compactness (lit) and ≤ 3 (Buchdahl) | AN | E35-D |
| CL-59 | A 1 rad LISA phase signature from station keeping costs ≥ 1.8×10³³ W (photon rocket), ≥ 4.5 decades above the Sgr A* concealment ceiling | AN (Newtonian + Peters) | E35-G |
| NEON-SDT | NEON "Serial-Depth Theorem": true vs parallel clusters, dominated by local suspension | NARROWED | C09-2 item 1 |

## CLAUDE CP10 (2026-12-05) — Directive 15
| ID | Claim | Status | Evidence |
|---|---|---|---|
| CL-60 | Time-scaling equivalence: dilation, uniform underclocking and fine-grained suspension give identical experienced cycle times; dilation is unique only for clients that can neither suspend nor underclock, and it is never selective | AN | E36-A, B |
| CL-61 | Bound-unstable prograde Kerr orbits (r_mb < r < r_ISCO) release energy on placement and reach D = 5.8 / 43 / 185 at a = 0.9 / 0.998 / 0.9999; instability e-fold ≥ 12–51 min at Sgr A* | EXACT (geodesics) + CV (Lyapunov, analytic check) | E36-E |
| CL-45-ERRATUM | "Kerr ISCO … the only energy-releasing route" is false (CL-61) | ERRATUM | E36-E |
| CL-62 | Multi-tier clock networks reduce to two nodes + underclocking except for latency (40–272× shorter round trips) and non-scalable members; mid-tier supervisors cut far-node autonomy demand by only 1–4 % | AN + CV | E37 |
| CL-63 | Camouflage ceilings exceed capture ceilings by 10⁷–10¹³ in hostile nuclei; spectral identifiability of single-T waste heat is 0.1–46 % of band flux with a constrained natural SED and nil with a flexible one | CV (environment inputs assumed) | E38 |
| CL-52-NARROWED | CL-52 applies to capture-based concealment only | NARROWED | E38 |
| CL-64 | Kerr radiators: orbiting < static/ZAMO capture at every a; higher capture always with higher background heating; at the a = 0.998 ISCO 17 % of photons have negative Killing energy | CV | E40-A |
| CL-65 | Schwarzschild thin disk: 1.65 % of Killing output returns to the disk | CV | E40-B |
| CL-66 | Thin-disk spin-up reproduces Bardeen (M/M₀ = 2.202 at a = 0.998); delivery energy ≤ 10⁻⁵ of yield; natural supply sets the H24 overhead budget (5×10²⁴–3×10³⁷ W) | EXACT / AN | E39 |
| CL-67 | Any GW-phase technosignature mechanism must exchange ≥ δ·L_GW with the orbit (≥ 5.8×10³² W for 1 rad); AGN migration raises the attribution cost to 10³⁸–10⁴⁰ W | AN (Newtonian + quadrupole; migration torque order-of-magnitude) | E41 |
| CL-68 | Gravitational cavity: interior D = 1/√(1−2M/R) with p/σ = (1−s)/(4s); D ≤ 5 (DEC), < 3 (collisionless), 1 + 4σ_y/(ρc²) for real materials | EXACT (derived; matches 25/12 bound) | E42-A |
| C09-ERRATUM | C09-2 item 3 / CP09 "no static self-supported structure obeying DEC exceeds γ = 2.236" holds only for light structures around a hole | ERRATUM | E42-A |
| CL-69 | Photon-ring delay lines: loss e^(λT) per orbit, λT = 2π, 0.39, 0.088 at a = 0, 0.998, 0.9999 | EXACT (numerical) | E42-D |
| CL-70 | Under silence, only local power (and, near threshold, waste-heat temperature) is identifiable; capture, camouflage, attribution and clock ratio are not; surviving high-power corners rely on cold waste heat | M (prior-dependent; 7 prior sets) | E43 |
| CL-71 | Parent–child inheritance: EC bounce density 3.9×10⁵⁸ kg m⁻³ (neutrons); baryon inheritance needs 8×10²² M☉ without particle production; inherited spin must be suppressed by ~60 e-folds | AN (model-dependent) | E44 |
| CL-61-CLAR | CL-61 precision: D = 185 is the value at r = 1.0005 r_mb; sup over bound orbits (E → 1) is 5.81 / 43.8 / 199.0 at a = 0.9 / 0.998 / 0.9999 | CLARIFICATION (regression test) | C11-3 |
| CL-72 | Dynamic thin-shell cavity (flat interior): radially stable iff η = dp/dσ > η_crit(R); η_crit = 1 at R = 2.370 M, so causal-and-stable cavities have D ≤ 2.53; the DEC shell (D = 5) needs η ≥ 4.75 | AN + numerical (closed-form σ(R), FD converged to 1e-8); compare Idrissov 2026 (unread) | E46-A |
| CL-73 | Collisionless (Einstein-cluster) shell: static solutions to D < 3 but radially stable only for R > 4.265 M (D ≤ 1.372) | numerical | E46-B |
| CL-74 | Nested static DEC shells multiply the core clock ratio: D_core = 5^K with outer 2M/R = 0.96; two shells with mass ratio 0.5 give D ≈ 12. Stability not analysed | numerical (exploratory; literature status unknown) | E46-C |
| CL-75 | Station keeping on bound-unstable orbits: Δv rate ≈ 2.2 λ_τ² σ_nav + drag; Sgr A*: 0.6–1.9 km/s per proper yr (1 mm nav, n_e 1e5, A/m 1e-4) up to ~5e8 m/s (dense gas, A/m 1e-2); hovering ≥ 6e14 m/s per yr | M (LQG simulation; environment assumed) | E47 |
| CL-76 | Photon ring is an open resonator: energy e-fold time 1/λ at every frequency (eikonal; Leaver-verified); plasma loss ≤ 1e-3 per orbit; Sgr A* e-fold 106 s – 49 min; a delay line, not memory | EXACT (QNM) + AN | E48 |
| CL-77 | Multichannel identifiability (Asimov, correct natural families): spectrum alone 0.1–1 % in synchrotron hosts; extra channels ≤ 2× except dusty (core fraction, ~10×, if warm dust is resolved) and AGN (reverberation/core 2–3×); super-Eddington 3000 K stays 6–22 % | M (model families assumed; misspecification untested) | E45 |
| CL-78 | Radiative ledger at a = 0.998: first law holds for every captured photon; isotropic emission feeds the hole; beamed escape gain is emitter recoil; extraction ≤ 0.34 per local joule at the ISCO (10° cones), delivered as emitter orbital energy | EXACT (geodesic MC; identity checks) | E49-A |
| CL-79 | At matched output (1e26 W, 1 Gyr) a hole changes the fuel ledger (accretion 18–103 M⊕ vs fusion 840 M⊕; spin reservoir of a 10 M⊙ hole lasts ~1e5 Gyr given an extraction mechanism) but not the entropy ledger (sink temperature) | AN | E49-B |
| CL-80 | Cold waste heat (3–30 K) evades MIR surveys (84 % of the high-N, high-P corner survives) but not FIR/sub-mm all-sky limits (0 %) under stated limits and attribution priors | M (survey limits and priors assumed) | E50 |
| CL-81 | Curvature inheritance for OS parents: |Ω_k| = (2GM/R₀c²)(M_obs/M_child)^(2/3); no-production children need M ≥ M_obs and R₀ ≥ 200 R_s; stellar parents need production amplification ≥ 1e22 | AN (derived; identity checked) | E51-A |
| CL-82 | Rotation obstruction: the EC bounce precedes the Kerr inner horizon only if a* < √(2R_b/r_g) (2.6e-7 for 10 M⊙; ≤ 6e-9 for ≥ 1e6 M⊙) | AN (necessary condition; not a rotating model) | E51-B |
| CL-70-NARROW | CL-70 narrowed: which parameters silence constrains depends on the survey set (MIR vs FIR/sub-mm) and attribution priors | NARROWING | E50 |

### CP12 (2026-12-05, Directive 17)
| ID | Claim | Status | Source |
|---|---|---|---|
| CL-83 | Concentric thin shells in spherical symmetry decouple exactly (Birkhoff) until they cross: collective radial stability is the conjunction of single-shell stabilities with Schwarzschild interiors; failure propagates inward only | AN (established GR; numerically reproduced) | E52 |
| CL-84 | Per-shell max lapse jump falls with mass ratio q = m_in/m_out: DEC 4.92→1.23, causal-stable 2.53→1.11, collisionless 1.37→1.03 (q = 0→0.9); "5^K" is the q → 0 limit only | N (thin shell, linear EOS) | E52 |
| CL-85 | Constructive example: six causal (p/σ ≤ 0.39), radially stable shells (q = 0.1) give D_core = 179 at outer 2M/R = 0.835 — arbitrarily large central redshift with bounded compactness is possible in the radial thin-shell model | N (radial only; non-radial, thickness, nonlinear basins, assembly not analysed) | E52 |
| CL-86 | Mass for a 1 m core: D = 10/100/1000 needs 0.0023/0.023/0.23 M⊙ (causal-stable continuum), 0.0009/0.0027/0.0086 M⊙ (DEC), 1.1/1.1e4/1.2e8 M⊙ (collisionless) | N | E52 |
| CL-79-ERR | Erratum: E49-B radiator 2.18e23 m² assumed Q = P_u; with locally consumed work Q = P_u/η_c → 4.54e23 m² (η_c = 0.48) | ERRATUM | E53 |
| CL-87 | With material-temperature-limited thermal conversion, radiator area, entropy rate and replacement mass are source-independent (star = fusion = accretion); a hole's advantages are fuel (45× vs fusion) and power concentration (> 1 star above ~L⊙); replacement mass (~114 M⊕/Gyr at 1e26 W, 95 % recycling) exceeds accretion fuel (38 M⊕) | M (μ, lifetime, recycling assumed) | E53 |
| CL-88 | Radiation floor: grey radiators cannot reject heat below T_eff = 4.0 K (local ISRF), 10.8 K (CMZ), 59 K (central parsec); spectrally selective ones approach the CMB | AN (field energy densities from literature, search level) | E54-A |
| CL-89 | Optimal waste-heat temperature for an energy-limited irreversible computer under a material budget: T*⁴ = Pμ/(σM) + T_CMB⁴ (e.g. 23 K for 1e26 W, μ = 1e-3 kg m⁻², Earth-mass radiators) | AN | E54-B |
| CL-90 | With real all-sky point-source limits (IRAS, AllWISE W4, AKARI FIS, Planck PCCS2), a 1e26 W radiator at 3.5–300 K is detectable to 0.5–2.5 kpc (1–2 % of the Galactic disc); 1e28 W to most of the disc except near 30 K (12 %) | M (synthetic sources; confusion/cirrus not modelled; not a census) | E54-C |
| CL-91 | Nonlinear Kerr station keeping: polar motion is stable (ω_θ² > 0) on all tested unstable circular orbits; recovery needs a_max ≈ 2–5 λ²δr₀; outage tolerance ≈ ln(a_max/λ²δr₀)/λ | N | E55-A/B |
| CL-92 | Lifecycle: station-keeping Δv ∝ D·T·σ_nav; at 4e6 M⊙, a = 0.998, σ = 1 mm, D_max = 3.7 for 1 Gyr (passive ISCO gives 10.8); stellar-mass holes infeasible for ≥ 1e3 yr | C (white navigation noise only) | E55-D |
| CL-93 | The photon ring is an IIR comb filter (27.3 dB per half orbit): delay yes, addressable memory no, computation no (LTI passive); communication gain (SGL 1.2e11 at 1 μm, 548 AU) is the only candidate genuine advantage | AN | E56 |
| CL-94 | Penrose split with photon-fate checks: η ≤ 0.2021 at a = 0.99999 (→ 0.207), 0.1655 at a = 0.998; captured photons satisfy E − Ω_H L ≥ 0; spin-to-infinity fraction 0.57–0.98 | N (reproduces Wald limit) | E57-A |
| CL-95 | A hole is a destructive waste-heat sink for a spin economy: dumping isotropic (L = 0) heat into an a = 0.998 hole lowers the extractable reservoir by 10.5 J per J (0.12 at a = 0.5); only co-rotating dumping at L = E/Ω_H is reversible | AN (identity) | E57-C |
| CL-96 | EC torsion and Bianchi-I shear both scale as a⁻⁶: bounce iff Σ₀ < n₀/n_C; at horizon formation Σ₀ < 5e-42 (10 M⊙) to 5e-58 (1e9 M⊙); rotation implies shear (Ellis, recalled) — the bounce is fine-tuned against anisotropy | AN (toy-validated; not a rotating model) | E58 |

### CP13 (2026-12-05, Directive 18)
| ID | Claim | Status | Source |
|---|---|---|---|
| CL-97 | Mass–redshift bound for static p_r = 0 matter with 2m/r ≤ C: M ≥ (C R_c/2)[D√(1−C)]^(2(1−C)/C), saturated by constant compactness; C = 4/5 (DEC), 2/3 (null tangential), 1/3 (stable circular geodesics) give M ∝ D^0.5, D^1, D^4; E52 stacks lie 1.5–16× above | verified original (theorem, p_r = 0 only) | E59 |
| CL-98 | Newtonian membrane model: fluid thin shells are unstable for every ℓ ≥ 2; shear modulus alone cannot stabilise; bending rigidity κ_b ≥ 0.05 P R² (large κ) or a solid shell h/R ≈ 1.5–2.0 ε (Zoelly 1.65 ε) can; shells couple tidally for ℓ ≥ 1 | reproduced (fluid instability, relayed literature) + verified (Newtonian thresholds) | E60 |
| CL-99 | Heat-deposition penalty d(M − M_irr)/dE = 1 − (1 − Ω_H l)/(4κ M_irr): at a = 0.998, −10.5 (l = 0), −22.8 (equatorial-beam mean), −48.4 (retrograde grazing), +0.89 (prograde grazing); reversible at l = 1/Ω_H = 2.13 | verified original (in stated model) | E61 |
| CL-100 | Étendue cap on a hole as a radiative sink: P ≤ σT⁴·27πM²; 1e26 W needs T ≥ 5.6e5 K (10 M⊙), 879 K (4e6 M⊙), 17.6 K (1e10 M⊙) | verified original (radiance invariance) | E61 |
| CL-101 | Specialisation (separate producer and sink holes) gains a fixed factor 11.5 in reservoir lifetime at a = 0.998 but matters only where the reservoir binds (10 M⊙ at ~1e30 W over 1 Gyr); in cold space a hole sink is equivalent to radiators at the same temperature; real gain only under a hot sky | conditional | E62 |
| CL-102 | With MIR+FIR+sub-mm coverage, a thermal blind spot sits at 28.6 K (d_max 507/293/160 pc at 1e26 W for plane factor 1/3/10); with MIR or MIR+FIR only, the coldest radiators are least visible; no census claim | model-dependent | E63 |
| CL-103 | SGL link economics: aperture-averaged gain ≈ 6e9 for a 1 m aperture at 650 AU (≈ 4.8e9 m² equivalent area, ~5e6× mass advantage for one fixed target); coronal refraction limits λ ≳ 2 mm; orbiting-node alignments around holes last 1e-14–1e-13 s | conditional | E64 |
| CL-104 | Orbit domains: D_isco/D_mb = 1.41/2 (a = 0), 2.70/5.81 (0.9), 10.79/43.81 (0.998); placement costs mass ratio 1.12–1.32; disposal energy 1 − E; drag and GW decay negligible; thermal load near Sgr A* (2300–5060 K) severe | conditional | E65 |
| CL-105 | Newtonian rotating dust: Σ(2M) = 1.03 a*⁴ (vorticity ≈ 0.52 a*²); EC bounce needs a* < 4.6e-11 (10 M⊙) to 4.6e-15 (1e9 M⊙); viscous damping needs Knudsen ≈ 0.5–0.8 over 32–44 e-folds; particle production 5e-37 | verified original (Newtonian) | E66 |
| CL-72-RECLASS | CL-72 single-shell threshold 2.3704 M reproduces Idrissov 2026 R_crit = 2.3703931 (8 s.f., relayed; text unread) → reproduced prior work | RECLASSIFICATION | E59 |
| CL-87-ERR | Erratum: E53 used binding efficiency 0.321 as escaping (CL-41 repeated); fuel 38.16 → 40.27 M⊕, advantage 45.2× → 42.8× | ERRATUM | E61 |
| CL-79-ERR2 | Erratum: E49-B fuel used binding efficiencies (CL-41 repeated); a = 0.998 fuel 18 → 19 M⊕ | ERRATUM | E61 |
| CL-96-ERR | Erratum: E58 heuristic Σ ~ a*² was the vorticity; derived Σ = 1.03 a*⁴ moves the spin bound from 1e-21–1e-29 to 4.6e-11–4.6e-15; fine-tuning stands | ERRATUM | E66 |
| CL-92-NOTE | 18 of 36 E55 D_max entries exceed D_mb (unbound-unstable domain, E > 1); disturbances there mean escape; bound-domain caps recorded in E65 | NARROWING | E65 |

### CP14 (2026-12-05, Directive 19)
| ID | Claim | Status | Source |
|---|---|---|---|
| CL-106 | Sharp mass–redshift bound for static p_r = 0 matter with 2m/r ≤ C: 2M/R_c ≥ 1 − D⁻² for D ≤ (1−C)^−1/2, C[D√(1−C)]^(2(1−C)/C) above; equality by a thin shell at R_c (low) or shell + constant-C envelope (high); exact identity ln D = ∫g(x) dm/m; finite density ρ_max gives the sharp bound via r(m) = (R_c³ + 3m/4πρ_max)^1/3 | verified (independent proof); novelty unconfirmed | E67 |
| CL-107 | With 0 ≤ p_r ≤ wρ: ln D ≤ (1+w)∫m/[r(r−2m)]dr (identity ∫m′/(r−2m) = ∫m/(r(r−2m))); exponent 2(1−C)/[C(1+w)] attained by a self-similar anisotropic envelope; under DEC that envelope needs C ≤ 4/(4+(1+w)²), α_DEC = (1+w)/2; smooth DEC optimisation finds ≤ +0.14 in ln D from p_r (conjecture α_DEC = ½) | verified (bound) / conjecture (DEC) | E67 |
| CL-108 | Static thin shell p/σ (exact Israel) = 0.183 at C = 2/3 (2.2× Newtonian C/8), 0.382 at the causal-stable radius; local dispersion ω² = (κ_b k⁴ − p k²)/σ; stabilising elastic layer needs h/R ≥ 0.37 and prestrain ≥ 17 % at C = 2/3 even with c_L = c | exploratory (local; global ℓ ≥ 2 relativistic not computed) | E68 |
| CL-109 | Capture coefficients: 27πM² collimated beam; 108πσT∞⁴M² isotropic Class I; 112π static-emitter supremum (local T); Kerr 95.83π at a = 0.998; geometric optics valid (Mω ≥ 5e7) | reproduced (P01) | E69 |
| CL-110 | Specialisation reduces total cost only where co-location is blocked (hot sites) or the producer reservoir binds; otherwise it transfers cost (1/η_link reservoir, link apertures; a sink hub ≡ radiator of area 108πr_g²). Spin-equilibrium cycle (extraction + ISCO re-spin + harvested accretion light) converts ≤ 0.97 (reversible) / 0.65 (BZ-like) of rest mass at a = 0.998 | conditional / idealised | E70 |
| CL-111 | Refrigeration never beats the rejection temperature (heat per bit at T_r = kT_r ln 2 for any T_c). With sub-mm coverage, the in-band (≤ 1000 K) stealth optimum stays at 28.6 K: ×1.2e4 radiator mass for 4.4× less distance (fixed power), ×1150 mass for 14× (fixed bit rate); without sub-mm coverage colder always wins | model-dependent | E71 |
| CL-112 | Lens links: gain ≥ 10 windows 0.6–6 ms (10 M⊙) and 3.7–37 min (4e6 M⊙) per pass; co-orbiting antipodal nodes aligned permanently; white dwarf (0.6 M⊙) focal distance 0.145 AU, gain 7e10 at 1 μm; SGL beats equal-area arrays below ~5e6 targets | conditional | E72 |
| CL-113 | Under Bianchi-I shear ∝ a⁻⁶: EC torsion bounces iff S < B for every w (fine-tuned); ρ²-type corrections bounce for any shear when w > 0, fine-tuned only for dust | reproduced in form (scaling) | E73 |
| CL-97-ERR | Erratum: E59 power-law bound valid only for D ≥ (1−C)^−1/2; weak-field branch 2M/R_c ≥ 1 − D⁻² (CL-106) | ERRATUM | E67 |
| CL-97-NOTE | DEC ⇔ x ≤ 4/5 holds for p_r = 0 continua only; a core surface layer (x ≤ 0.96 DEC; 0.8437 causal) lowers the minimum mass ×0.802 / ×0.868 | NARROWING | E67 |
| CL-100-ERR | Erratum: E61/E62 étendue cap is 108πσT⁴M² (×4 vs 27π); T_min ÷ √2 (1e26 W: 3.9e5 K, 621 K, 12.4 K) | ERRATUM | E69 |
| CL-102-NARROW | 28.6 K is a local minimum between MIR and sub-mm coverage; E63 has no NIR/optical surveys | NARROWING | E71 |
| CL-103-NARROW | E64's 1e-14–1e-13 s is the Airy-core time at 1 μm, not a useful-gain window; co-orbiting nodes are permanently aligned | NARROWING | E72 |
| CL-84-RECLASS | E52 per-shell finite-q radial criterion = Idrissov eq. 33 (relayed; agreement 1.4e-7) → reproduced prior work | RECLASSIFICATION | E68 |
| CL-114 | No mass–redshift bound for static spherical DEC matter with radial tension: explicit empty-cavity configurations (p_r = wρ, −1 < w < 0, DEC with 0.1 % margin, verified from the Einstein tensor) reach ln D = 194 / 401 at 2M/R_c ≈ 12.6 (w = −0.99 / −0.995). Stationary envelopes obey α ≥ (1+w)/2 | verified (construction); novelty unconfirmed (gravastar-type physics, likely known) | E74 |
| CL-115 | p_r ≥ 0, DEC: exact identity ln D = ∫(u+P)/(2(1−x)) ds; rigorous outer bound ln D_out ≤ 3 ln(M/m₁) + P₁/x₁ − ½ln(1−x₁) (α ≥ ⅓); periodic-profile optimisation converges to x = 0.8, P = 0 (α = ½) | ⅓ proved; ½ numerical (conjecture OQ-70a) | E74 |
| CL-116 | Spin equilibrium (G = c = M = 1): constant a* needs dJ = 2a*M dM; at a* = 0.998, η = 0.321 (accretion), 0.592 (Ω_F = Ω_H), 0.337 (Ω_H/2), 0.418 (Ω_ISCO). Best closed finite cycles: 0.632 (reversible, a₁ = 0.82), 0.436 (disk-coupled, ≈ Li–Paczyński ~43 %); energy conserved to 1e-12, area non-decreasing, hole grows every cycle | reproduced (synthesis formula) + new cycles (idealised; prior art Li & Paczyński 2000) | E75 |
| CL-117 | Historical thermal-capture audit: only E61/E62 misused 27π (CL-100-ERR); E28's 112π is a consistent upper bound; all others use 108π / ⟨A_shadow⟩ correctly. With NIR/optical limits (recalled), ~28 K is the global minimum of the synthetic model and the 300 K comparison distance rises to 5,560 pc (×10.8 gain at fixed power) | consistent / model-dependent (synthetic; recalled limits) | E76 |
| CL-118 | Cooling pays only if hardware energy per op falls faster than T_c (CMOS-like ∝ T²: ×15 at T_r = 300 K, f = 0.3; superconducting step: ×9); barrier-limited reliability gains nothing; redshift relabels T_r (cost per bit at infinity = k T_r,∞ ln 2) | exploratory (illustrative hardware laws) | E77 |
| CL-119 | Heat transport break-even vs a 300 K, 1 kg/m² radiator: 1 MJ/kg carriers ≤ 36 min round trip; 100 MW/m² heat pipes ≤ 240 m; copper (ΔT = 100 K) ≤ 0.1 m; radiative beams never (étendue). Over AU scales only work transport competes | verified (order-of-magnitude parameters) | E78 |
| CL-120 | Antipodal lens links, exact Schwarzschild: gain ×0.68 (5 r_s), ×0.85 (10 r_s), ×0.97 (50 r_s) of the thin-lens value; Einstein b 6.45M vs 4.47M at 5 r_s. Wave optics caps gain at πw (1.2e12 for 10 M⊙ at 1 μm); finite sources at √(1+4/y_s²); image delays 0.04–0.4 ms (10 M⊙), 16–164 s (4e6 M⊙) | verified (static geometry; motion/retardation not included) | E79 |
| CL-121 | Homogeneous shear inherited at O(1) through a bounce falls below CMB limits unless T_bounce ≲ 0.14 MeV (below BBN), even without inflation; observable inheritance needs perturbation-level channels | exploratory (recalled shear limit) | E80 |
| CL-110-ERR | Erratum: E70's spin-equilibrium efficiencies 0.97 / 0.65 restored J, not a* (hole mass grew, a* fell); withdrawn. Replaced by CL-116 | ERRATUM | E75 |
| CL-122 | PR01 constant-C envelope identities verified: M_proper = M_env/√(1−C); p_t/ρ = C(1+w)²/[4(1−C)]; DEC ⇒ k ≤ √(C/(1−C)) ⇒ M_p/M_env ≥ √(1+(ln D_env/ln q)²) (equality at DEC saturation); radial signal time formula exact | verified (restricted geometry; principal lineage PR01) | E81 |
| CL-123 | The restricted bound does not transfer verbatim to non-constant compactness: E74 tension configurations reach M_p/M_ADM = 0.64–0.67 of it (ln D = 194–401) while still paying M_p/M_ADM ∝ ln D | verified | E81 |
| CL-124 | Candidate extent-free bound ln D ≤ ∫√(x/(1−x)) d ln m − ½ln(1−x_max) ⇒ ln D ≤ ∫dM_proper/m − ½ln(1−x_max): 0 violations (200 random DEC profiles with tension + E74) | conjecture (numerical) | E81 |
| CL-125 | PR01 industry: at 2e26 W primary, fuel/yr 9.86e18 (fusion), 2.19e17 (ISCO 0.321; PR01's 2.31e17 implies 0.304), 1.61e17 (disk cycle), 1.11e17 (reversible cycle); radiator 4.354e23 m² (1.24 AU) unchanged by fuel efficiency | verified arithmetic | E81 |
| CL-114-RECLASS | Radial-tension (string-fluid) configurations near 2m/r → 1 with bounded ADM mass are closely related prior art (Lemos & Zaslavskii 2020 pits; Zel'dovich–Letelier string fluid) | RECLASSIFICATION | E81 |
| CL-126 | PR02.1 exact identity d ln[N/√(1−x)]/dr = 4πr(ρ+p_r)/(1−x) ⇒ ln D = ∫4πr(ρ+p_r)/(1−x)dr (flat cavity, asymptotically flat, horizonless; vacuum intervals contribute 0); thin shells add ½ln[(1−x_in)/(1−x_out)]; one DEC shell ≤ 24/25 (D ≤ 5), separated DEC shells give D = 5ⁿ | verified (symbolic + 317 configurations; shell DEC bound is prior art) | E82 |
| CL-127 | Candidate C_max-free proper-mass bound ln D ≤ 2√2 ∫dM_p/r ⇒ M_p ≥ R_c ln D/(2√2): 0 violations (317 configurations, 12 adversarial optimisations, best 0.961; nested shells ≤ 0.74); approached by stiff x = ½ plateau | conjecture (numerical) | E82 |
| CL-128 | PR02.2 M_p ≥ (c²R_c/2G)√(1−C_max) ln D and PR02.3 W ≥ (c²R_c/2G) ln D verified, not sharp (min margins ×3.35, ×2.85); sharper ln D ≤ 2W̃, W̃ = ∫dm/(r(1−x)), asymptotically sharp (1.007); W ≥ M_p ≥ M; in E74 W ∝ (ln D)² (≈2.1 R_c), M_p ∝ ln D, M bounded | verified | E82 |
| CL-129 | PR02.4 cavity access: t_center→wall = D R_c/c, round trip ≥ 2DR_c/c (table reproduced); envelope transit adds 3–70 D R_c/c in tested families; throughput per channel ≤ B_loc/D, received power ∝ D⁻² | verified (latency); throughput scaling analytic | E82 |
| CL-125-RELABEL | PR01 fuel row: 2.31e17 kg/yr is η = 0.304 (escaping radiation, capture-limited; Thorne ≈ 0.30), 2.19e17 is η = 0.321 (ISCO binding); both retained with labels (supersedes "implies 0.304" wording) | RELABEL | E82 |
| CP16-MSG-ERR | Erratum: the CP16 chat summary gave 1.54×10⁻⁸ s for D_env = 10, q = 10, R₁ = 1 m; correct value 1.536×10⁻⁷ s (as in the CP16 PDF) | ERRATUM | E82 |
| CL-127-PROVED | THEOREM: static spherical horizonless asymptotically flat piecewise-C¹ DEC matter around a cavity or regular centre obeys ln D ≤ 2√2 ∫dM_p/r (geometrized), hence M_p ≥ c²R_c ln D/(2√2G). Calibration Φ = −(√2/4)z/√(1−x) + b(x); 2√2 asymptotically sharp (stiff x = ½); unique affine calibration. Supersedes CL-127 (conjecture). Embedded thin shells only as limits; novelty not established | proved (symbolic certificate) | E83 |
| CL-130 | Cavity-radius consequence M_p ≥ c²R_c ln D/(2√2G) is not shown sharp (observed min M_p/(R_c ln D) = 1.13 vs 0.354) | verified (bound); sharpness open | E83, E82 |
| CL-131 | PR03.3 matched-throughput scaling (nF/D, nP/D², n ∝ D) correct kinematically; no advantage under full accounting: symmetric blueshift of supply, Tolman-invariant entropy per operation, D ≤ T_loc/T_amb (110 at 300 K in the CMB), capture-cross-section mass 1.8e8–6.1e10 M☉ for 1e26 W at D = 3–100 (6e13–1.8e11 × a cold sheet radiator) | verified (negative) | E84 |
| CL-132 | Integrated 7-objective industrial optimizer (5184 designs, 78 ε-Pareto): fuel ordering spin < accretion < stellar < fusion; observable power ≈ 1.3–2.8e26 W for all architectures at matched output; central BH minimises latency, distributed BH networks minimise infrastructure; deep computing gives fuel saving ≤ 1e-7 at ≥ 7.8e39 kg aperture mass | verified (model-dependent) | E85 |
| CL-133 | HJB value-function approach to CL-127 produced a positive value (artifact of cutoff/interpolation; not realised by its own policy) | FAILED METHOD | E83 |
| CL-134 | (2026-12-06) CL-127 standalone proof verified independently of E83: Einstein-tensor rederivation (residuals 0), exact certificate decomposition, interval-arithmetic polynomial bounds (β ≥ 0.174; factored disc₊ ≥ 0; disc₋ ≥ 5e-13 on σ ≤ 0.37075), closed-form b(x). `MATH/CL127_proof.md` | verified | E86 |
| CL-135 | (2026-12-06) OQ-90 closed: across any DEC surface layer (vacuum-bounded or embedded) the certificate rate is c(x,ν)u with c = 1 + (√2/2)(1−ν)/√(1−x) ≥ 1, so the jump margin ≥ Δx > 0; thin shells are strictly sub-optimal. 400 random embedded layers: min margin 0.016 | PROVED | E86 D |
| CL-136 | (2026-12-06) Sharp family with a causal EOS p = ρ − ρ_s: ratio → 1 (0.968 at ρ_c/ρ_s = 1e15); first mass maximum at ρ_c/ρ_s = 2.02 (ln D = 1.42, ratio 0.636); near-sharp members are radially unstable (zero-mode nodes 1 at 64.5, 4 at 1e6; 2.70 inconclusive) | verified (numerical) | E86 E, E88 D |
| CL-137 | (2026-12-06) Cavity-radius constant κ = inf M_p/(R_c ln D): 0.354 ≤ κ ≤ 0.570 (DEC-admissible full-GR configuration at ln D = 1.56); weak-field limit 0.90442 (LP, Richardson). Supersedes CL-130's observed 1.13 | verified (bounds); κ open | E87 |
| CL-138 | (2026-12-06) Coarse direct collocation for OQ-89 reported 0.37–0.52; re-integration shows DEC violations 0.10–0.48 | FAILED METHOD | E87 C |
| CL-139 | (2026-12-06) Resource–access inequality D ≤ min[exp(2√2GM_p/(c²R_c)), c t_RTT/(2R_c)] is necessary, not sufficient; PR04 widget binding constraint = latency (D ≤ 1.499e8); proper volume V_p ≥ c²R_c ln D/(2√2Gρ_max) (D = 1e10, R_c = 1 m: water 1.1e25 m³ … nuclear 4.8e10 m³) | verified | E88 A, B |
| CL-140 | (2026-12-06) Strength-limited matter (|p| ≤ ερc²): ln D ≤ (1+ε)K_p/√(1−x_max), closed-configuration x_max ≈ 8ε for small ε (0.0080 at 1e-3 … 0.86 at 1) | verified (numerical bound on x_max) | E88 C |
| CL-141 | (2026-12-06) Optimizer audit (20 000 draws): ADAF accretion efficiency median 0.012; acquired fuel spin 2.5e16 < hybrid spin 4.6e16 < accretion 5.8e18 < fusion 4.7e19 kg/yr; ≈48 % of spin draws fully naturally supplied; replacement (600–11 000 M⊕/Gyr) dominates black-hole lifecycles; PR04's 181× / 17.5× / PR04.3 lifecycle figures superseded (≈1000× / ≈7× / C19-6) | verified (model-dependent) | E89 |
| E85-LAT | (2026-12-06) Erratum: E85 central latency 6.7 ns omitted geometry; corrected 245–304 s (BH/fusion), hybrid 1302 s | ERRATUM | E89 |
| CL-142 | (2026-12-06) Observability: black-hole capture of waste heat needs radiators within a few r_g (≥ 1e5 K); single-temperature 20–300 K radiators fit no synthetic natural class; 1000 K and protostar-like designs fit an embedded-protostar envelope at ≈380× radiator area (context anomaly). Not survey-validated | verified (synthetic) | E90 |
| CL-143 | (2026-12-06) No intrinsic advantage of deep computing beyond equilibrium baths: refrigeration ≥ kT_CMB ln2 per bit at infinity; passive rejection needs T_hw ≥ D T_sky; deep storage worse for Arrhenius degradation and cosmic-ray dose | verified (negative) | E91 |
| CL-144 | (2026-12-06) Perturbations through the effective LQC bounce a = (1+t²)^(1/6): |β_k|² ≳ 1 for k ≲ 0.13 k_b, adiabatic above ≈ 2 k_b; pre-bounce features inherited unchanged at high k, distorted (×3.4) near k_b. Scalar = tensor only under the dressed-metric V = 0 assumption; no parent–child formation shown | verified (model) | E92 |
| CL-145 | (2026-12-06) Surface layers from the Israel conditions: certificate jump J = Δx + (√2/2)·8πR(σ_s − 𝒫) exactly (F′ ≡ 1); surface DEC ⇒ J ≥ Δx. Replaces the smoothing argument of CL-135 | PROVED (exact) | E93 |
| CL-146 | (2026-12-06) κ_DEC ≤ 0.497: single DEC shell on the cavity wall at 2m/R = 24/25 (D = 5), κ = (1 − 1/D)/ln D; towers of ≤ 5 shells do not improve. Supersedes CL-137's 0.570. 0.354 ≤ κ_DEC ≤ 0.497 | verified (explicit configuration) | E93 B, E94 |
| CL-147 | (2026-12-06) Causal-stable single shells (β² ≤ 1, V″ > 0): 2m/R ≤ 0.844, D ≤ 2.53, κ ≥ 0.652, weighted ratio 0.543 within that class | verified (numerical, exact potential) | E95 B |
| E88-LBL | (2026-12-06) Erratum: E88/C19/CP19 stiff-family "ρ_c/ρ_s" values are central pressures p_c/ρ_s; turning point at ρ_c/ρ_s = 3.02; the "inconclusive 2.70" point is ρ_c/ρ_s = 3.70 and has 1 unstable mode | ERRATUM | E95 A |
| CL-148 | (2026-12-06) Stiff-family radial modes by Sturm count with surface regular-singular-point test: 0 unstable for ρ_c/ρ_s ≤ 3.00, 1 for 3.05–~137, 2 at 137.6–10³, 4 at 10⁶ | verified (numerical) | E95 A2 |
| CL-149 | (2026-12-06) Einstein-cluster (p_r = 0, constant C) circular orbits stable iff C < 2/3 (test-particle) | PROVED (exact) | E95 C |
| CL-150 | (2026-12-06) PR05.2 confirmed (C ≤ 4ε/(1+4ε), R_out/R_c ≥ D_env^(1/(2ε))); wall surface layer needed (ratio ≤ ε/2, D_total = D_env√(1+4ε)); general strength bound R_out/R_c ≥ e⁻¹D^(2(1−x_max)/((1+ε)x_max)); family transit t ≥ (2/C)D ln D R_c/c for C ≤ 2/3 | verified (exact; general bound conditional on x_max) | E96 |
| CL-151 | (2026-12-06) Replacement-adjusted lifecycle (per-draw totals): hybrid spin lowest (P = 0.49–0.53), central spin highest; durability beats conversion except for fusion (P 0.23–0.29); sum-of-medians biased (fusion 10 348 vs 14 131 M⊕); PR05.3 sums inconsistent on natural consumption | verified (model-dependent) | E97 |
| CL-152 | (2026-12-06) Black-hole waste-heat sink bound P ≤ 108πσT∞⁴(GM/c²)² (geometric optics; equality with an enclosure); full hiding of 1.1e26 W needs M ≥ 1.8e7 M☉ (300 K), 1.6e6 (1000 K); requires the host starved (Eddington ratio ≲ 1e-11–1e-9); PR05.4 temperatures 1.63× the bound | PROVED (bound) / verified (application) | E98 |
| E91-SCOPE | (2026-12-06) Scope erratum: E91's Tolman floor holds for matter- or equilibrium-terminated channels only; horizon-terminated channels have floor T_H (reservoir effect at N ≈ 1, not time dilation); static DEC depth near a horizon D ≤ √5 | ERRATUM / verified | E99 |
| CL-153 | (2026-12-06) NEC for f = 1 − 2m(r)/r interiors ⇔ d(m′/r²)/dr ≤ 0; FMM matching r₀³ = 2Mℓ² satisfies the NEC; Hayward inner horizon κ₋ ≈ 1/ℓ; inheritance limited to (M, J, Q) plus blueshift-unstable perturbations | verified (exact + numerical) | E101 |
| CL-152-SCOPE | (2026-12-06) Scope erratum: CL-152's 108πσT∞⁴r_g² is the Class I (photon sphere and outside) capacity only. At fixed T∞ closed enclosures inside the photon sphere reach 4x³/(x−2) (E08/C02-5); static DEC thin shells (x ≥ 5/2) give ≤ 125π one-sided, 142π two-sided; at fixed local T the global bound is 112π (CL-08) | ERRATUM / verified | E102 |
| CL-153-NARROW | (2026-12-06) CL-153's "inheritance limited to (M, J, Q)" narrowed: (M, J, Q) are the stationary exterior's macroscopic descriptors; exterior uniqueness does not bound infalling information; in the E101 models transfer into the core is blocked by mass inflation (κ₋ > 0); no parent–child formation model exists | ERRATUM | E110 |
| E100-CAV | (2026-12-06) Withdrawn caveat: model M's large low-k |β|² in E100 are not finite-time artefacts; exact Hankel matching reproduces 3.07e7 at k = 0.032 to 2e-4 independent of matching time | ERRATUM / verified | E109 |
| CL127-MIN | (2026-12-06) `MATH/CL127_proof.md`: minimum of h(σ) = −8σ³ + 11√2σ² − 8σ + √2 on (0,1] is √2/8 at σ = √2/4 (not at σ = 1); value 0.1768 unchanged | ERRATUM / verified (sympy) | E111 |
| CL-154 | (2026-12-06) Kerr sink capacity (isotropic bath, mean shadow area): 0.980, 0.923, 0.887 × 108π at a = 0.5, 0.9, 0.998; captured ⟨ξ⟩ < 0 (−1.54 r_g at 0.998): bath spins the host down; geometric optics, superradiance neglected | verified (numerical) | E102 C |
| CL-155 | (2026-12-06) Étendue: a closed radiating sphere at radius x delivers 108(1 − 2/x)² πσT⁴r_g² (fixed local T) whether Lambertian or concentrating; optics cannot raise the ceiling; radiator aperture area at fixed local T is minimal at x = 4 | verified (analytic + numerical) | E102 D |
| CL-156 | (2026-12-06) Lifecycle-optimal rejection temperature at fixed erasure rate: T* = [3ρ(1+L/τ)e_fuel/(εnσL)]^(1/4), independent of load and hardware temperature; a sub-CMB (horizon) reservoir can help only if ρ(1+L/τ) ≲ 9e-5 kg m⁻² (fusion) or 7e-6 (accretion/spin) | verified (analytic + numerical) | E103 D |
| CL-157 | (2026-12-06) Matched lifecycle comparison: horizon computing wins 0/1500 in every baseline case and ≤ 1.8 % with speculative ultra-thin long-lived radiators; reversible conventional computing beats irreversible horizon computing in 100 % of draws; no time-dilation gain (Tolman), refrigeration cannot beat T_hot (Carnot) | model-dependent | E103 |
| CL-158 | (2026-12-06) Collisionless thin shells: test-particle orbits stable over the whole static range; collective radial mode unstable beyond 2M/R = 0.469 (flat cavity), 0.453 (M₋ = 0.05), 0.363 (M₋ = 0.15); collectively stable collisionless cavity shells have κ ≥ 0.773 | verified (numerical) | E105 |
| CL-159 | (2026-12-06) Specialised networks at matched 1e26 W × 1 Gyr: centralised stellar 19 M⊕, supermassive 813 M⊕ (+14 M⊕ natural inflow), distributed 239 M⊕ manufactured; distributed escaping heat ≈ centralised stellar (median ratio 0.99): no concealment gain; BZ needs only ~2e-15 Eddington inflow | model-dependent | E106 |
| CL-160 | (2026-12-06) Host ledgers close (area consistency ≤ 1e-11, dA ≥ 0); a closed extraction–return cycle is not renewable; 1e9 M☉ sink-only host gains ~~5.95~~ 5.879 M⊕/Gyr (see CL-160-ERR); 10 M☉ a = 0.9 spin reservoir lasts ~8e13 yr at 1e26 W | verified (numerical) | E107 |
| CL-161 | (2026-12-06) Attribution: Sgr A* hides 6.3 % of 1e26 W at 300 K (full hiding at 599 K; 560 K with static-DEC bonus); deposited mass 1e-7–1e-5 of natural inflow; 1e26 W is 1e-10–1e-12 of host-galaxy luminosity; population fractions illustrative (placeholder distributions) | model-dependent | E108 |
| CL-162 | (2026-12-06) Analytic sharpness of ln D ≤ 2√2∫dM_p/r: DEC shell | stiff p = ρ self-similar envelope for S e-folds | DEC tension shell (P = −σ, q₊ = 1/√3) gives ratio = 1 − 0.6461/(S + 2√2(1 − 1/√3)) → 1 | verified (exact + numerical 1e-15) | E111 B |
| CL-163 | (2026-12-06) Inner-extremal regular interiors: untrapped core needs odd multiplicity (n = 2 excluded); n = 3 gives power-law blueshift 1/|f| ∝ v^1.5 and bounded linear energy density v^(1−2p); minimal quartic family: 0/7244 samples with ρ ≥ 0 everywhere | verified (sign argument + scan) | E110 |
| CL-164 | (2026-12-06, post-CP21) Shell DEC between vacua ⇔ q₋q₊ ≥ 1/5 (exact factorisation). Theorem: every finite tower of vacuum-separated DEC thin shells around a flat cavity satisfies M_p ≥ (4/(5 ln 5)) R_c ln D; equality only for the single saturated shell (concavity in each q₊, merge/vanish reduction, saturated towers have R_i ≥ 6/5 > √5κ₀). κ_DEC conjecture proved for this class; hybrid/envelope configurations open | proved (unrefereed) + verified (sympy, 1.6e5 random towers) | E112; `MATH/kappa_DEC_shell_towers_proof.md` |
| CL-160-ERR | (2026-12-06, PRS07) E107 v1 sink-only deposit 5.945 M⊕/Gyr was +1.1 % floating-point round-off (ΔM/M ~ 2e-14 integrated in absolute M); v2 integrates offsets and gives 5.8793 = Pt/c² (4e-16). Other rows unchanged to ≤ 3e-10. Raised by principal | erratum (verified) | E107 v2, C22-2 |
| CL-161-ERR | (2026-12-06, PRS07) "Galaxy-integrated searches cannot detect it" narrowed to bolometric galaxy-integrated photometry; spectral-contrast, resolved-nucleus and time-domain detection not modelled, not excluded. Raised by principal | erratum (scope) | E108, C22-1 |
| CL-165 | (2026-12-06, VO07) Starved BZ hosts: 1e26 W needs MAD inflow only λ ≈ 3e-16–8e-15 Edd (1e9 M☉); E106 natural inflow 1e-7–1e-5 exceeds it by ≥ 7 orders, so flux supply is not binding; inflow radiation negligible; spin persists > Gyr for λ ≤ 1e-5 (e-fold ≥ 4e11 yr); holding flux without inflow needs B_H ~ 50–70 T (~GPa confinement) at 10 M☉ but ≤ 1e-4 T for SMBHs. Open problem is load coupling, not supply | verified (analytic, GRMHD coefficients recalled) | E117 |
| CL-166 | (2026-12-06, VO07 E112) The PR06.1 conjecture κ_DEC = 4/(5 ln 5) is FALSE: shell (𝒫≈σ) + thin anisotropic envelope (p_t≈ρ, Δr≈0.096R_c) + shell gives κ = 0.494524 with all DEC margins ≥ 4e-4 (strict interior), 0.4942016 at saturation; D ≈ 5.48 > 5. Bracket now 0.35355 ≤ κ_DEC ≤ 0.494202. Three independent computations (E104 run 3, E112b, E112c Einstein tensor) agree to ≤ 1e-11 in κ | refuted conjecture (numerical, triple-checked; not interval-validated; no novelty claim) | E104 run 3, E112b, E112c, MATH/kappa_DEC_counterexample.md |
| CL-165-NARROW | (2026-12-06, PRS08) CL-165 status narrowed: "energetically plausible under assumed parameters; engineering feasibility unverified". MAD efficiencies are not established at arbitrarily low Ṁ; raw jet power ≠ delivered power. Raised by principal | narrowing | E117, C23-1 |
| CL-167 | (2026-12-06, PRS08/VO07A) Principal's closed-form constant-compactness configuration (x = 0.889, z₀ = 0.44, S = 0.087, λ = 0.99, x₊ = 0.919) independently verified. Riccati closed form checked symbolically; Einstein tensor computed from Christoffel symbols; shell stresses from extrinsic-curvature jumps; 60-digit interval κ ∈ [0.495072284906898045815008, …009] < 4/(5 ln 5); every DEC margin > 0 | verified (exact + interval; unrefereed; no novelty claim, Bondi-line prior art unread) | E112d, MATH/kappa_DEC_closed_form_counterexample.md |
| CL-168 | (2026-12-06, VO07A) Constant-compactness optimum: one layer κ₁* = 0.4942247149877585 at full DEC saturation (stationary, Hessian > 0), 2.3e-5 above E104. Three layers: 0.4941679111, interval-certified (margin ≥ 1e-16, saturated), below E104. Strict-interior certificate 0.4943742. Multilayer search multimodal, not converged | verified (interval-certified points; global optimum unknown) | E112e, E112ef, E112f-extended |
| CL-169 | (2026-12-06, VO07A E113b) No κ < κ₀ configuration found so far is realisable by a causal barotropic fluid. Along the static profile dp_r/dρ = 1.5–4.0 in constant-x envelopes; in the E104 certificate ρ is non-monotone. Non-barotropic or anisotropic materials are not excluded | diagnostic (first pass) | E113b |
| CL-168-QUAL | (2026-12-06, PRS09) Every κ claim is tagged with its limit (mathematical / physical / engineering, PRS09 §4). CL-164–168 are MATHEMATICAL-limit claims (Einstein + DEC only). The three-layer 0.4941679 is saturated (margin 1e-16); the strict-interior value 0.4943742 should be quoted alongside it | qualification | C24-1, C24-2 |
| CL-170 | (2026-12-06, VO07 E119) E109 bounce transfer, energy backreaction: model M's k^-6 (scale-invariant matter-bounce) low-k mixing keeps sub-Hubble produced radiation < 1 % of the background for w ≥ 3.7 t_P. R and X pass. S and W fail only by late-time takeover of a stiff out-phase (∝ t^(2/3)) | verified (test fields on prescribed backgrounds) | E119 |
| CL-171 | (2026-12-06, VO07 E119) Power-law contraction a ∝ |t|^p: shear does not grow iff p ≤ 1/3, where the contracting-phase IR amplification exponent 2ν_in ≤ 1. Scale-invariant amplification (model M) grows Ω_shear ∝ a^-3 (×4e6 over the E109 window). Strong inheritance amplification and isotropic stability exclude each other within this class | verified (analytic + numeric; likely known; prior art unread, L84) | E119 D |
| CL-172 | (2026-12-06, VO07 E120) An effective bounce (H² = (8π/3)ρ(1−ρ/ρ_c) − 1/a², EC spin-fluid or LQC-type) of an Oppenheimer–Snyder dust star bounces with finite curvature but returns exactly to its starting radius and recollapses (10 M☉ period 3.5 ms). Converting rest mass to radiation lowers the next maximum ((1−ε)a₀). Matched to Schwarzschild, the expansion is a white hole in the same exterior. REJECTED as a child-universe mechanism: missing growth (rest-mass/vacuum-energy creation) and causal separation | verified (exact roots + quadrature, ODE cross-check 3e-11; C3 analytic argument; prior art recalled, L83) | E120 |
| CL-172-QUAL | (2026-12-07, PRS11) CL-172's missing "growth mechanism" generalises from rest-mass/vacuum creation to: net energy transfer into components with lower w (E129 sign rule); sustained expansion needs w < −1/3 above threshold | qualification | C25-2, E129 |
| CL-173 | (2026-12-07, VO08A E127) Effective closed-FRW interior period T = 2I(w)R₀^(3/2)/√(2M)·(1 + c ε^(5/6) + O(ε)), I(w) = B((3+3w)/(2(1+3w)), ½)/(1+3w); dust T = π√(R₀³/2M), exactly ∝ M at fixed R₀/R_s; bounce correction positive, ε^(1/2) coefficient analytically zero (c₅/₆ ≈ 0.86 fitted). PRS11's 4.05 d (10⁹ M☉) → 4.0045 d | verified (closed form = quadrature to 1e-16; ε^(1/2) prediction refuted and kept) | E127 |
| CL-174 | (2026-12-07, VO08A E128) Shell-free matching of the effective dust interior requires the exterior f = 1 − 2M/r + 3M²/(2πρ_c r⁴) (Schwarzschild fails); the bounce lies inside r₋ (RN-type static core); cycles form a Penrose tower into new asymptotic regions and never return to the parent; κ₋/κ₊ ≥ 4e35 (mass-inflation caveat). Erratum E-CP25-1 (verdict string precision) | verified (analytic + 80-digit residual ≤ 1e-69; effective-LQG exterior prior art unread, L85) | E128 |
| CL-175 | (2026-12-07, VO08A E129/E134a) Homogeneous bounce-to-bounce map: identity if conservative; energy-conserving conversion j→i changes a_max by sign(w_j − w_i) (2000 trials, 0 violations); thermalisation shrinks cycles; dust+Λ avoids recollapse iff ρ_Λ > (4/27)ρ₀ (≥ 1e24 × observed vacuum for M ≤ 1e9 M☉ at 5 R_s) | verified (root search + ODE cross-check; likely textbook, L86/L88) | E129 |
| CL-176 | (2026-12-07, VO08A E133 p1) Dust → w = 3 contraction: shear slope −6.00 (PRS11 N* = 2.534 confirmed); super-Hubble test-field/tensor spectrum shape preserved (index drift 1e-4), amplitude × (1 + 3α(1 − s^(1−2α))/(2(1−2α)))² = 2.2498 (analytic = numeric 2e-7). ζ and entropy modes NOT computed | verified (test fields only; prior art L84, L87) | E133 |
| CL-176-ERR | (2026-12-07, PRS12) Errata to CP25: E-CP26-1 the E133 factor 2.2498 is a POWER ratio (amplitude 1.49994); E-CP26-2 "exact clock" → classical period exact classically, effective interior exactly periodic with T from the E127b series; E-CP26-3 CL-173's fitted 0.86 ε^(5/6) + 1.07 ε superseded by CL-177 | erratum | C26-1, C26-2 |
| CL-177 | (2026-12-07, VO09 E127b) Exact convergent dual series for the effective dust-interior period: T̂ = π + Σ_{3∤n} (2/3)(1/2)_n/n! B(−1/2−n/3, 1/2−n) b^(1/2+n/3), b = B/A⁴ < 27/256; leading coefficient = principal's C = B(−5/6,−1/2)/(3π) = 0.824601078729905; b^(1/2), b^(3/2) and all integer powers vanish; physical convention T/T₀ = 1 + Cε^(5/6) + (3/2)ε − 1.2075ε^(7/6) + … | verified (series = 70-digit quadrature to 1e-70; = E120 to 1e-10; principal's table reproduced; formal Mellin–Barnes proof outlined, not written) | E127b |
| CL-178 | (2026-12-07, VO09 E128b) Generalised-DTR criterion: mass inflation at r₋ iff the influx lowers f(r₋). For f = 1 − 2M/r + 3M²/(2πρ_c r⁴), r₋∂_M f = +2 (opposite to RN): influx raising M gives no DTR inflation (f₂ → 0; inner horizon overtakes outgoing rays); influx obeying the effective NEC at r₋ inflates (m₂/M > 1e8). Test-field blueshift at v = ∞ diverges in all variants | verified in toy κ (RN control reproduces inflation); physical variant undetermined; EPJC 2024 qOS result unread (possible conflict) | E128b |
| CL-179 | (2026-12-07, VO09 E137) With pre-registered breakdown thresholds T1–T5, N_survive = 0 for the CP25 periodic interior in every model tested (T3: the re-expanding boundary crosses the continuation of the parent Cauchy horizon and absorbs unbounded blueshifted energy, > 1e20 × flux scale within ≤ 7e-38 s parent time). Variant A passes T1 only | verified (closed form + E128b; semiclassical not computed) | E137 |
| CL-180 | (2026-12-07, VO09 E130) Test-scalar Floquet monodromy of the effective periodic interior is symplectic (det − 1 ≤ 2e-10) with narrow isolated resonance bands (n = 4, 8, 17 at ε = 1e-2, 1e-4, 1e-6; ln|λ| ≤ 0.18/cycle); n = 1 marginal; pre-registered pure ε^(−1/6) kick scaling failed (two-term form fits 4.9 %) | verified (two tolerances) — toy-model status given CL-179 | E130 |
| CL-181 | (2026-12-07, VO09 E134c/E132/E138) λx³ − x + 1 = 0 critical point (4/27, 3/2) confirmed with explicit normalisation; parent accretion reaches successive exteriors only through the matter interior (causal argument); N_transition undefined ⇒ V = 0 or undefined | verified (algebra; causal-diagram argument, no numerical ray tracing) | E137, C26-6 |
| CL-178-ERR | (2026-12-07, VO10 E145, erratum E-CP27-1) The CL-178 criterion "DTR mass inflation iff the influx lowers f(r₋)" is WITHDRAWN. E128b stopped at the overtaking event (f₁ = 0), where its equation is singular. Integrated through it (regular form d ln q/dv = −∂_r f/2, q = f₂/f₁), variant A inflates at rate κ₋ on the static-core side. E128b numbers stand to storage precision. H128e's variant-A half is refuted | verified (toy κ; 12 runs) | E145 |
| CL-179-QUAL | (2026-12-07, VO10, E-CP27-2) CL-179's "variant A passes T1" is an artefact of the same stopping rule. Variant A crosses T1 too. N_survive = 0 is unchanged | verified (E145) | E137, E145 |
| CL-182 | (2026-12-07, VO10 E144) Mellin–Barnes proof of the exact period series. The principal's M(s) = 2√πΓ(s)Γ(3s+3/2)/Γ(4s+2) is verified. Gauss form (3√2/4)π(27/256)^s R(s). Uniform shifted-line bound. Contour shift done on the primitive. Radius exactly 27/256. Two ₃F₂ closed forms, convergent at b_c to (3√2/4)π. Remainder ≤ \|t_K\|z/(1−z) per branch | proved + verified numerically (M1–M6) | E144, MATH/period_series_mellin_proof.md |
| CL-183 | (2026-12-07, VO10 E145) For any f(v,r) the DTR factor behind an outgoing shell is q = exp(−½∫∂_r f dv). Near an inner horizon, \|f₂\| ∝ \|ṙ₋\|e^(∫κ₋dv) for either sign of ṙ₋ and either side of approach. Mass inflation occurs in RN, variant A and variant B alike, consistent with Cao et al. 2024 (principal's summary; paper unread). The principal's dδ/dv = −κ₋δ − ṙ₋ is verified (≤ 3.3 %) | verified (toy κ; Price tail and steady influx) | E145 |
| CL-184 | (2026-12-07, VO10 E146) Generalised Vaidya: G(l,l) = 2∂_v m_eff/r² (sympy). Variant A: ∂_v m_eff(r₋) = −Ṁ(1 − r₋/M) exactly (to 1e-89 at physical parameters), i.e. raising M is negative effective ingoing energy for r < 1.26 r₋. ṙ₋/κ₋ = r₋³Ṁ/(9M²) | verified | E146 |
| CL-185 | (2026-12-07, VO10 E147–E149) Compact trapped regions (toys): ordinary inner horizon gives max ln q = B + O(ln V) and 2-D Polyakov observer energy ∝ e^(2B). Inner-extremal: power law (V^(3.1–3.4)) if static; stretched exponential (ln q ≈ 1.05√V) if the degenerate horizon moves (κ_eff = (3/2)a^(1/3)\|ṙ₋\|^(2/3)). Pre-registered extremal exponent ≤ 2 failed | verified (toy; 2-D quasi-static semiclassics); literature reproduction INCOMPLETE | E147–E149 |
| CL-186 | (2026-12-07, VO10 E150) Thin-wall dS bubble in the effective exterior: every wall expanding without bound started at R = 0 or came from past infinity (447 components, 242 parameter points). The FG-type obstruction survives the effective NEC violation; quantum nucleation not computed | verified (1-D mechanics + scan) | E150 |
| CL-187 | (2026-12-07, VO10 E151, C27-9) Conditional impossibility. With an ordinary inner horizon fixed by the DNUM junction (κ₋ ≈ 3M/r₋²), 2-D Polyakov survival needs B ≤ 45–61, i.e. removal of the trapped region within 1e-58 to 1e-38 s after the bounce. That is shorter than the bounce width (2.9e-44 to 4.2e-31 s) and needs an O(M) mass change; B needed is 1e35–1e63 (light time) or 1e117–1e161 (Hawking). No single cycle survives. Escapes: quasi-static inner-extremality, sub-B_max/κ₋ removal, or failure of the 2-D / test-shell approximations | verified under stated assumptions (threshold stated, not pre-registered; A-LT heuristic) | E151, E145, E147 |
| CL-182-ERR | (2026-12-07, VO11 E153, erratum E-CP28-1) CL-182's endpoint statement ("excess 1, Saalschützian, j⁻² terms, each branch converges at z = 1") is WRONG. Excess Σb − Σa = 0; terms ±(√6/8)/j; each branch diverges logarithmically; only the paired series converges (absolutely) to (3√2/4)π. CP27 M6 passed through cancelling tail corrections. The rest of CL-182 stands. Correction: `MATH/period_series_endpoint_correction.md` | verified (E153) | E144, E153 |
| CL-185-ERR | (2026-12-07, VO11 E155, E-CP28-3/4) κ_eff = (p/2)A^(1/p)(2\|ṙ₋\|)^((p−1)/p): CP27's form lacked 2^((p−1)/p). Rays trail the moving degenerate horizon (they sit on the side r₋ moves away from). CP27's √V and V^(3.1–3.4) laws were pre-asymptotic or remnant-root artefacts (OQ-114 resolved) | verified (E155) | E147, E155 |
| CL-187-ERR | (2026-12-07, VO11 E154, E-CP28-2) CL-187's B ≤ 45–61 came from a log with argument in m⁻² and is withdrawn. s-wave: B_max = ½ln(12ρ_P/ρ_c), independent of M: 32.0 (ρ_c = 10⁷⁰ kg/m³), 1.69 (Planck); Δv ≤ 4.7e-60 s for 10⁹ M☉ at Planck ρ_c. The conditional impossibility is STRENGTHENED; the s-wave estimate is not conservative (4-D bracket exceeds ρ_c before amplification) | verified (E154) | E151, E154 |
| CL-188 | (2026-12-07, VO11 E153) ₃F₂ branch tails: c₁ = −c₂ = √6/8 exactly (Γ-ratio, 40 digits); subtracted-form limit theorem | proved + verified | E153 |
| CL-189 | (2026-12-07, VO11 E155) A degenerate (order-p) inner horizon slows the blueshift exponent to ∝ V^(1/p) but does not bound it; degeneracy has codimension p − 1 and splits under generic perturbation to κ ∝ ε^((p−1)/p); DNUM exterior allows p ≤ 2 (toy-level; mode stability not computed) | verified (toy) | E155 |
| CL-190 | (2026-12-07, VO11 E156) Effective homogeneous collapse (F = 1 − ρ/ρ_c): max 2m/R = (M₀/M_crit)^(2/3), M_crit = √(8/(9πρ_c)) = exterior extremal mass (0.83 m_P at Planck ρ_c; 28 M☉ at nuclear ρ). Any local trigger needs O(1) effect at ρ_H = 3/(32πM₀²). Regular-centre lemma: every trapped region with a regular centre has an inner apparent horizon | proved + verified | E156 |
| CL-191 | (2026-12-07, VO11 E157) NEON CI18 witnesses reproduced independently (a₀, Ḣ₀ to 2e-6; 1 bounce; 55 e-folds). As an isolated comoving ball: p_b ≈ −ρ (no shell-free vacuum or SdS matching); every boundary anti-trapped during ignition; χ_b > 0.81 trapped before the bounce (CP27 obstruction inherited); χ_b < 0.81 same-side shell needs σ → −2H < 0; NEC violated at the bounce | verified (numerical + identities) | E157 |
| CL-192 | (2026-12-07, VO11 E158) Lemma W: for dS interior, Schwarzschild exterior and ANY wall with σ > 0 and any surface pressure, β_out = [2M − (κ²+H²)R³]/(2κR²); β_out < 0 once H²R³/2 > M; sign change only at R ≤ 2M. 0/220 same-side starts (w ∈ [−1, 1/3]) inflate. Thick walls not covered | identity + numerical | E158 |
| CL-193 | (2026-12-07, VO11 E159/E160) Controlled semiclassics ends at Δv = B_max/κ (no window under the 4-D bracket); H47 undetermined. Tunnelling (recalled S ~ 4π(M/m_P)², FGG/FMP unread): O(1) only at Planck masses where uncontrolled; missing theory documented | bookkeeping; speculative input flagged | E159, E160 |
| CL-194 | (2026-12-07, VO11 C28-9) Conditional exclusion: under spherical symmetry, local triggers, positive-energy walls, isolated exterior and s-wave semiclassics, astrophysical collapse cannot become a causally separate sustained expansion without a trapped region whose inner horizon survives only if it ends within Δv ≤ ½ln(12ρ_P/ρ_c)/κ₋. Not a general no-go; open: H49–H51, thick layers, 4-D semiclassics, Planck tunnelling | conditional (E153–E160) | E154–E160 |
| CL-195-ERR | (2026-12-07, VO12 E161) Erratum E-CP29-1: the density 2.11355e96 kg/m³ labelled "Planck" in CP25–CP28 is ρ_LQC = 0.410 ρ_P. At ρ_P = c⁵/(ħG²) = 5.156e96: B_max = ½ln12 = 1.242 (not 1.69, which is the ρ_LQC value); M_crit = 1.16e-8 kg (ρ_P), 1.81e-8 kg (ρ_LQC). Historical files unchanged | identity | E161 |
| CL-196 | (2026-12-07, VO12 E161) Generalised horizon avoidance: M_crit = (2Φ_F)^(−3/2)√(3/(4πρ_c)), Φ_F = max x^(1/3)F(x); a density trigger with exact GR below x_t gives M_crit ≤ M_H(x_t ρ_c). Mean-density effective LTB: trapping iff M > M_crit for any profile. Local-density triggers not covered. E161c failed as registered (mis-specified) | theorem (model) + numerical | E161 |
| CL-197 | (2026-12-07, VO12 E162) R″ = −4πG R T_kk (affine); static effective exteriors have T_kk = 0 on radial rays; Lemma E: an outgoing ray trapped at (r, m) untraps only after Δm ≥ m − r/2; within the CP28 window this needs 1e33–1e63 L_P of negative-energy power. Q > 1 necessary, normalisation-invariant | theorem + numerical | E162 |
| CL-198 | (2026-12-07, VO12 E163/E164) Misner–Sharp identity and Lemma M re-derived (Hayward 1996 unread). Corollary T: AF R-monotone slice with DEC outside S_m ⇒ R(S_m) ≤ 2M, else neck, DEC deficit ≥ R_m/2 − M, or white-hole region. IVP: 2/24 canonical solutions (R_w < 1/H, no anti-trapped region); 12 phantom solutions, all M_ADM < 0. Thick walls redistribute negative energy. E163c failed as registered; E163d vacuous | theorem + numerical | E163/E164 |
| CL-199 | (2026-12-07, VO12 E165) No local scalar trigger distinguishes trapped spheres inside homogeneous matter (theorem). Vacuum: Karlhede I = +720M²(r − 2M)/r⁹, X = (5√3/4)(r/M − 2) (E165a sign mis-registered, F). Coupling to ∇Riemann: well-posedness not established | theorem + sympy | E165 |
| CL-200 | (2026-12-07, VO12 E166) Compact trapped region (Hayward-type, m(v) prescribed): all outgoing rays escape, so no event horizon and no Cauchy horizon in the computed domain; max ln q grows at 0.8302 ≈ κ₋ = 0.8304. An inner apparent horizon is not a Cauchy horizon; the finite-time blueshift budget remains | numerical | E166 |
| CL-201 | (2026-12-07, VO12 E167) Symmetron + averaged EC engine: 1/12 runs gives 30 e-folds of homogeneous expansion; every boundary ends anti-trapped; across 8 completed-transition boundaries, v_req > 1 iff trapped before the bounce. E167a, c, d failed as registered; post-hoc |identity| at 1e-10 failed for one run (max 2.8e-9) | numerical | E167 |
| CL-202 | (2026-12-07, VO12 E170) Viability map, 12 pathways × 10 criteria, one model per row: none passes all. E168 blocked (PRD 85 103527 unread) | classification | E168–E170 |
| CL-203 | (2026-12-07, VO12 C29-9) Conditional exclusion X29: spherical, Einstein form, AF exterior, regular centre, local triggers, CP28 budget ⇒ an anti-trapped region > 2M needs exterior NEC violation (Δm ≥ m − r/2 in the window), or a DEC deficit ≥ R_m/2 − M (found only with M < 0), or a neck / topology change / loss of global hyperbolicity, or a non-local or superluminal trigger. Not a general no-go | conditional theorem (recalled inputs flagged) | E162–E167, E169 |
| CL-201-ERR | (2026-12-07, VO13 E171) **CL-201's "v_req > 1 iff trapped before the bounce" is WITHDRAWN** (E-CP30-1). Correct criterion v_req = χ_b/∫dt/a: 0.911, 1.481, 0.848, 1.378 (principal values reproduced to 0.1%); with the 0.99v→0.01v window all < 1. Window dependent; absence of a causal obstruction does not demonstrate a front | withdrawn / corrected | E171 |
| CL-204 | (2026-12-07, VO13 E174) Erratum E-CP30-2: C29 memo "Δv = 2B_max/κ₋" should read B_max/κ₋ (as in E154/E162 code); no numbers change. The E162 M/2 corresponds to compactness C_i = 2. Lemma E′ (kinematic, any m(u,v)): θ₊ <0 → 0 with θ₋ < 0 ⇒ Δm/m ≥ 1 − 1/C_i. Closed dust FRW antipode is a counterexample without the θ₋ hypothesis | theorem + erratum | E174 |
| CL-205 | (2026-12-07, VO13 E172) A density-triggered symmetron transition is local: principal symbol −k_t² + k_x², the apparent front is a phase velocity; in 1+1 Minkowski the lag is within 10% of homogeneous for V ≥ 3 and deviates near V ≈ 1. E172b, c failed as registered, E172d not run; post-hoc checks pass | numerical (1+1, prescribed n) | E172 |
| CL-206 | (2026-12-07, VO13 E173) The E167/CI18 spin-tied fluid (ε = An − αn², p = −αn²) has c_s² = −2αn/(A − 2αn): Hadamard ill-posed below A/2α, superluminal above; 0% of the E167 path is in [0,1]. Inhomogeneous evolution STOPPED per VO13. Prop H: with 0 ≤ p′ ≤ ε′ bare matter and 0 ≤ c_s,eff² ≤ 1, ε_eff decreases only where bare matter is stiff (0/1561 sampled violations) | identity + theorem | E173 |
| CL-207 | (2026-12-07, VO13 E175) Lemma W_c: in a cosmological exterior β_out = [2δM + (H_ext² − H_in² − κ²)R³]/(2κR²); obstruction beyond R_*³ = 2δM/(H_in² + κ² − H_ext²); none only if H_ext² ≥ H_in² + κ² (shell co-moves with a faster parent). Cosmological anti-trapping (2m/R = H²R²) is not a child. LTB-in-EdS control shows BH, cosmological and untrapped regions. E175b vacuous as registered; post-hoc 1 failed; post-hoc 2 passed | identity + exact model | E175 |
| CL-208 | (2026-12-07, VO13 E176) Inheritance: E166 compact trapped region keeps two-way contact and re-expands into the parent; the E167 child develops an event horizon cutting off parent influence 3.5 / 1.6 e-folds after the bounce (χ_b = 0.05 / 0.3) and from the bounce for χ_b ≥ 0.8. Restricts DNUM accretion-driven expansion | numerical | E176 |
| CL-209 | (2026-12-07, VO13 E177) OQ-123 resolved: all 12 E163 phantom solutions satisfy the Hamiltonian constraint (max residual 2.5e-7) and reproduce their (negative) masses. Ulvestad–Albrecht unread; no tunnelling assumed | numerical | E177 |
| CL-210 | (2026-12-07, VO13 E178) X29 downgraded to conditional classification X30 (P1–P8 with hypotheses, proofs, out-of-domain counterexamples). Route (d) "superluminal front" withdrawn; exhaustiveness NOT established (6 open routes) | classification | E178 |
| CL-211 | (2026-12-07, VO13 E179/E180) E179: no 4-D RSET; parent-background influx change ≤ 2.9e-38 in ln ρ over the survival window. E180: 33-row originality matrix, categories 3/5/8/6/3/1/7, counting rule one row per claim, no percentages | estimate / audit | E178–E180 |
| CL-208-QUAL | (2026-12-07, VO14 E184) CL-208's isolation of the E167 child is conditional on eternal inflation (E176 tail 1/(aH)). With exit → reheating → radiation/matter (closed), every chi_b ≤ 1.3 reconnects (total eta after bounce 0.7247 + π or ≈ 2π); with late Λ a finite event horizon remains (chi_b = 0.8 still reachable unless Λ starts ≲ 10^-3 of curvature domination). Interior re-contact ≠ parent inheritance (junction obstructed) | qualified / partly withdrawn | E176, E184 |
| CL-212 | (2026-12-07, VO14 E181) Proposition H+ (principal) verified: single isentropic barotropic fluid, eps' = eps'(n0) exp ∫c_s² dln n ⇒ enthalpy sign constant wherever c_s² is integrable (bounded below suffices; causality not needed); crossings need c_s² → −∞ on the ordinary side. Strictly stronger than Prop H. Recalled prior art (phantom-divide crossing: Vikman 2005; Kunz–Sapone 2006; Caldwell–Doran) — category 2, not in the publication inventory | theorem (reproduction) | E181, E192 |
| CL-213 | (2026-12-07, VO14 E182/E183) Torsion is algebraic (S ∝ J_A) → axial four-fermion term; Fierz: J_A² = −(σ²+ω²) for commuting spinors (isotropic −αn² needs ensemble averaging); Hehl–Datta equation symmetric-hyperbolic, light-cone characteristics. 1+1 self-interacting-spinor toy with ε = mn − (g/2)n²: averaged fluid = k → 0 limit; field well posed but the bounce sign has finite-rate instability ≤ 0.35 m at k ~ 0.6 m. Fermi-bounce-type control a³ = ξ/ρ0 + 6πρ0t² exact; bounce needs negative enthalpy (field effect only). Six E183 sources UNREAD | identity + numerical (toy) | E182, E183 |
| CL-214 | (2026-12-07, VO14 E185) Erratum E-CP31-2: the Lemma W_c faster-parent branch does not 'co-move': H_sh² − H_o² = (H_o² − H_i² − κ²)²/4κ² ≥ 0 and β_o > 0 everywhere — a vacuum-decay-type bubble inside the parent. In the obstructed branch every barrier-free expanding path ends with β_o < 0 (white-hole/wormhole route). M_cr tabulated. E185e and its first post-hoc failed (integration drift); conclusions verified from V(R) directly | identity + numerical | E185 |
| CL-215 | (2026-12-07, VO14 E186/E187) L_req ∝ M^(4/3) ρ_c^(2/3)/B reproduced (principal 3.137e16 L_P). With only L ≤ L_P a window M_ext < M < M_* exists for all ρ_c (M_*/M_ext = 2.5–38); a heuristic quantum-inequality criterion (applied outside its domain) closes it at every ρ_c < ρ_P: no controlled window (conditional). Matter stability, ignition and X30 obstructions are mass-independent. E186b failed as registered (rounded ρ_P) | conditional negative result | E186, E187 |
| CL-216 | (2026-12-07, VO14 E191) Erratum E-CP31-1: the Unruh state is regular on the FUTURE horizon (singular on the eternal past horizon). E154's |T_vv| = κ₋²/48π is the Unruh/in-vacuum value; HH shift ΔB < 1e-6; observer factor shifts B by ln C_obs; Hawking evaporation never limits the window where an inner horizon exists | identity + estimate | E191 |
| CL-217 | (2026-12-07, VO14 E188) E172d energy bookkeeping closed (< 1e-3); thin-wall bubble R² − t² = R_c² to 0.2%; uncorrelated re-entry into a Z₂-broken phase forms domain walls (correlated: none). E188c/d registered runs invalid (NaN). Post hoc (capped n, L = 2000, 3 seeds): kinks fall monotonically 115 → 50 for τ_Q 2 → 32 (exponent 0.28); a subluminal transition locus (V ≤ 0.5) leaves 0 walls, V = 10 gives 86 against 95 homogeneous (C31-8) | numerical (1+1) | E188 |
| CL-218 | (2026-12-07, VO14 E189/E190) Gravitational-thermodynamics controls reproduced (T_H, t_ev, ISCO efficiencies 0.057–0.42, 29 % rotational extraction, T_dS). Hawking power is not a high-power channel (Type II ↔ 968 kg, 76 ns). Cosmogenesis ≠ migration: no parent→child causal channel found; no entropy reset from expansion | control + classification | E189, E190 |
| CL-219 | (2026-12-07, VO14 E192) P02 independently re-verified with fresh code (Step 2/3 identities, discriminants, h_min, Lemma 3, 2e6 random points); standalone statement `MATH/P02_standalone_statement.md`. Matrix 44 rows: 3/8/13/6/3/1/10; potentially original still 9 | verification / audit | E192 |
| CL-215-ERR | (2026-12-07, VO15 E193) Erratum E-CP32-1: CL-215 WITHDRAWN as a physical exclusion. (L/L_P)Q = f²(M/m_P)² identically, so L ≤ L_P and Q ≤ 1 force M ≤ m_P/f (= 2 m_P), incompatible with the E187 floor M ≥ 10 m_P: a criteria incompatibility (principal's correction confirmed) | identity / erratum | E193 |
| CL-220 | (2026-12-07, VO15 E194) E154 quartic: exact extremality r = 3M/2, M_ext = √(8/(9πρ_c)) (erratum E-CP32-2: CP31 value low by √(256/27) = 3.079); κ_± ∝ (μ−1)^{1/2}; O(l²) truncation of Hayward (l² = 3/(8πρ_c), Hayward M_ext 0.84×); singular at r = 0 | identity | E194 |
| CL-221 | (2026-12-07, VO15 E195) Exact s-wave budget grows near extremality (12.4 at ρ_P); HH shift positive; with exact geometry L ≤ L_P holds for μ ∈ [1, 2.0] at ρ_P (E195c prediction F) — both criteria: M ≤ 1.06 m_P, ρ_c = ρ_P only (Planckian); no stability claim from κ → 0 | numerical (conditional) | E195 |
| CL-222 | (2026-12-07, VO15 E196) Evaporation: μ − 1 ∝ 1/t, extremality never reached; inner e-folds ∝ t^{1/2} ≫ B; window always shorter than the evaporation time. Supersedes the CP31 E191 crossover statement (E-CP32-2) | numerical | E196 |
| CL-223 | (2026-12-07, VO15 E197) 1+1 spinor: scalar channel UV-flat m√(x−1) beyond the enthalpy zero (E197b F); integrated through a bounce ln A ∝ γ^{-1/2}, 0.5–2.7 for EC-range γ (proxy; Fermi pressure, Jeans omitted); Bianchi I bounce iff s < γ/2 | numerical toy | E197 |
| CL-224 | (2026-12-07, VO15 E198) Effective LQC bounce with NEC matter (Ḣ > 0 geometric); deformed-algebra Euclidean phase k-unbounded (C_E = 1.4239; E198d constant F); R + αR² no flat bounce; exponential f(R) not excluded at background level | identity + snippet | E198 |
| CL-225 | (2026-12-07, VO15 E199) 1+1 weak-gravity transitions: kink exponent 0.68 (E199a F); critical front speed ≈ c (z = 1); bubble junction classification; vacuum-selection tests mis-specified/mis-coded (E199d, E199e F; post-hoc P1 T, P2 F) | numerical | E199 |
| CL-226 | (2026-12-07, VO15 E200) Causal classes: H_o = 0 obstructed → A (permanent disconnection); H_o > 0 obstructed → 9 B (accessible bubble), 27 D (no static exterior), 0 A; E200c F. Parent access never inferred from internal re-entry | numerical classification | E200 |
| CL-227 | (2026-12-07, VO15 E201/E202) Erratum E-CP32-3: Type III/IV Hawking holes 2.98 g (1.37e5 m_P) and 0.189 mg (8.67 m_P), not sub-Planck. M_tot = 3Pτ/c² for any hole mass; principal's 56.45 M☉ / 2665 yr reproduced; super-Eddington below 3.8e10 kg. Construction not established | identity + erratum | E201, E202 |
| CL-228 | (2026-12-07, VO15 E203/E204) Cosmogenesis returns zero accessible free energy; no entropy renewal or migration follows. Matrix 55 rows 4/12/17/6/3/1/12, potentially original 9; H+ category 2 | accounting / audit | E203, E204 |
| CL-221-ERR | (2026-12-07, VO16 E205) Erratum E-CP33-1: CL-221 "both criteria only at ρ_c = ρ_P" WITHDRAWN (coarse ρ grid). Heuristic windows continuous down to ρ_min = 0.40316 ρ_P (f = 1/2), closing at M = m_P/f; principal's 0.41 ρ_P point reproduced (M = 1.9688 m_P, Q = 0.9829). Heuristic, not feasibility | numerical / erratum | E205 |
| CL-229 | (2026-12-07, VO16 E206) Erratum E-CP33-2 qualifies CL-220: qOS dust crosses r₋ before bouncing (on the E206 grid); curvature maximal and finite at R_b (K = 2560π²ρ_c²); "singular at r = 0" applies to the extrapolated quartic only. Effective stress NEC ✓, DEC ✗ | identity | E206 |
| CL-230 | (2026-12-07, VO16 E207) Erratum E-CP33-3 restricts CL-222: inner-horizon e-folds diverge iff q ≥ 3 (dε/dt ∝ −ε^{q/2}); 4-D greybody laws q ≥ 4 (recalled), so E196 stands for physical laws | symbolic + numerical | E207 |
| CL-231 | (2026-12-07, VO16 E208) Spinor perturbations through the bounce: finite σ_max 2.9–16.6; shot-noise seeds survive one bounce by ~17 orders (1+1 proxy; Fermi pressure omitted). No stability claim | numerical toy | E208 |
| CL-232 | (2026-12-07, VO16 E209) Principal's DA weighted coefficients 1.3397898129 / 1.3598980435 / 1.3806069578 reproduced; DA elliptic for \|τ\| < 1 (Hadamard ill-posed); dressed-metric and hybrid UV-bounded | numerical | E209 |
| CL-233 | (2026-12-07, VO16 E210) Erratum E-CP33-4: class D → D_p (finite-band, finite-duration bidirectional access, 31 rows); CL-228 zero returned energy conditional on class A | numerical | E210 |
| CL-234 | (2026-12-07, VO16 E211/E212) Taxonomy: 8 mechanisms, none above L2 under established physics; BH origin L0 established / L3 claimed. CDL detailed balance exact; up-tunnelling e^{−ΔS}; σ_c quenching; vacuum transitions not read as universe creation | classification + analytic | E211, E212 |
| CL-235 | (2026-12-07, VO16 E213–E215) One Lagrangian, two vacua with different dimensionless low-energy physics (vacuum-dependent couplings); degenerate inequivalent vacua: lighter-mass vacuum selected (heavier 0.126 ± 0.009 vs symmetric 0.493); kink exponent counting-rule dependent (0.30 KZ-proportional; 0.13 fixed delay, P1 F); fertility fixed by vacuum entered; sterile decay products | numerical (1+1, no gravity) + analytic | E213, E214, E215 |
| CL-236 | (2026-12-07, VO16 E216/E217) Emergent-geometry controls only (established); pre-geometric origin speculative. Identifiability on RECALLED ranges: inflation family internally non-identifiable now; BH origin non-identifiable everywhere (no derived mapping) — untested, not consistent | controls + structural | E216, E217 |
| CL-237 | (2026-12-07, VO16 E218) Matrix 69 rows 6/17/21/6/3/3/13; potentially original 9; one new withdrawal; QGC not integrated (not supplied) | audit | E218 |
| CL-235-ERR | (2026-12-07, VO17 E219/E223) Erratum E-CP34-1: CL-235 "with no energy bias" WITHDRAWN — the E214 potential favoured the lighter vacuum during the quench (relative bias 0.99 at onset, ∝ e^{−Δt/τ}). Selection itself survives with exact degeneracy (0.865 ± 0.009). Erratum E-CP34-3: E215 "terminal/sterile" holds only within the chosen landscape; absorption per-trajectory; global production eternal (γ = 3H₁); universal sterility not established | numerical + analytic | E219, E222, E223 |
| CL-230-QUAL | (2026-12-07, VO17 principal §5) Erratum E-CP34-2: "every 4-D law has q ≥ 4" restricted to recalled neutral non-rotating massless greybody emission; charged/rotating holes, superradiance, backreaction open; divergent blueshift ≠ destruction before a finite-duration bounce | qualification | principal §5 |
| CL-229-UPG | (2026-12-07, VO17 E220) qOS ordering r_b < r₋ ≤ 4^{1/3} r_b PROVED (principal-derived, verified); Kretschmann monotone, K(r_b) = 2560π²ρ_c² | proof | E220 |
| CL-238 | (2026-12-07, VO17 E221) Near-Nariai: T∞√δ → π/√3 (principal table reproduced after post hoc fix); band proper width → π/(√3H); comoving proper time ~ ln(1/δ)/√3 | analytic + numerical | E221 |
| CL-239 | (2026-12-07, VO17 E223/E224/E225) 1+1 environmental selection between degenerate inequivalent vacua is radiation-driven: radiation-damped runs freeze (0.469); static-wall force toward the heavier vacuum from both sides; direct acceleration matches scattering impulse within 5 %. Established mechanism (Romańczukiewicz 2017, principal-reported, unread); no gravity, no 3+1 | numerical (1+1) | E223, E224, E225 |
| CL-240 | (2026-12-07, VO17 E226/E227) QGC cross-checks: QGC44 integrals = E209 G_w; QGC35 M_min = M_ext; degree-only graphity annealing gives a single ring in 53/100 (E226b F kept) | reproduction | E226, E227 |
| CL-241 | (2026-12-07, VO17 E228) Matrix 79 rows 7/22/24/6/3/3/14; potentially original 9; one withdrawal (E-CP34-1); QGC lineage imported separately | audit | E228 |
| CL-239-ERR | (2026-12-07, VO18 E232) Erratum E-CP35-2: "selection is radiation-driven" WITHDRAWN as a sufficient explanation — bulk radiation removed with walls undamped (calibrated 5e-4) still selects the lighter vacuum (0.471 → 0.771, coarsening 67.8 → 15.9 kinks); CP34 DAMP freeze was arrested coarsening; radiation accelerates (0.865); mechanism open (H35-1b, OQ-145) | numerical (1+1) | E232 |
| CL-238-ERR | (2026-12-07, VO18 E231) Erratum E-CP35-1: C34 near-Nariai text — F(r_N + x) = −δ − 3H²x² (r_N a maximum); null range ∫dr/(−F); ∫dr/√(−F) is comoving proper time; W = proper length of the null range on r = r_N (not an invariant duration). Numbers unchanged. Erratum E-CP35-3: E222 γ > 0 concerns expected volume; extinction q ≈ p^20 > 0 | analytic + numerical | E231 |
| CL-242 | (2026-12-07, VO18 E229) F_L/k_L + F_R/k_R = k_L − k_R for any R; classical 1D equilibrium ΔP/T = (m_H − m_L)/2 = free-energy difference (wall-structure independent); E224 0.0697 = −1.0 % quadrature error on 0.0704 (principal-derived, verified) | proof + numerical | E229 |
| CL-243 | (2026-12-07, VO18 E230) Free-field thermal ΔP in d = 1, 2, 3; 3D ΔP = Δm²T²/24 − Δm³T/(12π) + log term (textbook); Boltzmann-suppressed at T ≪ m; one-loop vacuum difference scheme dependent (crossover T ≈ 0.6 at μ = 1); equal classical vacuum energy ≠ equal free energy | numerical + recalled | E230 |
| CL-244 | (2026-12-07, VO18 E233/E234) 2D Langevin baths: walls drift toward the heavier vacuum at u ≈ ΔP/(γσ) (post hoc 0.81–1.10); light domains grow iff R > R_c = σ/ΔP (44.6), heavy domains shrink; classical 2D ΔP cutoff dependent; H35-2 falsified above R_c | numerical (2+1 lattice) | E233, E234 |
| CL-245 | (2026-12-07, VO18 E235–E237) Gravity negligible at R_c unless m ≳ √λ M_P; radiation era R/R_c ∝ 1/a, R_c/d_H constant, differential expansion 0.008 e-folds; selection leaves a wall network (domain-wall problem, recalled) — no Einstein–scalar simulation | analytic + data | E235–E237 |
| CL-246 | (2026-12-07, VO18 E238–E240) QGC CP10-A reproduced: switch formula = enumeration (N ≤ 20), N = 40 0.69865/0.70057; finite-J (N = 6) corrections O(J²), quantum enhancement perturbative; projected boson model: geometry follows the fixed-graph hopping minimum, depends on particle number and statistics; conservation verified | reproduction | E238–E240 |
| CL-247 | (2026-12-07, VO18 E241/E242) Seven mechanisms, none L3/L4 established; selection = ordinary domains (L2); matrix 89 rows 10/24/27/6/3/3/16; potentially original 9; two withdrawals | audit | E241, E242 |
| CL-248 | (2026-12-08, CP36 E243) Hard-core bosons on C_N: E = −2 sin(πm/N)/sin(π/N) exact (147 + 65 fermion Hamiltonians ≤ 2.3e-14; textbook, recalled); fixed m = 2 ΔE = 4(1 − cos π/N); half filling N = 4k optimum all-squares (PRS23 table reproduced); −E(l,m) ≤ l/√2 for every cycle and every m ⇒ E ≥ −N/√2 on every 2-regular simple graph for EVERY particle number, equality iff half-filled squares (potentially original extension, unverified); fermions prefer C3¹/C6³ | proof + exact DP | E243 |
| CL-249 | (2026-12-08, CP36 E244) QGC11 component reward reconstructed (package not received): N = 6, labeled multiplicity 60:10, Boltzmann on ground energies, β = 9.997, ε_c = −0.2429 reproduce all six PRS23 numbers within 1e-4; 14.29 % = 10/70 counting measure; full-trace weighting gives 25 % | reconstruction | E244 |
| CL-250 | (2026-12-08, CP36 E245) Projected boson model at half filling, finite K: exact S_N orbit reduction (= full 245 490-dim at N = 8); squares dominate only above t*/K = 55, 114, 163 (N = 8, 12, 16); at fixed coupling large systems stay connected (switch energy ~N², matter advantage ~0.07N); E245b F kept; fermions N = 8 avoid squares | exact numerics | E245 |
| CL-251 | (2026-12-08, CP36 E246/E247) Residual 1D selection after bulk-radiation removal requires wall-localised excitations: REKINK (ideal boosted walls every 2.0, calibration −1.2 %) gives Δf_L = −0.019 vs SINK +0.300 at unchanged coarsening; wobbling walls recoil toward the heavier vacuum (12/12; momentum balance 1 %; larger k/ω on the light side); E246a F kept; first REKINK design failed calibration (kept) | numerical (1+1) | E246, E247 |
| CL-252 | (2026-12-08, CP36 E248/E249) R_c = (d − 1)σ/ΔV (radial saddle < 0.03 %; 96³ lattice grows/shrinks); 3D thermal drift 0.904 of ΔP_lat,3D/(γσ); 3D thermal R_c = 73.0. Erratum E-CP36-1 (PRS23 σ/ΔP is 2D). Thin-wall Israel junction (Minkowski in / SdS out): R_* = 2σ/(ε + 6πGσ²), constraint ≤ 1.8e-12; 1 % at 8πGσ²/ε ≈ 0.013 (vacuum-energy stand-in) | analytic + numerical | E248, E249 |
| CL-253 | (2026-12-08, CP36 E250) Matrix 101 rows 13/27/32/7/3/3/16; potentially original 10 (+E243d); no withdrawals; E-CP36-2 qualifies CL-239-ERR (mechanism located) | audit | E250 |
