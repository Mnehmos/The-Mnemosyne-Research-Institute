# DNUM Experiment Registry

Every CLAUDE-DNUM experiment has a unique ID, a script, a seed record, and an output file. IDs are permanent;
superseded runs are kept and marked. Paths are relative to `research/DNUM/`.

| ID | Title | Script | Seeds | Output | Status |
|---|---|---|---|---|---|
| E01-A | Exact Kerr geometry (ISCO, clocks, horizons, photon orbits, reservoir) | `CLAUDE/EXPERIMENTS/E01_vacuum_transport.py` | — | `DATA/E01_vacuum_transport.json` | complete |
| E01-B | Schwarzschild analytic escape-cone controls (deterministic) | same | — | same | complete; |Δ| ≤ 2.4×10⁻⁶ (grid 5×10⁻⁶) |
| E01-C | Kerr ISCO isotropic / inward-Lambert escape and power fractions, convergence 2¹⁶–2²² | same | 101, 202, 303 | same | complete |
| E01-D | Root classifier vs direct Mino-time DOP853 integration | same | 404 | same | complete; 2000/2000 agree |
| E01-E v1 | Polar cap via Nelder–Mead | same | 505 | same (`E01-E`) | **superseded (failed: local maximum), see F01** |
| E01-E v2 | Polar cap: dense vectorized (r_t, λ) supremum + sampled bound | `CLAUDE/EXPERIMENTS/E01E_polar_cap_robust.py` | 9 | `DATA/E01E_polar_cap_robust.json` | complete |
| E01-F | Asymptotic inclinations of escaping inward rays (direct integration to r = 10⁴) | `E01_vacuum_transport.py` | 606 | `DATA/E01_vacuum_transport.json` | complete; 2830/2830 resolved |
| E01-G | Certified 14°/22° aperture: 2.1M launches + radial-potential margin + widening scan | same | 707, 140–400 | same | complete |
| E01-H | Best inscribed capture cap ψ_max(r), best planar Π_cap, infinity-connected split | same | Fibonacci grid (deterministic) | same | complete (0.41° grid) |
| E01-T | Optically thin single-scattering transport: static ZAMO / rain, cold / Maxwell–Jüttner | `CLAUDE/EXPERIMENTS/E01T_scattering_transport.py` | 11, 12 (×1000003 chunk offsets) | `DATA/E01T_scattering_transport.json` | complete |
| E02-AB | Kerr shadow area (analytic and Monte Carlo) and capture étendue G_∞(a) | `CLAUDE/EXPERIMENTS/E02_etendue_thermo.py` | 0 | `DATA/E02_etendue_thermo.json` | complete (MC box bug fixed, F02-3) |
| E02-C | Throughput ceilings and critical masses (NEON assumptions vs Liouville bound) | same | — | same | complete |
| E02-D | Heat-pump optimality scan vs exact criterion | same | — | same | complete |
| E02-E | Arithmetic audit (historical + NEON) | same | — | same | complete |
| E02-F | Thermal synchrotron absorption vs Thomson for 300 K waste photons | `CLAUDE/EXPERIMENTS/E02F_synchrotron_absorption.py` | — | `DATA/E02F_synchrotron_absorption.json` | complete (order of magnitude) |
| E03-A | Maxwell-ring linear stability, N = 6–200 | `CLAUDE/EXPERIMENTS/E03_ring_stability.py` | — | `DATA/E03_ring_stability.json` | complete |
| E03-B | Nonlinear N-body ring integrations (40 orbits) | same | 0 | same | complete |
| E06-A | NEON two-node 0.5 AU fault model: execution, steady state, guard scan | `CLAUDE/EXPERIMENTS/E06_thermal_audit.py` | — | `DATA/E06_thermal_audit.json` | complete |
| E06-B | CP02 1 MW sizing arithmetic | same | — | same | complete |
| V-NEON-01 | NEON-CP01 §8 suite executed verbatim | `CLAUDE/VALIDATION/neon_cp01_suite_verbatim.py` | — | `CLAUDE/VALIDATION/neon_cp01_suite_run.log` | complete |
| T-01 | Regression tests (12) | `TESTS/test_core.py` | fixed | pytest | 12/12 pass |

## Not yet executed (planned; see OPEN_QUESTIONS.md)
| ID | Title | Blocker |
|---|---|---|
| E01-T2 | Multiple scattering / ṁ₀ ≳ 10⁻² regime; SSA + re-emission channel | Needs a full MC transport; single-scatter is exact only to O(τ) |
| E01-T3 | Magnetized/MAD inflow with outflowing (v^r > 0) episodes | Needs a prescribed GRMHD-like velocity field (NEON spec requested) |
| E03-C | 1PN / 3D cusp dynamics and Peters-driven ring evolution | Not started |
| E04 | Matched-workload architecture comparison | Requires the CP02/CP03 lifecycle grid, which is not in the archive (only summary tables) |
| E05 | EHT visibility injection | Public data access not attempted in this session; the CP03 bundle is not in the archive |

## Environment
Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1, Matplotlib 3.11.2, Linux x86-64, 4 cores. Wall times are recorded in each JSON.

## Checkpoint 02 experiments (2026-12-04)
| ID | Title | Script | Seeds | Output | Status |
|---|---|---|---|---|---|
| U-01 | Dimensional / unit audit (pint) | `CLAUDE/IMPLEMENTATIONS/dnum/units_audit.py` | — | `DATA/E07_units_audit.json` | complete |
| T-02 | Unit regression tests (10) | `TESTS/test_units.py` | — | pytest | 22/22 total pass |
| E08 | Global throughput: Schwarzschild shells, Class II integrals, static support, Tolman optimum, Kerr ISCO class split, captured-direction sky | `CLAUDE/EXPERIMENTS/E08_global_throughput.py` | deterministic (Fibonacci sky, 4×10⁵) | `DATA/E08_global_throughput.json`, `.log` | complete |
| E10 | Spatially resolved containment kernel, heterogeneous transport, escaping spectra | `CLAUDE/EXPERIMENTS/E10_containment_kernel.py` | 11, 12; spectra rng 2026 | `DATA/E10_containment_kernel.json`, `.log` | complete |
| E11 | Event-aware thermal qualification with energy closure | `CLAUDE/EXPERIMENTS/E11_thermal_qualification.py` | deterministic | `DATA/E11_thermal_qualification.json`, `.log` | complete |

## Checkpoint 03 experiments (2026-12-05)
| ID | Title | Script | Seeds | Output | Status |
|---|---|---|---|---|---|
| E12 | Exact static Schwarzschild bounds; finite-structure realizations | `CLAUDE/EXPERIMENTS/E12_exact_static_bounds.py` | MC seed 5 | `DATA/E12_exact_static_bounds.json`, `.log` | complete |
| E13 | Kerr constants, helical identity, coupled modes, H09 ledger, Class I ceiling | `CLAUDE/EXPERIMENTS/E13_kerr_coupled_modes.py` | deterministic | `DATA/E13_kerr_coupled_modes.json`, `.log` | complete |
| E14 | Double-Doppler single-scattering Monte Carlo | `CLAUDE/EXPERIMENTS/E14_double_doppler.py` | 1 | `DATA/E14_double_doppler.json`, `.log` | complete |
| E15 | Ballast lifecycle: enthalpy, plunge, leak, ablation, de-orbit | `CLAUDE/EXPERIMENTS/E15_ballast_lifecycle.py` | deterministic | `DATA/E15_ballast_lifecycle.json`, `.log` | complete |
| E16 | Recovery-law robustness grid; benchtop similarity | `CLAUDE/EXPERIMENTS/E16_recovery_control.py` | 0–2 | `DATA/E16_recovery_control.json`, `.log` | complete |

## Checkpoint 04 experiments (2026-12-05)
| ID | Title | Script | Seeds | Output | Status |
|---|---|---|---|---|---|
| E17 | Kerr orbiting radiator radius sweep; stability; recoil vs drag vs GW | `CLAUDE/EXPERIMENTS/E17_kerr_orbit_sweep.py` | deterministic | `DATA/E17_kerr_orbit_sweep.json`, `.log` | complete |
| E18 | Compton (Θₑ, γ) degeneracy; equal-mean shape test | `CLAUDE/EXPERIMENTS/E18_compton_degeneracy.py` | 3, 9 | `DATA/E18_compton_degeneracy.json`, `.log` | complete |
| E18b | MC seed spread at the ISCO cell | `CLAUDE/EXPERIMENTS/E18b_mc_uncertainty.py` | 1–8 | `DATA/E18b_mc_uncertainty.json`, `.log` | complete |
| E19 | Ballast entropy capacity, re-cooling exergy, supply | `CLAUDE/EXPERIMENTS/E19_ballast_exergy.py` | — | `DATA/E19_ballast_exergy.json`, `.log` | complete |
| E20 | Controllers under compound faults; bench LN₂ budget | `CLAUDE/EXPERIMENTS/E20_robust_control.py` | 0–2 | `DATA/E20_robust_control.json`, `.log` | complete |
| E21 | H12/H13 break-even closed forms | `CLAUDE/EXPERIMENTS/E21_comparative_advantage.py` | — | `DATA/E21_comparative_advantage.json`, `.log` | complete |
| E22 | Kerr kinematic families K1 (prograde), K2 (retrograde equatorial), K3 (ZAMO-boosted): max g on captured rays; per-area rates on proper and distant clocks; spin dependence of the Class I ceiling | `CLAUDE/EXPERIMENTS/E22_kerr_kinematic_families.py` | 22 | `DATA/E22_kerr_kinematic_families.json`, `.log` | complete (inclined K2 not run) |
| E23 | Tail-On escape: two-component law fit, electron-direction selection, linear polarization through exact boosts | `CLAUDE/EXPERIMENTS/E23_tail_on_polarization.py` | 23, 5, 100–103 | `DATA/E23_tail_on_polarization.json`, `.log` | complete (flat space, single scattering) |
| E24 | OQ-03 accounting check; synthesis explorers; H17 break-even; H19 anchoring; H20 cascade bound; H21 leverage toy | `CLAUDE/EXPERIMENTS/E24_h17_h21_bounds.py` | — | `DATA/E24_h17_h21_bounds.json`, `.log` | complete (closed forms) |
| E25 | Bench v2.0 (pump feedforward, 2/3 K margins) vs MPC with matched models at 22 and 45 kW/K; robust-gate conductance | `CLAUDE/EXPERIMENTS/E25_benchtop_v2.py` | 0–2 | `DATA/E25_benchtop_v2.json`, `.log` | complete |
| E26 | P01 Theorem 2 independent check (50-digit algebra, brute-force (λ, q) capture scan), DEC Class II numbers, transition figure | `CLAUDE/EXPERIMENTS/E26_p01_review_checks.py` | — | `DATA/E26_p01_review_checks.json`, `FIGURES/CLAUDE-DNUM-CP06_P01_transition.png` | complete |
| E26b | Strict captured g > 1 counterexample just below a* | `CLAUDE/EXPERIMENTS/E26b_counterexample_refine.py` | — | `DATA/E26b_counterexample_refine.json` | complete |
| E26c | NEON CP06 closed forms: delay law, near-extremal scalings, ratios | `CLAUDE/EXPERIMENTS/E26c_neon_cp06_checks.py` | — | `DATA/E26c_neon_cp06_checks.json` | complete |
| E27 | Research-audit kill screens: Landauer–Tolman invariance, clock dilation vs spin, Hawking feeding, ring inspiral, rotational stock | `CLAUDE/EXPERIMENTS/E27_audit_triage_bounds.py` | — | `DATA/E27_audit_triage_bounds.json` | complete (closed forms) |
| E28 | Audit of the CLAUDE-CP06 synthesis; H31 sink-rate vs stock scaling; black-sky gain vs background; H33 beaming apertures | `CLAUDE/EXPERIMENTS/E28_synthesis_cp06_checks.py` | — | `DATA/E28_synthesis_cp06_checks.json` | complete (closed forms) |
| E29 | Environmental radiative contrast: static GR sky (shadow + blueshift), spectral environment catalogue with selective radiators, H31 as rates, H36 transport asymmetry | `CLAUDE/EXPERIMENTS/E29_environmental_contrast.py` | — | `DATA/E29_environmental_contrast.json`, `FIGURES/CLAUDE-DNUM-CP07_environment.png` | complete (environment inputs are order-of-magnitude assumptions) |
| E30 | Energy acquisition per unit mass: fusion, Novikov–Thorne accretion, Penrose, rotational stocks, NS spin, Eddington, Salpeter | `CLAUDE/EXPERIMENTS/E30_energy_acquisition.py` | — | `DATA/E30_energy_acquisition.json` | complete (closed forms + labelled literature inputs) |
| E31 | RCE screens: route costs to clock ratio D, throughput vs suspension, channel scaling, feedback-control simulation, slow-clock preservation | `CLAUDE/EXPERIMENTS/E31_rce_clock_domains.py` | 14 | `DATA/E31_rce_clock_domains.json` | complete (Schwarzschild channel; Kerr only via E27 ISCO) |
| E32 | Synthetic / micro black holes in three roles: clock domain, processor, energy converter; Schwinger-limited positioning | `CLAUDE/EXPERIMENTS/E32_synthetic_bh_feasibility.py` | — | `DATA/E32_synthetic_bh_feasibility.json`, `FIGURES/CLAUDE-DNUM-CP08_microBH.png` | complete (photon-only Hawking) |
| E33 | Fermi population model with concealment ceiling; Monte-Carlo sensitivity; information content of silence | `CLAUDE/EXPERIMENTS/E33_fermi_concealment.py` | 1414 | `DATA/E33_fermi_concealment.json` | complete (population parameters are assumptions) |
| E34 | Orbiting vs static radiators (aberration, Doppler); nested-network delivery and encounters | `CLAUDE/EXPERIMENTS/E34_orbiting_radiators_nested.py` | — | `DATA/E34_orbiting_radiators_nested.json` | complete (Schwarzschild; lit inputs labelled) |
| E35 | Verification of NEON D14 CP01–CP02: Kerr ISCO γ asymptote, disk capture with Novikov–Thorne flux (escaping efficiency), structural bounds, compact-star lapse, entropy ratio, delay stabilisability, LISA station-keeping phase, disjointness | `CLAUDE/EXPERIMENTS/E35_neon_d14_checks.py` | — | `DATA/E35_neon_d14_checks.json` | complete (40k Lambertian rays per radius; flux integral matches 1 − E_ISCO to 1e-5) |
| E36 | Active-client relativistic computing: time-scaling equivalence, client classes, matched costs, instruments, bound-unstable Kerr dilation | `CLAUDE/EXPERIMENTS/E36_active_client.py` | — | `DATA/E36_active_client.json` | complete (Schwarzschild r_mb and Lyapunov checks pass) |
| E37 | Multilevel clock networks around Kerr a = 0.998: tier placement, latency, autonomy, reliability, allocation | `CLAUDE/EXPERIMENTS/E37_multitier_clocks.py` | — | `DATA/E37_multitier_clocks.json` | complete (radial light times, aligned azimuths) |
| E38 | Passive vs hostile environments: capture vs camouflage ceilings, survival window, spectral identifiability | `CLAUDE/EXPERIMENTS/E38_concealment_environments.py` | — | `DATA/E38_concealment_environments.json` | complete (environment inputs assumed) |
| E39 | Energy ledger: binding/escaping/collected/useful, spin-up, rotational reservoir, delivery, H24 break-even | `CLAUDE/EXPERIMENTS/E39_energy_ledger.py` | — | `DATA/E39_energy_ledger.json` | complete (Bardeen check passes) |
| E40 | Kerr orbiting/ZAMO/static radiators with time-reversed sky; Schwarzschild returning radiation | `CLAUDE/EXPERIMENTS/E40_kerr_radiators_returning.py` | — | `DATA/E40_kerr_radiators_returning.json` | complete (E34 check 0.1466 vs 0.146) |
| E41 | GW technosignature mechanisms, natural dephasing, detection and attribution thresholds | `CLAUDE/EXPERIMENTS/E41_gw_technosignatures.py` | — | `DATA/E41_gw_technosignatures.json` | complete (Newtonian; environment inputs assumed) |
| E42 | Hardware boundaries: gravitational cavity, tidal/Hawking limits, causal TOV, photon-ring delay lines, SR rings | `CLAUDE/EXPERIMENTS/E42_hardware_boundaries.py` | — | `DATA/E42_hardware_boundaries.json` | complete (junction and Schwarzschild λT checks pass) |
| E43 | Multidimensional Fermi model: posterior, KL, first-order sensitivity, 7 prior sets | `CLAUDE/EXPERIMENTS/E43_fermi_multidim.py` | 1 | `DATA/E43_fermi_multidim.json` | complete (model-dependent) |
| E44 | Parent–child cosmology: EC bounce density, OS junction inheritance, spin and curvature constraints | `CLAUDE/EXPERIMENTS/E44_parent_child_cosmology.py` | — | `DATA/E44_parent_child_cosmology.json` | complete (analytic; lit bounds labelled) |
| E45 | Multichannel identifiability (spectrum, polarisation, variability, core) across 5 hosts, injection–recovery | `CLAUDE/EXPERIMENTS/E45_multichannel_identifiability.py` | 11 | `DATA/E45_multichannel_identifiability.json` | complete (Asimov; model families assumed) |
| E46 | Cavity dynamics and stability: linear EOS, collisionless shell, layered shells, construction, failure | `CLAUDE/EXPERIMENTS/E46_cavity_stability.py` | 3 | `DATA/E46_cavity_stability.json` | complete (V = V' = 0 checks; FD convergence) |
| E47 | Closed-loop station keeping on bound-unstable Kerr orbits; Sgr A* lifecycle | `CLAUDE/EXPERIMENTS/E47_orbit_control.py` | 0 | `DATA/E47_orbit_control.json` | complete (Schwarzschild λ check to 1e-7) |
| E48 | Photon ring wave optics: Leaver QNMs, eikonal link, plasma, capacity, baselines | `CLAUDE/EXPERIMENTS/E48_photon_ring_wave_optics.py` | — | `DATA/E48_photon_ring_wave_optics.json` | complete (l = 2 QNM reproduced to 1e-5) |
| E49 | Radiative energy/angular-momentum/area ledger; integrated architectures at matched output | `CLAUDE/EXPERIMENTS/E49_ledger_and_architectures.py` | 5 | `DATA/E49_ledger_and_architectures.json` | complete (identity err ≤ 5e-3; first law per photon) |
| E50 | Fermi model with selection functions, far-IR and cold waste heat; discrimination matrix | `CLAUDE/EXPERIMENTS/E50_fermi_selection_farIR.py` | 1, 2 | `DATA/E50_fermi_selection_farIR.json` | complete (model-dependent) |
| E51 | Cosmology alternatives: curvature inheritance, rotation obstruction, production, predictions | `CLAUDE/EXPERIMENTS/E51_cosmology_alternatives.py` | — | `DATA/E51_cosmology_alternatives.json` | complete (analytic; identity checked) |
| T-CP11 | Regression tests for CP10/CP11 central claims (21 new) | `TESTS/test_cp10_cp11_regressions.py` | — | — | 37/37 pass |
| E52 | Layered thin-shell cavities: finite mass ratios, Birkhoff decoupling, collective radial stability, stack, mass cost | `CLAUDE/EXPERIMENTS/E52_layered_cavity_stability.py` | 1 | `DATA/E52_layered_cavity_stability.json` | complete (q = 0 reproduces CP11 to 6e-9) |
| E53 | Integrated infrastructure coupled ledger (pint units audit) | `CLAUDE/EXPERIMENTS/E53_integrated_infrastructure.py` | 2 | `DATA/E53_integrated_infrastructure.json` | complete (E49-B erratum) |
| E54 | Cold waste heat: radiation floors, area/mass, optimal T, real survey limits, β attribution | `CLAUDE/EXPERIMENTS/E54_cold_waste_heat.py` | 4 | `DATA/E54_cold_waste_heat.json` | complete (model-dependent) |
| E55 | Nonlinear Kerr orbit control (8-D geodesic + thrust), recovery, outage, noise cost, lifecycle D_max | `CLAUDE/EXPERIMENTS/E55_nonlinear_orbit_control.py` | 5 | `DATA/E55_nonlinear_orbit_control.json` | complete (Schwarzschild ω_θ = Ω check to 1e-4) |
| E56 | Gravitational information processing: comb filter, delay/loss vs fibre & cavity, lens gain | `CLAUDE/EXPERIMENTS/E56_gravitational_information_processing.py` | 6 | `DATA/E56_gravitational_information_processing.json` | complete |
| E57 | Extraction cycle: Penrose with fate checks, reservoir, heat-sink identity, route table | `CLAUDE/EXPERIMENTS/E57_extraction_cycle.py` | 7 | `DATA/E57_extraction_cycle.json` | complete (→ 0.207) |
| E58 | Anisotropic EC collapse: shear vs torsion, Raychaudhuri toy, physical thresholds | `CLAUDE/EXPERIMENTS/E58_anisotropic_ec_collapse.py` | 8 | `DATA/E58_anisotropic_ec_collapse.json` | complete (bounce threshold reproduced) |
| T-CP12 | Regression tests for E52–E58 (16 new) | `TESTS/test_cp12_regressions.py` | 11 | — | 53/53 pass |
| E59 | Cavity mass–redshift scaling theorem; q → 1 limits; E52 vs bound; continuum and isotropic comparison | `CLAUDE/EXPERIMENTS/E59_cavity_scaling_law.py` | — | `DATA/E59_cavity_scaling_law.json` | complete (bound saturated by constant C) |
| E60 | Non-radial Newtonian membrane stability: fluid, shear, bending, solid shells; nested coupling | `CLAUDE/EXPERIMENTS/E60_nonradial_shell_stability.py` | — | `DATA/E60_nonradial_shell_stability.json` | complete (ℓ=0, ℓ=1 validations pass) |
| E61 | Energy ledger reconciliation: binding vs escaping audit, heat penalty, étendue cap | `CLAUDE/EXPERIMENTS/E61_energy_ledger_reconciliation.py` | — | `DATA/E61_energy_ledger_reconciliation.json` | complete (errata CL-87, CL-79) |
| E62 | Specialised gravitational networks: reservoir binding, sink capacity, hot sky, power links | `CLAUDE/EXPERIMENTS/E62_specialised_networks.py` | — | `DATA/E62_specialised_networks.json` | complete |
| E63 | Thermal blind spots by survey set, plane factor, σ_β, area cost | `CLAUDE/EXPERIMENTS/E63_thermal_blind_spots.py` | — | `DATA/E63_thermal_blind_spots.json` | complete (synthetic sources) |
| E64 | Lens communication: SGL gain, matched mass, corona, pointing, BH inter-node | `CLAUDE/EXPERIMENTS/E64_lens_communication.py` | — | `DATA/E64_lens_communication.json` | complete |
| E65 | Orbit domains, placement cost, disturbances, matched budgets | `CLAUDE/EXPERIMENTS/E65_orbit_domains_placement.py` | — | `DATA/E65_orbit_domains_placement.json` | complete |
| E66 | Spin → shear (Newtonian spheroid), damping requirements, particle production, mechanisms | `CLAUDE/EXPERIMENTS/E66_shear_suppression.py` | — | `DATA/E66_shear_suppression.json` | complete (Σ ∝ a*⁴) |
| T-CP13 | Regression tests for E59–E66 (17 new) | `TESTS/test_cp13_regressions.py` | — | — | 70/70 pass |
| E67 | Sharp mass–redshift bound (weak field, surface layers, finite density) and radial-pressure extension; DEC optimisation | `CLAUDE/EXPERIMENTS/E67_mass_redshift_generalised.py` | 67 | `DATA/E67_mass_redshift_generalised.json` | complete (coarse-grid optimisation discarded) |
| E68 | Idrissov eq. 33 vs E52; relativistic p/σ; local membrane dispersion; elastic requirements | `CLAUDE/EXPERIMENTS/E68_idrissov_and_relativistic_membranes.py` | — | `DATA/E68_idrissov_and_relativistic_membranes.json` | complete |
| E69 | Capture normalisation 27π/108π/112π; recomputed caps | `CLAUDE/EXPERIMENTS/E69_capture_normalisation.py` | 69 | `DATA/E69_capture_normalisation.json` | complete (erratum CL-100) |
| E70 | Industrial networks: ledgers A–D, sink hubs, spin replenishment, redundancy | `CLAUDE/EXPERIMENTS/E70_industrial_networks.py` | — | `DATA/E70_industrial_networks.json` | complete |
| E71 | Thermal economics: refrigeration theorem, stealth optimum, Pareto fronts | `CLAUDE/EXPERIMENTS/E71_thermal_economics.py` | — | `DATA/E71_thermal_economics.json` | complete (synthetic) |
| E72 | Lens alignment audit, other lenses, multi-target crossover | `CLAUDE/EXPERIMENTS/E72_lens_alignment_audit.py` | — | `DATA/E72_lens_alignment_audit.json` | complete |
| E73 | Bounce mechanisms vs Bianchi-I shear | `CLAUDE/EXPERIMENTS/E73_bounce_mechanisms.py` | — | `DATA/E73_bounce_mechanisms.json` | complete |
| T-CP14 | Regression tests for E67–E73 (25 new) | `TESTS/test_cp14_regressions.py` | — | — | 95/95 pass |
| E74 | DEC mass–redshift: radial-tension counterexample (Einstein-tensor verified), stationary classification, p_r ≥ 0 bound tests, periodic optimisation | `CLAUDE/EXPERIMENTS/E74_dec_mass_redshift.py` | 74 | `DATA/E74_dec_mass_redshift.json` | complete (OQ-70 split) |
| E75 | Spin-equilibrium audit: synthesis formula, E70 diagnosis, η(a), closed finite cycles, first law/area | `CLAUDE/EXPERIMENTS/E75_spin_equilibrium_audit.py` | — | `DATA/E75_spin_equilibrium_audit.json` | complete (erratum CL-110-ERR) |
| E76 | Thermal-capture historical audit; full-band (NIR/optical) observability | `CLAUDE/EXPERIMENTS/E76_thermal_audit_and_full_band.py` | — | `DATA/E76_thermal_audit_and_full_band.json` | complete (recalled limits) |
| E77 | Computation thermodynamics: hardware laws, refrigeration, redshift consistency | `CLAUDE/EXPERIMENTS/E77_computation_thermodynamics.py` | — | `DATA/E77_computation_thermodynamics.json` | complete (illustrative) |
| E78 | Heat transport modes vs local radiators | `CLAUDE/EXPERIMENTS/E78_heat_transport_modes.py` | — | `DATA/E78_heat_transport_modes.json` | complete |
| E79 | Exact finite-distance Schwarzschild lensing, wave optics, delays, plasma | `CLAUDE/EXPERIMENTS/E79_lens_link_propagation.py` | — | `DATA/E79_lens_link_propagation.json` | complete (static) |
| E80 | Homogeneous shear inheritance through a bounce | `CLAUDE/EXPERIMENTS/E80_shear_inheritance.py` | — | `DATA/E80_shear_inheritance.json` | complete |
| T-CP15 | Regression tests for E74–E80 (18 new) | `TESTS/test_cp15_regressions.py` | — | — | 113/113 pass |
| E81 | Verification of Principal Research Checkpoint 01: envelope identities, signal time, E74 proper mass, extent-free inequality, industry numbers | `CLAUDE/EXPERIMENTS/E81_principal_PR01_verification.py` | — | `DATA/E81_principal_PR01_verification.json` | complete |
| T-CP16 | Regression tests for E81 (6 new) | `TESTS/test_cp16_regressions.py` | — | — | 119/119 pass |
| E82 | Verification of Principal Research Checkpoint 02: exact redshift identity, thin shells, proper-mass and W bounds, CL-127 search, cavity access, corrections | `CLAUDE/EXPERIMENTS/E82_principal_PR02_verification.py` | — | `DATA/E82_principal_PR02_verification.json` | complete |
| T-CP17 | Regression tests for E82 (7 new) | `TESTS/test_cp17_regressions.py` | — | — | 126/126 pass |
| E83 | CL-127 proof: structure equations, pointwise obstruction, steady states, calibration scan and symbolic certificate, fast/tension layers, HJB (failed), random and thin-shell checks | `CLAUDE/EXPERIMENTS/E83_CL127_proof_attempt.py` | — | `DATA/E83_CL127_proof_attempt.json` | complete (theorem) |
| E84 | Matched-throughput gravitational computing audit (energy, entropy, ambient, capture aperture) | `CLAUDE/EXPERIMENTS/E84_matched_throughput_audit.py` | — | `DATA/E84_matched_throughput_audit.json` | complete |
| E85 | Integrated multi-node industrial network optimizer (7-objective Pareto) | `CLAUDE/EXPERIMENTS/E85_industrial_network_optimizer.py` | — | `DATA/E85_industrial_network_optimizer.json` | complete |
| T-CP18 | Regression tests for E83–E85 (7 new, incl. independent certificate rederivation) | `TESTS/test_cp18_regressions.py` | — | — | 133/133 pass |
| E86 | CL-127 standalone verification: Einstein tensor, certificate polynomials (interval arithmetic), closed-form b, embedded thin layers, causal sharp family | `CLAUDE/EXPERIMENTS/E86_CL127_standalone_verification.py` | — | `DATA/E86_CL127_standalone_verification.json` | complete |
| E87 | Cavity-radius constant: weak-field LP, full-GR DE search with admissibility re-check, failed collocation record | `CLAUDE/EXPERIMENTS/E87_cavity_radius_coefficient.py` | — | `DATA/E87_cavity_radius_coefficient.json` | complete (κ open) |
| E88 | Resource–access inequality, finite volumes, density/strength bounds, stiff-family radial stability | `CLAUDE/EXPERIMENTS/E88_access_volume_strength_stability.py` | — | `DATA/E88_access_volume_strength_stability.json` | complete |
| E89 | Industrial optimizer audit (20 000-draw Monte Carlo, ADAF, natural vs acquired, lifecycle, sensitivities, E85 latency erratum) | `CLAUDE/EXPERIMENTS/E89_industrial_optimizer_audit.py` | — | `DATA/E89_industrial_optimizer_audit.json` | complete |
| E90 | Industrial observability: physical capture, SED attribution vs continuous natural classes, detectability | `CLAUDE/EXPERIMENTS/E90_industrial_observability_attribution.py` | — | `DATA/E90_industrial_observability_attribution.json` | complete (synthetic) |
| E91 | Relativistic computing beyond equilibrium baths | `CLAUDE/EXPERIMENTS/E91_relativistic_computing_nonequilibrium.py` | — | `DATA/E91_relativistic_computing_nonequilibrium.json` | complete |
| E92 | Perturbation transfer through an effective LQC bounce | `CLAUDE/EXPERIMENTS/E92_bounce_perturbation_transfer.py` | — | `DATA/E92_bounce_perturbation_transfer.json` | complete |
| T-CP19 | Regression tests for E86–E92 (13 new) | `TESTS/test_cp19_regressions.py` | — | — | 146/146 pass |
| E93 | Israel-junction derivation of the CL-127 surface-layer jump; classification of proof ingredients | `CLAUDE/EXPERIMENTS/E93_israel_junction_certificate.py` | — | `DATA/E93_israel_junction_certificate.json` | complete |
| E94 | κ_DEC from single shells and shell towers | `CLAUDE/EXPERIMENTS/E94_kappa_shell_towers.py` | — | `DATA/E94_kappa_shell_towers.json` | complete |
| E95 | Stability-restricted classes: stiff-family zero modes and Sturm count, causal thin-shell stability, Einstein-cluster orbits | `CLAUDE/EXPERIMENTS/E95_stability_restricted_classes.py` | — | `DATA/E95_stability_restricted_classes.json` | complete |
| E96 | Strength-limited structures: PR05.2, wall layer, general inequality, natural comparison, family transit | `CLAUDE/EXPERIMENTS/E96_strength_limited_structures.py` | — | `DATA/E96_strength_limited_structures.json` | complete |
| E97 | Replacement-adjusted lifecycle optimizer (per-draw totals, copula, Weibull, repair, recycling energy) | `CLAUDE/EXPERIMENTS/E97_replacement_adjusted_lifecycle.py` | — | `DATA/E97_replacement_adjusted_lifecycle.json` | complete |
| E98 | Continuous host mass 1–1e11 M☉: enclosure sink bound, ray-traced capture, engineering, observability | `CLAUDE/EXPERIMENTS/E98_host_mass_entropy_sinks.py` | — | `DATA/E98_host_mass_entropy_sinks.json` | complete |
| E99 | Computing: E91 scope audit, horizon-terminated channels, leakage and depth limits | `CLAUDE/EXPERIMENTS/E99_horizon_channels_computing.py` | — | `DATA/E99_horizon_channels_computing.json` | complete |
| E100 | Transfer operators (det T = 1) and identifiability across five bounce models | `CLAUDE/EXPERIMENTS/E100_transfer_operators_identifiability.py` | — | `DATA/E100_transfer_operators_identifiability.json` | complete |
| E101 | Parent–child geometry: NEC criterion, FMM matching, Hayward inner horizon, inheritance count | `CLAUDE/EXPERIMENTS/E101_parent_child_geometry.py` | — | `DATA/E101_parent_child_geometry.json` | complete |
| T-CP20 | Regression tests for E93–E101 (10 new) | `TESTS/test_cp20_regressions.py` | — | — | see CP20 |
| E102 | Entropy-sink reconciliation: PR06 widgets, Class I/II, Tolman vs local T, static DEC enclosures, Kerr, étendue, environment, attainable fraction | `CLAUDE/EXPERIMENTS/E102_entropy_sink_reconciliation.py` | — | `DATA/E102_entropy_sink_reconciliation.json` | complete |
| E103 | Horizon computing: erasure bound, area efficiency, optimal T*, matched lifecycle Monte Carlo | `CLAUDE/EXPERIMENTS/E103_horizon_computing_lifecycle.py` | — | `DATA/E103_horizon_computing_lifecycle.json` | complete |
| E104 | κ_DEC = 4/(5 ln 5) conjecture: single-shell proof + hybrid shell–envelope–shell counterexample search | `CLAUDE/EXPERIMENTS/E104_kappa_conjecture_hybrid.py` | — | `DATA/E104_kappa_conjecture_hybrid.json` | complete |
| E105 | Collisionless thin shells: test-particle vs collective radial stability | `CLAUDE/EXPERIMENTS/E105_collective_vs_test_particle.py` | — | `DATA/E105_collective_vs_test_particle.json` | complete |
| E106 | Specialised industrial networks with separate ledgers | `CLAUDE/EXPERIMENTS/E106_specialized_networks.py` | — | `DATA/E106_specialized_networks.json` | complete |
| E107 | Host evolution and closure (M, J, area, entropy) | `CLAUDE/EXPERIMENTS/E107_host_evolution_closure.py` | — | `DATA/E107_host_evolution_closure.json` | complete |
| E108 | Dark infrastructure attribution | `CLAUDE/EXPERIMENTS/E108_dark_infrastructure_attribution.py` | — | `DATA/E108_dark_infrastructure_attribution.json` | complete |
| E109 | Inheritance inverse problem: exact asymptotic matching, Fisher identifiability | `CLAUDE/EXPERIMENTS/E109_inheritance_inverse_problem.py` | — | `DATA/E109_inheritance_inverse_problem.json` | complete |
| E110 | Correction of inheritance statement; degenerate inner horizons | `CLAUDE/EXPERIMENTS/E110_degenerate_inner_horizons.py` | — | `DATA/E110_degenerate_inner_horizons.json` | complete |
| E111 | P02 calibration coefficients and analytic sharpness construction | `CLAUDE/EXPERIMENTS/E111_P02_calibration_and_sharpness.py` | — | `DATA/E111_P02_calibration_and_sharpness.json` | complete |
| T-CP21 | Regression tests for E102–E111 (9 new) | `TESTS/test_cp21_regressions.py` | — | — | see CP21 |
| E112 | κ_DEC for vacuum-separated DEC shell towers: proof checks, random towers, guarded optimisation, failed unguarded method | `CLAUDE/EXPERIMENTS/E112_kappa_shell_towers.py` | — | `DATA/E112_kappa_shell_towers.json` | complete |
| E107 v2 | Host closure re-run integrating offsets (round-off erratum CL-160-ERR); v1 kept as `DATA/E107_host_evolution_closure_v1_roundoff.json` | `CLAUDE/EXPERIMENTS/E107_host_evolution_closure.py` | — | `DATA/E107_host_evolution_closure.json` | complete |
| E112b | Independent admissibility re-check of E104 run-2 candidates (own decoding, LSODA/DOP853, 4x grid DEC, both shells) | `CLAUDE/EXPERIMENTS/E112b_verify_E104_candidates.py` | — | `DATA/E112b_verify_E104_candidates.json` | complete |
| E117 | Self-powered starved hosts: BZ flux, MAD inflow, external flux confinement, spin, inflow radiation (rejection criteria R1–R4) | `CLAUDE/EXPERIMENTS/E117_starved_bz_hosts.py` | — | `DATA/E117_starved_bz_hosts.json` | complete |
| T-CP22 | Regression tests for E107 v2, E112b, E117, E104 tension, κ certificate | `TESTS/test_cp22_regressions.py` | — | — | 5 pass; suite 172 |
| E104 run 3 | Hybrid search with Filippov tension rule, eval budget, per-job saves | `CLAUDE/EXPERIMENTS/E104_kappa_conjecture_hybrid.py` | — | `DATA/E104_partial_run3.jsonl`, `DATA/E104_kappa_conjecture_hybrid.json` | complete: 4 verified counterexamples (free, pressure) |
| E112c | Einstein-tensor (metric-level) re-check of E104 counterexamples + strict-interior certificate | `CLAUDE/EXPERIMENTS/E112c_einstein_tensor_check.py` | — | `DATA/E112c_einstein_tensor_check.json` | complete: confirmed |
| E112d | Independent verification of principal's closed-form constant-compactness counterexample (sympy, Einstein tensor, interval arithmetic) | `CLAUDE/EXPERIMENTS/E112d_closed_form_counterexample.py` | — | `DATA/E112d_closed_form_counterexample.json` | complete: VERIFIED |
| E112e/f | Optimisation of constant-compactness family, 1–3 layers, with interval certificates | `CLAUDE/EXPERIMENTS/E112ef_constant_compactness_layers.py` | — | `DATA/E112ef_constant_compactness_layers.json` | complete: n = 3 improves |
| E112e-sat | Exact saturated one-layer optimum (40 digits, Hessian) | `CLAUDE/EXPERIMENTS/E112e_saturated_limit.py` | — | `DATA/E112e_saturated_limit.json` | complete |
| E112f-ext | Seeds 4–11 for n = 3, 4 layers (convergence check) | `CLAUDE/EXPERIMENTS/E112f_extended_seeds.py` | — | `DATA/E112f_extended_seeds.json` | complete: multimodal, not converged |
| E113b | Profile-gradient sound-speed (barotropic causality) diagnostic of counterexamples | `CLAUDE/EXPERIMENTS/E113b_profile_causality.py` | — | `DATA/E113b_profile_causality.json` | first pass: flagged |
| T-CP23 | Regression tests E112d/e/f, E113b | `TESTS/test_cp23_regressions.py` | — | — | 5 pass; suite 177 |
| E119 p1 | Backreaction (sub-Hubble energy ratio) and anisotropy growth of the E109 bounce transfer; amplification-vs-isotropy map | `CLAUDE/EXPERIMENTS/E119_bounce_backreaction.py` | — | `DATA/E119_bounce_backreaction.json` | complete (part 1) |
| E120 p1 | Effective (EC/LQC-type) bounce of an OS dust star: roots + quadrature, ODE cross-check, conversion test, criteria C1–C4 | `CLAUDE/EXPERIMENTS/E120_effective_bounce_collapse.py` | — | `DATA/E120_effective_bounce_collapse.json` | complete (part 1): rejected |
| T-CP24 | Regression tests E119, E120 | `TESTS/test_cp24_regressions.py` | — | — | 4 pass; suite 181 |
| E127 | Analytic period of the effective interior (beta-function closed form, ε scan, w dependence) | `CLAUDE/EXPERIMENTS/E127_analytic_periodicity.py` | — | `DATA/E127_analytic_periodicity.json` | complete |
| E128 | Shell-free junction, horizons, causal structure of the periodic interior | `CLAUDE/EXPERIMENTS/E128_global_matching.py` | — | `DATA/E128_global_matching.json` | complete (static effective exterior); E128b mass inflation unfinished |
| E129 / E134a | Bounce-to-bounce map, sign rule, Λ threshold | `CLAUDE/EXPERIMENTS/E129_cycle_map.py` | — | `DATA/E129_cycle_map.json` | complete; E134b unfinished |
| E133 p1 | Matter → ekpyrotic contraction: shear, test/tensor spectrum | `CLAUDE/EXPERIMENTS/E133_multistage_contraction.py` | — | `DATA/E133_multistage_contraction.json` | part 1 complete; ζ/entropy unfinished |
| E130, E131, E132, E135 | Floquet operators, thermodynamics, accretion, cross-cycle anisotropy | — | — | — | registered, not run (E131 sign argument only) |
| E136 | Phase diagram (computed regimes only) | `REPORTS/CLAUDE-DNUM-CP25.md` §6 | — | — | table only |
| T-CP25 | Regression tests E127–E129, E133 | `TESTS/test_cp25_regressions.py` | — | — | 4 pass; suite 185 |
| E127b | Exact dual series for the bounce-corrected period; principal's C; conventions | `CLAUDE/EXPERIMENTS/E127b_period_series.py` | — | `DATA/E127b_period_series.json` | complete |
| E128b | Inner-horizon response: generalised DTR / Ori model, RN control, variants A/B | `CLAUDE/EXPERIMENTS/E128b_inner_horizon.py` | — | `DATA/E128b_inner_horizon.json` | complete (toy κ); dynamical exterior unfinished |
| E130 | Floquet monodromy, test scalar on S³, four ε | `CLAUDE/EXPERIMENTS/E130_floquet.py` | — | `DATA/E130_floquet.json` | single-cycle scan complete; tensors / physical ε unfinished |
| E137 (+E134c) | Survival number with pre-registered thresholds; cubic threshold check | `CLAUDE/EXPERIMENTS/E137_survival_number.py` | — | `DATA/E137_survival_number.json` | complete: N_survive = 0 |
| E138 | Cosmogenesis transition number | — | — | — | undefined (no derived mechanism) |
| E131, E133 p2, E134b, E135 | (carried from VO08A) | — | — | — | not run; reassessed in C26-7 |
| T-CP26 | Regression tests E127b, E128b, E137, E130 | `TESTS/test_cp26_regressions.py` | — | — | 4 pass |
| E139–E143 | (IDs skipped by PRS13; never used) | — | — | — | n/a |
| E144 | Mellin–Barnes proof checks for the period series (M1–M6) | `CLAUDE/EXPERIMENTS/E144_mellin_proof.py` | — | `DATA/E144_mellin_proof.json` | complete; proof `MATH/period_series_mellin_proof.md` |
| E145 | qOS contradiction: regular DTR integration through overtaking, both sides, RN/A/B | `CLAUDE/EXPERIMENTS/E145_qos_contradiction.py` | — | `DATA/E145_qos_contradiction.json` | complete: all variants inflate (E-CP27-1) |
| E146 | Dynamical effective exterior: Einstein tensor, effective flux sign at r₋, horizon velocity | `CLAUDE/EXPERIMENTS/E146_dynamical_exterior.py` | — | `DATA/E146_dynamical_exterior.json` | complete |
| E147–E149 | Compact trapped regions: ray focusing, budget B, 2-D Polyakov estimate (ordinary vs inner-extremal) | `CLAUDE/EXPERIMENTS/E147_149_transient_regions.py` | — | `DATA/E147_149_transient_regions.json` | toy complete; literature reproduction INCOMPLETE |
| E150 / E151 | Thin-wall false vacuum in the effective exterior; timescale table | `CLAUDE/EXPERIMENTS/E150_151_ignition_timescales.py` | — | `DATA/E150_151_ignition_timescales.json` | complete (classical); quantum nucleation not run |
| E152 | NEON coordination | — | — | — | blocked: NEON engine results not in repository |
| T-CP27 | Regression tests E144–E151 | `TESTS/test_cp27_regressions.py` | — | — | 5 pass |
| E153 | Endpoint correction: excess, tail constants, principal's table, paired sum | `CLAUDE/EXPERIMENTS/E153_endpoint_correction.py` | — | `DATA/E153_endpoint_correction.json` | complete; E153d failed as registered (post-hoc Richardson passes) |
| E154 | Dimensionally consistent semiclassical budget; clocks and onset audit | `CLAUDE/EXPERIMENTS/E154_dimensional_budget.py` | — | `DATA/E154_dimensional_budget.json` | complete |
| E155 | Degenerate focusing p = 1, 3, 5, 7: κ_eff, budget V^(1/p), perturbations, ramps | `CLAUDE/EXPERIMENTS/E155_degenerate_focusing.py` | — | `DATA/E155_degenerate_focusing.json` | complete (toy) |
| E156 | Horizon-avoiding cosmogenesis: effective homogeneous collapse, M_crit, regular-centre lemma | `CLAUDE/EXPERIMENTS/E156_horizon_avoiding.py` | — | `DATA/E156_horizon_avoiding.json` | complete; E156a failed as registered (post-hoc event max passes) |
| E157 | NEON CI18 reproduction; boundary pressure, Misner–Sharp, trapping, junctions | `CLAUDE/EXPERIMENTS/E157_ci18_junction.py` | — | `DATA/E157_ci18_junction.json` | complete (homogeneous + thin shell); E157b, E157f failed as registered; finite-thickness layer unfinished |
| E158 | Walls beyond the conservative thin wall (any surface EOS); Lemma W | `CLAUDE/EXPERIMENTS/E158_dynamical_walls.py` | — | `DATA/E158_dynamical_walls.json` | complete (thin); E158b failed as registered; thick walls unfinished |
| E159 / E160 | Semiclassical control window; nucleation feasibility and missing theory | `CLAUDE/EXPERIMENTS/E159_160_backreaction_nucleation.py` | — | `DATA/E159_160_backreaction_nucleation.json` | complete as scoped; no tunnelling calculation possible |
| T-CP28 | Regression tests E153–E160 | `TESTS/test_cp28_regressions.py` | — | — | 7 pass |
| E161 | Compactness/density audit; generalised M_crit; Planck convention | `CLAUDE/EXPERIMENTS/E161_compactness_audit.py` | — | `DATA/E161_compactness_audit.json` | complete; E161c failed as registered |
| E162 | Defocusing budget; Lemma E; required negative-energy power | `CLAUDE/EXPERIMENTS/E162_defocusing_budget.py` | — | `DATA/E162_defocusing_budget.json` | complete |
| E163 / E164 | Finite-thickness boundary IVP; Misner–Sharp monotonicity, Corollary T | `CLAUDE/EXPERIMENTS/E163_164_thick_boundary.py` | — | `DATA/E163_164_thick_boundary.json` | complete (initial data only); E163c failed, E163d vacuous |
| E165 | Compactness triggers (H49) | `CLAUDE/EXPERIMENTS/E165_compactness_triggers.py` | — | `DATA/E165_compactness_triggers.json` | complete; E165a failed (sign) |
| E166 | Dynamical horizon classification; computed causal diagram | `CLAUDE/EXPERIMENTS/E166_dynamical_horizons.py` | — | `DATA/E166_dynamical_horizons.json` | complete (m(v) prescribed) |
| E167 | Phase-transition engine (symmetron + EC) | `CLAUDE/EXPERIMENTS/E167_phase_transition_engine.py` | — | `DATA/E167_phase_transition_engine.json` | complete (homogeneous); E167a/c/d failed as registered |
| E168 | Thick-wall literature (PRD 85 103527) | `CLAUDE/EXPERIMENTS/E168_170_literature_topology_map.py` | — | `DATA/E168_170_literature_topology_map.json` | BLOCKED (unread) |
| E169 / E170 | Topological/causal theorem map; integrated viability map | `CLAUDE/EXPERIMENTS/E168_170_literature_topology_map.py` | — | `DATA/E168_170_literature_topology_map.json` | complete (recalled theorems flagged) |
| T-CP29 | Regression tests E161–E170 | `TESTS/test_cp29_regressions.py` | — | — | 8 pass |
| E171 | Corrected causal-front criterion (χ_b/∫dt/a) | `CLAUDE/EXPERIMENTS/E171_causal_front_correction.py` | — | `DATA/E171_causal_front_correction.json` | complete; CP29 claim withdrawn |
| E172 | Distributed local transitions (1+1 Minkowski) | `CLAUDE/EXPERIMENTS/E172_distributed_transitions.py` | — | `DATA/E172_distributed_transitions.json` | complete (post-hoc); E172b/c failed as registered; E172d not run |
| E173 | Well-posedness gate for inhomogeneous collapse-to-ignition | `CLAUDE/EXPERIMENTS/E173_wellposedness_gate.py` | — | `DATA/E173_wellposedness_gate.json` | gate complete; evolution STOPPED (model ill-posed) |
| E174 | Defocusing budget audit (window, M/2, Lemma E′) | `CLAUDE/EXPERIMENTS/E174_defocusing_audit.py` | — | `DATA/E174_defocusing_audit.json` | complete; E174c failed as registered |
| E175 / E176 | Cosmological parents (Lemma W_c, LTB-in-EdS); causal inheritance | `CLAUDE/EXPERIMENTS/E175_176_cosmological_parent.py` | — | `DATA/E175_176_cosmological_parent.json` | complete; E175b vacuous, post-hoc 1 failed |
| E177 | Phantom constraint recheck; thick-wall literature | `CLAUDE/EXPERIMENTS/E177_phantom_recheck.py` | — | `DATA/E177_phantom_recheck.json` | complete (Ulvestad–Albrecht unread) |
| E178–E180 | X29 audit → X30; semiclassical set-up; originality matrix | `CLAUDE/EXPERIMENTS/E178_180_audits.py` | — | `DATA/E178_180_audits.json` | complete |
| T-CP30 | Regression tests E171–E180 | `TESTS/test_cp30_regressions.py` | — | — | 8 pass |
| E181 | Proposition H+ enthalpy barrier | `CLAUDE/EXPERIMENTS/E181_enthalpy_barrier.py` | — | `DATA/E181_enthalpy_barrier.json` | complete |
| E182 / E183 | Einstein–Cartan–Dirac structure, 1+1 spinor toy; Fermi-bounce control | `CLAUDE/EXPERIMENTS/E182_183_einstein_cartan_dirac.py` | — | `DATA/E182_183_einstein_cartan_dirac.json` | complete (toy); sources unread |
| E184 | Full-history causal inheritance | `CLAUDE/EXPERIMENTS/E184_full_history_inheritance.py` | — | `DATA/E184_full_history_inheritance.json` | complete; E184d failed as registered |
| E185 | SdS-parent shell trajectories | `CLAUDE/EXPERIMENTS/E185_parent_shell_dynamics.py` | — | `DATA/E185_parent_shell_dynamics.json` | complete; E185e (+ post-hoc 1) failed |
| E186 / E187 | Synthetic BH mass atlas; minimum viable mass | `CLAUDE/EXPERIMENTS/E186_187_mass_atlas.py` | — | `DATA/E186_187_mass_atlas.json` | complete (conditional); E186b failed as registered |
| E188 | Vacuum transitions, domain walls, bubble control, E172d | `CLAUDE/EXPERIMENTS/E188_vacuum_transitions.py` | — | `DATA/E188_vacuum_transitions.json` | complete; E188c/d registered runs invalid (F kept); post-hoc capped runs T |
| E189 / E190 | Civilization longevity; succession controls | `CLAUDE/EXPERIMENTS/E189_190_civilization_succession.py` | — | `DATA/E189_190_civilization_succession.json` | complete |
| E191 | Unruh state and budget audit | `CLAUDE/EXPERIMENTS/E191_unruh_state_audit.py` | — | `DATA/E191_unruh_state_audit.json` | complete |
| E192 | Publication qualification, P02 re-verification, matrix | `CLAUDE/EXPERIMENTS/E192_publication_qualification.py` | — | `DATA/E192_publication_qualification.json` | complete |
| T-CP31 | Regression tests E181–E192 | `TESTS/test_cp31_regressions.py` | — | — | 8 pass |
| E193–E196 | E187 audit; exact extremality; exact survival atlas; near-extremal evaporation | `CLAUDE/EXPERIMENTS/E193_196_exact_extremality.py` | — | `DATA/E193_196_exact_extremality.json` | complete (E193d, E195b, E195c F kept) |
| E197 | Spinor amplification through a bounce | `CLAUDE/EXPERIMENTS/E197_spinor_amplification.py` | — | `DATA/E197_spinor_amplification.json` | complete (E197b F kept) |
| E198 | Geometry-driven bounces (LQC, f(R)) | `CLAUDE/EXPERIMENTS/E198_geometric_bounces.py` | — | `DATA/E198_geometric_bounces.json` | complete (E198d F kept) |
| E199 | Gravitating vacuum transitions (1+1) + post hoc | `CLAUDE/EXPERIMENTS/E199_gravitating_vacuum_transitions.py`, `E199_posthoc.py` | — | `DATA/E199_gravitating_vacuum_transitions.json` | complete (E199a, d, e F kept; P2 F) |
| E200 | Causal inheritance classes | `CLAUDE/EXPERIMENTS/E200_causal_inheritance.py` | — | `DATA/E200_causal_inheritance.json` | complete (E200c F kept) |
| E201–E203 | Hawking classification; distributed holes; survival accounting | `CLAUDE/EXPERIMENTS/E201_203_hawking_civilizations.py` | — | `DATA/E201_203_hawking_civilizations.json` | complete |
| E204 | Publication qualification | `CLAUDE/EXPERIMENTS/E204_publication_qualification.py` | — | `DATA/E204_publication_qualification.json` | complete |
| T-CP32 | Regression tests E193–E204 | `TESTS/test_cp32_regressions.py` | — | — | 8 pass; full suite 233 pass |
| E205 | Heuristic mass-window refinement (principal's windows) | `CLAUDE/EXPERIMENTS/E205_mass_window_refinement.py` | — | `DATA/E205_mass_window_refinement.json` | complete (E205b F kept) |
| E206 | qOS vs Hayward exterior | `CLAUDE/EXPERIMENTS/E206_qos_vs_hayward.py` | — | `DATA/E206_qos_vs_hayward.json` | complete |
| E207 | Evaporation q-law asymptotics + post hocs | `CLAUDE/EXPERIMENTS/E207_evaporation_asymptotics.py`, `E207_posthoc.py`, `E207_posthoc_P3.py` | — | `DATA/E207_evaporation_asymptotics.json` | complete (E207a, c F kept) |
| E208 | Spinor bounce survival + post hoc | `CLAUDE/EXPERIMENTS/E208_spinor_bounce_survival.py`, `E208_posthoc.py` | — | `DATA/E208_spinor_bounce_survival.json` | complete |
| E209 | LQC perturbation schemes (DA / DM / HY) | `CLAUDE/EXPERIMENTS/E209_lqc_perturbation_schemes.py` | — | `DATA/E209_lqc_perturbation_schemes.json` | complete |
| E210 | Class D causal structure + post hoc | `CLAUDE/EXPERIMENTS/E210_class_D_causal.py`, `E210_posthoc.py` | — | `DATA/E210_class_D_causal.json` | complete (E210c F kept) |
| E211 | Cosmogenesis taxonomy | `CLAUDE/EXPERIMENTS/E211_cosmogenesis_taxonomy.py` | — | `DATA/E211_cosmogenesis_taxonomy.json` | complete |
| E212 | Origin–reproduction asymmetry (CDL) + post hoc | `CLAUDE/EXPERIMENTS/E212_origin_reproduction_asymmetry.py`, `E212_posthoc.py` | — | `DATA/E212_origin_reproduction_asymmetry.json` | complete (E212a, b F kept) |
| E213 | Two-field environments + post hoc | `CLAUDE/EXPERIMENTS/E213_two_field_environments.py`, `E213_posthoc.py` | — | `DATA/E213_two_field_environments.json` | complete (E213c F kept) |
| E214 | Vacuum ecology (KZ exponent, inequivalent vacua) + post hoc | `CLAUDE/EXPERIMENTS/E214_vacuum_ecology.py`, `E214_posthoc.py` | — | `DATA/E214_vacuum_ecology.json`, `DATA/E214_posthoc.json` | complete (E214c F, posthoc P1 F kept; E214a pass defective) |
| E215 | Cosmological fertility | `CLAUDE/EXPERIMENTS/E215_cosmological_fertility.py` | — | `DATA/E215_cosmological_fertility.json` | complete |
| E216 | Emergent-geometry controls + post hoc | `CLAUDE/EXPERIMENTS/E216_emergent_geometry_controls.py`, `E216_posthoc.py` | — | `DATA/E216_emergent_geometry_controls.json` | complete (E216b, c F kept) |
| E217 | Observational identifiability + post hoc | `CLAUDE/EXPERIMENTS/E217_origin_identifiability.py`, `E217_posthoc.py` | — | `DATA/E217_origin_identifiability.json`, `DATA/E217_posthoc.json` | complete (E217b, c F kept) |
| E218 | Publication qualification | `CLAUDE/EXPERIMENTS/E218_publication_qualification.py` | — | `DATA/E218_publication_qualification.json` | complete |
| T-CP33 | Regression tests E205–E218 | `TESTS/test_cp33_regressions.py` | — | — | 12 pass; full suite 245 pass |
| E219–E222 | Principal audits (bias, qOS ordering, near-Nariai, production) + E221 post hoc | `CLAUDE/EXPERIMENTS/E219_222_principal_audits.py`, `E221_posthoc.py` | — | `DATA/E219_222_principal_audits.json` | complete (E221a F kept; post hoc P1 T) |
| E223 | Degenerate selection (ORIG/DEG/LATE/DAMP/SYM) + post hoc pair SE | `CLAUDE/EXPERIMENTS/E223_degenerate_selection.py`, `E223_posthoc.py` | — | `DATA/E223_degenerate_selection.json` | complete |
| E224 | Static-wall radiation scattering | `CLAUDE/EXPERIMENTS/E224_wall_scattering.py` | — | `DATA/E224_wall_scattering.json` | complete (nan_run and INVALID step_run kept) |
| E225 | Direct wall acceleration | `CLAUDE/EXPERIMENTS/E225_wall_acceleration.py` | — | `DATA/E225_wall_acceleration.json` | complete (INVALID first run kept) |
| E226–E227 | QGC cross-checks | `CLAUDE/EXPERIMENTS/E226_227_qgc_crosschecks.py` | — | `DATA/E226_227_qgc_crosschecks.json` | complete (E226b F kept) |
| E228 | Publication qualification | `CLAUDE/EXPERIMENTS/E228_publication_qualification.py` | — | `DATA/E228_publication_qualification.json` | complete |
| T-CP34 | Regression tests E219–E228 | `TESTS/test_cp34_regressions.py` | — | — | 8 pass; full suite 253 pass |
| E229–E231 | Exact thermal pressure; quantum thermal pressure; CP34 errata + post hoc | `CLAUDE/EXPERIMENTS/E229_231_thermal_and_errata.py`, `E229_231_posthoc.py` | — | `DATA/E229_231_thermal_and_errata.json` | complete (E230a, E230b, E231c F kept; post hoc first-run P1 F kept) |
| E232 | Radiation-only removal + narrow-sink post hoc + bound modes | `CLAUDE/EXPERIMENTS/E232_radiation_only_removal.py`, `E232_posthoc.py`, `E232_bound_modes.py` | — | `DATA/E232_radiation_only_removal.json` | complete (E232d, E232e F kept; narrow calibration F) |
| E233–E234 | 2D thermal walls, 2D quench, critical radius + post hoc | `CLAUDE/EXPERIMENTS/E233_234_2d_selection.py`, `E233_posthoc.py` | — | `DATA/E233_234_2d_selection.json` | complete (E233a F kept, design defect) |
| E235–E237, E240 | Gravity / expansion analytic; initial conditions; conservation | `CLAUDE/EXPERIMENTS/E235_237_240_gravity_expansion.py` | — | `DATA/E235_237_240_gravity_expansion.json` | complete (no gravitating simulation) |
| E238–E239 | QGC switch-graph reduction, finite J, projected boson model + post hoc | `CLAUDE/EXPERIMENTS/E238_239_qgc_fragmentation.py`, `E238_239_posthoc.py` | — | `DATA/E238_239_qgc_fragmentation.json` | complete (E238d, E239b F kept) |
| E241–E242 | Cosmogenesis matrix; publication qualification | `CLAUDE/EXPERIMENTS/E241_242_qualification.py` | — | `DATA/E241_242_qualification.json` | complete |
| T-CP35 | Regression tests E229–E242 | `TESTS/test_cp35_regressions.py` | — | — | 9 pass; full suite 262 pass |
| E263–E265 | Switch split count; normalised short-time fragmentation; low-density degeneracy | `CLAUDE/EXPERIMENTS/E263_265_switch_combinatorics.py` | — | `DATA/E263_265_switch_combinatorics.json` | complete (E264c F kept) |
| E266 | QGC17 energy-accounting audit | `CLAUDE/EXPERIMENTS/E266_qgc17_energy_audit.py` | — | `DATA/E266_qgc17_energy_audit.json` | complete |
| E267–E270 | Locality atlas; collective order (BFS); formation vs persistence (+ post hoc e269p); propagation | `CLAUDE/EXPERIMENTS/E267_270_locality.py` | — | `DATA/E267_270_locality*.json`; invalid: `DATA/E267_run1_INVALID_degU.json`, `DATA/E268_run1_partial_killed.log` | complete (E269a F kept) |
| E271–E273 | Large-N symmetric sector; beyond cycles; continuum limit | `CLAUDE/EXPERIMENTS/E271_273_extensive_geometry.py` | — | `DATA/E271_273_extensive_geometry.json` | complete |
| E274 | Wall-mode repair | `CLAUDE/EXPERIMENTS/E274_wall_mode_repair.py` | — | `DATA/E274_wall_mode_repair.json` | complete |
| E275 | Reflection-dominated walls | `CLAUDE/EXPERIMENTS/E275_reflective_walls.py` | — | `DATA/E275_reflective_walls.json`; invalid run 1 kept | complete (E275b F kept) |
| E276 | 2D/3D ecology (+ post hoc radial) | `CLAUDE/EXPERIMENTS/E276_domain_ecology.py` | — | `DATA/E276_domain_ecology.json`, `DATA/E276_posthoc_radial.json` | complete (radiation-shortening F kept) |
| E277–E279 | Nariai limit; causal classification; continuum thermal pressure | `CLAUDE/EXPERIMENTS/E277_279_gravity_thermal.py` | — | `DATA/E277_279_gravity_thermal.json` | complete |
| E280 | Expansion and selection (+ post-hoc window) | `CLAUDE/EXPERIMENTS/E280_expansion_selection.py`, `E280_posthoc_window.py` | — | `DATA/E280_expansion_selection.json`, `DATA/E280_posthoc_window.json` | complete (monotone and conservation F kept) |
| E281–E282 | Collective matrix; publication audit | `CLAUDE/EXPERIMENTS/E281_282_matrix_publication.py` | — | `DATA/E281_282_matrix_publication.json` | complete |
| T-CP38 | Regression tests E263–E282 | `TESTS/test_cp38_regressions.py` | — | — | 17 pass; full suite 298 pass |
| E283 | Torus fragmentation bounds | `CLAUDE/EXPERIMENTS/E283_torus_bounds.py` | — | `DATA/E283_torus_bounds.json` | complete |
| E284 | Quantum/classical dynamical fragmentation | `CLAUDE/EXPERIMENTS/E284_dynamical_fragmentation.py`, `graph_tools_cp39.py` | — | `DATA/E284_dynamical_fragmentation.json`, `DATA/E284_markov.json` | complete |
| E285 | Matter-coupled cycle geometry | `CLAUDE/EXPERIMENTS/E285_matter_geometry.py` | — | `DATA/E285_matter_geometry.json` | complete |
| E286–E287 | Shortcut suppression; relational locality | `CLAUDE/EXPERIMENTS/E286_287_locality.py` | — | `DATA/E286_287_locality.json` | complete |
| E288 | Independent recoil-reversal reproduction (+ post-hoc convention check) | `CLAUDE/EXPERIMENTS/E288_recoil_independent.py`, `E288_posthoc_convention.py` | — | `DATA/E288_recoil_independent.json`, `DATA/E288_posthoc_convention.json` | complete |
| E289 | Radiation-supported shells | `CLAUDE/EXPERIMENTS/E289_radiation_shell.py` | — | `DATA/E289_radiation_shell.json` | complete |
| E290–E291 | Expansion–contraction cycles; energy/entropy | `CLAUDE/EXPERIMENTS/E290_291_cycles.py` | — | `DATA/E290_291_cycles.json` | complete |
| E292 | Trilemma matrix | `CLAUDE/EXPERIMENTS/E292_trilemma.py` | — | `DATA/E292_trilemma.json` | complete |
| T-CP39 | Regression tests E283–E292 | `TESTS/test_cp39_regressions.py` | — | — | 8 pass; full suite 306 pass |
| E293 | Relational formation: exact E_loc = 0 census; parallel tempering; slow anneal; hysteresis | `CLAUDE/EXPERIMENTS/E293_formation_kinetics.py` | — | `DATA/E293_formation.json` | complete |
| E294 | Reversible distance-dependent switching (exact chains, torus, continuum, long, energy) | `CLAUDE/EXPERIMENTS/E294_reversible_distance_kernel.py`, `relational_cp40.py` | — | `DATA/E294_reversible_kernel.json` | complete (run 3 INCOMPLETE kept) |
| E295 | Pinned composite wall | `CLAUDE/EXPERIMENTS/E295_pinned_wall.py` | — | `DATA/E295_pinned_wall.json` | complete |
| E296 | GR radiation-filled shell (TOV + Israel) | `CLAUDE/EXPERIMENTS/E296_gr_radiation_shell.py` | — | `DATA/E296_gr_radiation_shell.json` | complete |
| E297 | Cycles re-registered (exact energy, paired, heat-matched) + dt/2 | `CLAUDE/EXPERIMENTS/E297_cycles_reregistered.py` | — | `DATA/E297_cycles.json`, `DATA/E297_convergence.json` | complete |
| E298 | Exact dynamics beyond the symmetric sector | `CLAUDE/EXPERIMENTS/E298_beyond_symmetric_sector.py` | — | `DATA/E298_beyond_symmetric.json` | complete |
| E299 | Driven work from prescribed cycles | `CLAUDE/EXPERIMENTS/E299_cycle_work_extraction.py` | — | `DATA/E299_cycle_work.json` | complete |
| E300 | Radiative architectures | `CLAUDE/EXPERIMENTS/E300_radiative_architectures.py` | — | `DATA/E300_radiative_architectures.json` | complete |
| E301 | Integrated protection factorial | `CLAUDE/EXPERIMENTS/E301_integrated_protection.py` | — | `DATA/E301_integrated.json` | complete |
| T-CP40 | Regression tests E293–E301 | `TESTS/test_cp40_regressions.py` | — | — | 10 pass; full suite 316 pass |
| E302 | E297 at dt/2 (STATIC, C200_19; 32 paired seeds) | `CLAUDE/EXPERIMENTS/E302_e297_dt_half.py` | — | `DATA/E302_dt_half.json` | complete (H41-9 T) |
| E303 | Accepted-move-matched geometric protection | `CLAUDE/EXPERIMENTS/E303_accepted_move_matched.py` | — | `DATA/E303_accepted_matched.json` | complete (H41-10 F) |
| E304 | (reserved, CP40 proposal) | — | — | — | not attempted |
| E305 | (reserved, CP40 proposal: nonradial shell stability) | — | — | — | not attempted |
| E306 | Self-consistent back-reacting FRW engine (+ post-hoc dust control) | `CLAUDE/EXPERIMENTS/E306_backreacting_frw_engine.py`, `E306_posthoc_dust_control.py` | — | `DATA/E306_backreacting_frw.json`, `DATA/E306_posthoc_dust_control.json` | complete (H41-1 F) |
| E307 | (reserved, CP40 proposal) | — | — | — | not attempted |
| E308 | Mass-quadrupole GW engines | `CLAUDE/EXPERIMENTS/E308_gw_quadrupole_engines.py` | — | `DATA/E308_gw_engines.json` | complete (H41-4 T) |
| E309 | Compact-object extraction | `CLAUDE/EXPERIMENTS/E309_compact_object_extraction.py` | — | `DATA/E309_compact_extraction.json` | complete (H41-5 T) |
| E310 | Near-field gravitational resonator + tidal engine | `CLAUDE/EXPERIMENTS/E310_gravitational_resonator.py` | — | `DATA/E310_resonator.json` (+ run 1 INVALID) | complete (H41-6 F) |
| E311 | Actively controlled radiation shell | `CLAUDE/EXPERIMENTS/E311_controlled_radiation_shell.py` | — | `DATA/E311_controlled_shell.json`, `DATA/E311_traces.npz` | complete (H41-3 T) |
| E312 | Gravitational–EM coupling | `CLAUDE/EXPERIMENTS/E312_gw_em_coupling.py` | — | `DATA/E312_gw_em.json` | complete (H41-7 T) |
| E313 | Applications (flyby 3-body, storage, environments, C9) | `CLAUDE/EXPERIMENTS/E313_applications.py` | — | `DATA/E313_applications.json` | complete (H41-8 T) |
| E314 | Engine architecture atlas | `CLAUDE/EXPERIMENTS/E314_engine_atlas.py` | — | `DATA/E314_engine_atlas.json`, `REPORTS/CLAUDE-DNUM-CP41_engine_atlas.md` | complete (H41-0 stands) |
| E315–E323 | Proposed CP41 campaign (not registered) | — | — | — | proposed |
| T-CP41 | Regression tests CP41 | `TESTS/test_cp41_regressions.py` | — | — | see CP41 manifest |
| E319 | Radiation-shell scaling (incl. E317) + post hoc small amplitude | `CLAUDE/EXPERIMENTS/E319_shell_scaling.py`, `E319_posthoc_small_amplitude.py` | — | `DATA/E319_shell_scaling.json`, `DATA/E319_posthoc_small_amplitude.json` | complete (H42-6 F) |
| E320 | Gravity-assist infrastructure | `CLAUDE/EXPERIMENTS/E320_gravity_assist_infrastructure.py` | — | `DATA/E320_transport.json` (run 1 INVALID log kept) | complete (H42-1 T) |
| E322 | C200_19 neighbourhood | `CLAUDE/EXPERIMENTS/E329_c200_modes.py E322` | — | `DATA/E322_neighbourhood.json` | complete (E322a T) |
| E324 | CP41 audit (post hoc) | `CLAUDE/EXPERIMENTS/E324_cp41_audit.py` | — | `DATA/E324_cp41_audit.json` | complete (H42-A T) |
| E325 | Natural reservoirs | `CLAUDE/EXPERIMENTS/E325_natural_reservoirs.py` | — | `DATA/E325_reservoirs.json` (run 1 INVALID kept) | complete (H42-2 T) |
| E326 | Gravitational optics | `CLAUDE/EXPERIMENTS/E326_gravitational_optics.py` | — | `DATA/E326_optics.json` | complete (H42-3 T) |
| E327 | Collective gravitational response | `CLAUDE/EXPERIMENTS/E327_collective_gw.py` | — | `DATA/E327_collective_gw.json` (run 1 INVALID kept) | complete (H42-4 T) |
| E328 | Atlas v2 | `CLAUDE/EXPERIMENTS/E328_atlas_v2.py` | — | `DATA/E328_atlas_v2.json`, `REPORTS/CLAUDE-DNUM-CP42_atlas_table.md` | complete (H42-0 stands) |
| E329 | Independent replication (+ E329-0 bitcheck, post hoc P100/P400) | `CLAUDE/EXPERIMENTS/E329_c200_modes.py`, `E329_posthoc_P100_P400.py` | E297 | `DATA/E329_*.json` | complete (E329a T) |
| E330 | dt/4 | `CLAUDE/EXPERIMENTS/E329_c200_modes.py E330` | — | `DATA/E330_dt_quarter.json` | complete (E330a T) |
| E331 | Mechanism controls | `CLAUDE/EXPERIMENTS/E329_c200_modes.py E331` | — | `DATA/E331_mechanism_controls.json` | complete (a F, b T, c T) |
| E341 | PRS42 number audit | `CLAUDE/EXPERIMENTS/E341_prs42_audit.py` | E320 data | `DATA/E341_prs42_audit.json` | complete (H43-A T) |
| E342 | Tether Jacobi identity, migration, constant-energy limit (+ post hoc two-sided controller) | `CLAUDE/EXPERIMENTS/E342_tether_jacobi.py E342`, `E342_posthoc_two_sided.py` | — | `DATA/E342_*.json` | complete (a T, b T, c F; H43-1 F) |
| E343 | Io as angular-momentum sink, CR3BP + tether (+ post hoc trapped-orbit and thrust scan) | `CLAUDE/EXPERIMENTS/E342_tether_jacobi.py E343`, `E343_posthoc_trapped.py`, `E343_posthoc_thrust_scan.py` | — | `DATA/E343_*.json` | complete (a T, b T; H43-2 T) |
| E344 | Friction-work bookkeeping (+ post hoc correlations) | `CLAUDE/EXPERIMENTS/E344_friction_work.py E344` | E329 | `DATA/E344_*.json` | complete (E344-0 T, a F, b F) |
| E345 | Timing vs net removal | `CLAUDE/EXPERIMENTS/E344_friction_work.py E345` | E344 | `DATA/E345_timing_control.json` | complete (a F, b F; H43-3 F) |
| T-CP43 | Regression tests CP43 | `TESTS/test_cp43_regressions.py` | — | — | see CP43 manifest |
| E346 | PRS43 number audit | `CLAUDE/EXPERIMENTS/E346_prs43_audit.py` | E343 data | `DATA/E346_prs43_audit.json` | complete (H44-A T) |
| E347 | Co-orbital equilibrium in fuller model (+ post hoc ablation; post hoc current-scheduling scan, run 4 cached by job) | `E347_fuller_dynamics.py`, `E347_posthoc_ablation.py`, `E347_posthoc_control.py job/collect` | E343 | `DATA/E347_*.json`, `DATA/E347_control_jobs/` | complete (a F, b F; H44-1 F). Control runs 1–3 stopped/OOM (kept); jobs 2–4 stopped unfinished |
| E348 | Bare-tether OML generator at Io (+ post hoc boundary) | `E348_bare_tether_oml.py E348`, `E348_posthoc_boundary.py` | — | `DATA/E348_*.json` | complete (a T, b T, c T; H44-2 T) |
| E349 | Moon comparison | `E348_bare_tether_oml.py E349` | E348 | `DATA/E349_moon_comparison.json` | complete (a T, b T; H44-3 T) |
| E350 | Fleet and environment bounds | `E348_bare_tether_oml.py E350` | E348 | `DATA/E350_fleet_bounds.json` | complete (a F, b T, c T; H44-4 F) |
| E351 | Friction phase scan + matched-work control | `E351_phase_scan.py check / arm / collect` | E344, E345 | `DATA/E351_*.json`, `DATA/E351_arms/` | complete (0 T, a T, b T, c T, d F, e T; H44-5 F). Run 1 stopped at 2 h (kept) |
| T-CP44 | Regression tests CP44 | `TESTS/test_cp44_regressions.py` | — | — | see CP44 manifest |
| E315, E316, E318, E321, E323 | CP41 proposals not attempted in CP42 | — | — | — | proposed |
| E332–E340 | CP43 proposals (`CLAUDE/VALIDATION/CP43_plan.md`) | — | — | — | proposed, not registered |
| T-CP42 | Regression tests CP42 | `TESTS/test_cp42_regressions.py` | — | — | see CP42 manifest |
