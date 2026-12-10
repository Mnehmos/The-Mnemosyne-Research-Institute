# CLAUDE-DNUM Checkpoint 40 — Formation Kinetics, Reversible Distance Kernels, the GR Radiation Shell, Driven Work and Integrated Protection

*2026-12-08. Response to Principal Research Synthesis 32 / Verification Order 22. Private; nothing submitted; no novelty claimed.*

*Inputs and gaps:*
- *PRS32 is archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-32.md`. No attachment was received.*
- *Lost inline mathematics, the §8 three-form list, the shell widget, the network figure and the DOI/inspirehep records are listed as MS 82. Nothing was reconstructed.*
- *PRS31, PRS10, PRS14, PRS24, PRS26–28, the CP17 600-run audit and QGC18 are still missing. **No new cross-lineage claim is made.***
- *Falsification criteria were pre-registered and committed (fc7c8f1) before any run. E293–E301 were verified unused.*
- *Literature is labelled *recalled* or *principal-reported*; no source was read in this checkpoint.*
- *Detailed intake: `CLAUDE/COUNTEREXAMPLES/C40_principal_PRS32_intake.md` (C40-n).*

![CP40 geometry](../FIGURES/CLAUDE-DNUM-CP40_geometry.png)

![CP40 environments](../FIGURES/CLAUDE-DNUM-CP40_environments.png)

## KISS synthesis

| Question | Answer (tested models only) |
|---|---|
| Why does the relational model not form a lattice: glass or thermodynamics? | **Thermodynamics, at least in part, and exactly.** The E_loc = 0 states are disjoint unions of square-tiled tori and Klein bottles. The exact census (N ≤ 144) shows a *single* lattice is a minority of zero-energy states at N ≥ 64: P₁(64) = 0.43, P₁(144) = 0.06. So H40-1 (purely kinetic) is **F** regardless of sampling. It is *also* kinetically hindered. Parallel tempering finds the zero-energy torus at N = 30 (2/2) but not at N = 50 or 64 (best E/N 0.12–0.47). Slow anneals at N = 64 end at 0.34–0.53. A heated 8×8 torus holds E = 0 to T = 1.52 and melts by 1.91, but cooling back ends glassy (E/N 0.88–1.09). The registered "kinetic" verdict is still **F**, because tempering reached 0.12 N, under the registered 0.3 N floor. |
| Can a reversible, intrinsic distance kernel protect metric structure? | **It slows collapse without changing the ensemble: by freezing, not by protection.** The symmetric kernel exp(−(ℓ_f + ℓ_r)/2ξ) satisfies detailed balance (residual ≤ 1e-16), so the equilibrium ensemble is unchanged (H40-2 **T**). Metric preservation on the 32×32 torus at ξ = 0.5 comes with only 1–4 accepted moves in 20N proposals. At ξ = 1, ⟨d⟩ is still preserved at 0.92 after 20N, but has fallen to 0.59 after 200N. The relaxation gap shrinks by 10⁻⁷–10⁻³: delay, not prevention. The naive one-way kernel is *driven* and fragments (P_conn 1e-8 at ξ = 0.5). Without a span cap the state space is reducible, so formation is *forbidden* by construction. |
| Does a pinned composite wall give the two-sided recoil? | **No (H40-3 F).** The plateau width only falls logarithmically with the pin (≈ a − 0.40 ln κ); width 12 would need κ ≈ 1e-12. A post-hoc, more strongly pinned wall (κ = 0.1, width 1.56) reverses 9/12 above band but only 3 below. |
| Is a self-consistent GR radiation shell stable? | **Yes, for the idealised membrane (H40-4 T).** Static TOV radiation interiors matched by Israel junctions to Schwarzschild: radially stable equilibria up to 2M/R = 0.51, confirmed by two methods (13 rows). Flat limit to 1e-4. The rigid-box turning point is 2M/R = 0.4926 (consistent with the *recalled* SWZ-line value ≈ 0.49). The membrane obeys WEC and DEC, saturates NEC, violates SEC. Leakage shrinks the shell and lowers compactness, so **no horizon forms** in this family. |
| Do expansion cycles regulate selection beyond heating? | **No, not to the registered standard (H40-5 F).** With an exact discrete energy (≤ 5e-4) and 32 paired seeds, only 1/4 cyclic arms differs from STATIC (C200_19: −0.028 ± 0.008). That arm also differs from its heat-matched control (−0.024 ± 0.008), so in that arm the effect is not pure heating. Caveat: single-run outcomes change by 0.03–0.07 under dt/2, so ensemble robustness to dt is not established. |
| Does the symmetric-sector conclusion survive beyond it? | **Yes (H40-6 T).** Exact Aut(G₀)-invariant dynamics in ring8, cube, ring9 and ring10: short-time slopes equal 2k to 1e-5. Protection is absent in all four (e.g. ring10 P̄_disc = 0.33 vs P_mc = 0.37). |
| Can expansion cycles do work? | **Driven work only (H40-7 T).** With a prescribed metric, the energy balance closes to 1.6e-9; conformal and adiabatic controls give zero. W_load > 0 for every load, peaking near parametric resonance (P ≈ 3). **The source is the prescribed metric: not autonomous energy; back-reaction not modelled.** |
| What do the four radiative architectures need? | Planetary rejection: albedo offset ≈ 5.7e-6 per TW (conventional). Orbital radiators: 9.8 km²/TW at 1000 K, 1210 km²/TW at 300 K (conventional). Black-hole capture: M ≥ 4.5e22 kg just to be colder than the CMB (speculative). Radiation shell: ≤ 4.4 kPa with wall cooling. A gravitating shell needs light-year radii (speculative). See `REPORTS/CLAUDE-DNUM-CP40_engineering_requirements.md`. |
| Do the protections combine? | **No (H40-9 F).** In a 2×2×2 factorial (48 paired runs, N = 64, 4.1e5 proposals), no run formed a lattice. The geometric factor (k_s, ξ = 1) *doubles* the final E_loc/N (1.01–1.11 vs 0.42–0.48) because it cuts acceptance 2–10×: it slows annealing rather than protecting. Cooling and cycling have no significant effect. Every graph stayed connected; spectral dimension 1.47–1.51 and Spearman ρ ≤ 0.2 in every cell, i.e. no metric order emerged. |
| Is there a cosmogenesis architecture? | **No (H40-0 stands).** The only lattice formed in CP40 is at N = 30 by parallel tempering, where formation is thermodynamically easy and the system is tiny. Persistence and metric preservation came only from frozen dynamics (E294, E301). The E296 shell persists as an idealised membrane; it is not formed. No row reaches formation + persistence + locality without imposition. |

## Headline

**1. The relational lattice is thermodynamically outnumbered.** E_loc is additive over components. Its zero-energy states are therefore all disjoint unions of flat square-tiled surfaces (tori from HNF lattice quotients, plus axis-aligned Klein bottles). The census counts them with automorphism weights 1/|Aut|, cross-checked against explicit automorphism counts to 2.8e-16. A single surface is the majority only for N ≲ 60. This is an exact, model-specific statement. It does not depend on sampling, and it settles the thermodynamic half of PRS32's question. Sampling adds the kinetic half. At N = 50 the lattice is the thermodynamic majority (P₁ = 0.67), yet 1.8e6 tempering proposals do not reach it. Strong hysteresis separates a melting torus from a glassy cooled state. Both obstacles act, and they act in different size ranges: kinetics already at N = 50, counting from N ≈ 60. Every low-energy state sampled was a single component; fragmentation into unions was never observed, so the census minority is not what blocks the samplers at these sizes.

**2. Reversible distance suppression is an equilibrium-preserving delay, not a protection.** E294 answers the PRS32 requirement directly. With detailed balance enforced, the stationary distribution is the Boltzmann ensemble for every ξ. The kernel only rescales relaxation times (gap ratios 4e-8 to 0.1). When metric structure survives, accepted moves have stopped. The two alternatives each change the physics:
- the naive (one-way) kernel is a nonequilibrium drive;
- the uncapped span rule makes the state space reducible (ring8: 92 classes; cubic8: 36), so formation is forbidden by construction.

**3. The GR radiation shell exists and is radially stable up to 2M/R ≈ 0.51, as an idealised membrane.** This is the E296 priority answer. Engineering consequences are in the requirements report: no conventional material approaches the needed tensions at gravitating scales.

**4. Cycles and driven work.** Expansion cycles neither regulate selection beyond heating to the registered standard (E297) nor produce energy autonomously (E299). Work flows only from the prescribed metric.

## Results

| ID | Registered test | Verdict | Key numbers |
|---|---|---|---|
| E293a | Exact census of E_loc = 0, P₁(N) | thermodynamic disfavour at 64: **T** | P₁ = 0.668 (50), 0.433 (64), 0.154 (100), 0.063 (144); formula vs explicit max rel 2.8e-16 |
| E293 kinetic | no E = 0 at N ∈ {50, 64}; E_best/N > 0.3; hysteresis | **F** (2 of 3 legs) | no E = 0 at N ∈ {50, 64} ✓; hysteresis ✓ (melt 1.91, cooled 0.88–1.09); E_best/N > 0.3 ✗ (0.12 at N = 50). N = 30: E = 0 found 2/2 |
| H40-1 | kinetic AND P₁(64) ≥ 0.5 | **F** (P₁(64) = 0.43) | |
| E294a | detailed balance of k_s | **T** | residual ≤ 1.2e-16; π_B stationarity ≤ 2.3e-15 |
| E294b | stationary = Boltzmann, irreducible | **T** with span cap N; uncapped reducible | ring8 92 classes, cubic8 36 |
| E294c | metric preserved at ξ = 0.5, uniform fails | **T** | ⟨d⟩ ratio 0.99 (ρ ≥ 0.998) vs uniform 0.35 (ρ ≈ 0); only 1–4 accepted moves |
| E294d | sym width/ω < 0.1 AND uniform > 0.3 | **F** | sym 0.006–0.014; uniform 0.14–0.23 |
| H40-2 | E294a ∧ b ∧ c | **T** | |
| E295a | width 12 ± 0.3 for some κ in range | **F** | width ≈ a − 0.40 ln κ; unconverged κ ≤ 1e-4 |
| E295b–d | post hoc at κ = 0.1 | **F** (post hoc) | 9/12 reversed above; 3 ordinary below |
| H40-3 | | **F** | |
| E296a | flat limit; existence range | **T** | max rel 1.1e-4; σ ∈ [1e-4, 0.0174] |
| E296b | upper-branch roots bracketed | **F** (registered) | rows unbracketed; kept |
| E296c | stable equilibrium with 2M/R ≥ 0.01 | **T** | stable to 0.510 (both methods, 13 rows) |
| E296e | energy conditions | reported | WEC ✓, NEC saturated, SEC ✗, DEC ✓ |
| E296f | Tolman law; first law | **T** | 1.9e-12; first-law residual O(h²) |
| E296g | leakage direction | **T** | dR/dt = −0.2500 ε (pred −1/4); τ = 4/(3ε) |
| E296i | perturbation coefficients | **T** | (l−1)(l+2)/2 = 2, 5, 9 for l = 2, 3, 4, to 1e-8 |
| H40-4 | | **T** | |
| E297a | ≥ 3/4 arms differ from STATIC | **F** | 1/4 (C200_19 z = −3.6) |
| E297b | ≥ 2/4 arms differ from heat-matched, same sign | **T** | C200_19 (z = −2.9), C100_19 (z = +2.3) |
| E297c | energy conservation < 1e-3 every run | **T** | max 5.3e-4; dt/2 ratio 3.9–4.0 |
| H40-5 | a ∧ b | **F** | |
| E298a | orbit basis exact | **T** | detailed balance 0; labelled match |
| E298b | slope = 2k | **T** | |slope − 2k| ≤ 3e-5 |
| E298c | protection anywhere | **F** (as predicted) | ring10 P̄ 0.33 vs P_mc 0.37 |
| H40-6 | | **T** | |
| E299a | balance closes 1e-8 | **T** | 1.6e-9 |
| E299b | conformal and adiabatic controls | **T** | 1e-12; 1.7e-8 at large P |
| E299c | W_load > 0 for γ > 0 | **T** | runaway 7–22 of 120 per arm |
| H40-7 | | **T** (driven) | |
| E300 | checks (p(T), a = 4σ/c, T_H) | **T** | p(300 K) 2.04e-6 Pa (principal 2e-6, 1 s.f.) |
| E301 | integration | **F** | G+T+C 1.07 ± 0.04 vs G-only 1.07, T-only 0.43, C-only 0.42 (paired diffs +0.005, −0.64, −0.64); 0/48 formed |
| H40-9 | | **F** | |

### Distinguishing the five geometry properties (PRS32 requirement)

| Run | Connectivity | Metric preservation (⟨d⟩/⟨d⟩₀, ρ) | Spectral dimension | Information transport (λ₂ ratio) | Structural development |
|---|---|---|---|---|---|
| E294c uniform, 20N | connected | 0.35, ≈ 0 | 4.6–5.3 (small world) | 14 | destroyed (square order 0, E/N 7.9) |
| E294c k_s ξ = 0.5 | connected | 0.99, ≥ 0.998 | 1.9–2.2 | 1.0 | kept by freezing (1–4 moves; order ≥ 0.975) |
| E294c k_s ξ = 1 | connected | 0.92, 0.97–0.98 | 2.0–2.2 | 1.0 | 17–24 moves; order 0.86–0.90 |
| E294c k_s ξ = 2 | connected | 0.40–0.43, 0.22–0.32 | 3.3–3.6 | 4–6 | 280–337 moves; order 0.12–0.20 |
| E294 long ξ = 1, 200N | connected | 0.59, 0.79 | 2.16 | 1.5 | 256 moves; order 0.23 |
| E294e energy + k_s | connected | 1.0 | 1.97 | 1.0 | persists by arrest (0 moves) |
| E293 anneal | connected (4/4 single component) | n/a (random start) | not measured | not measured | E/N 0.34–0.53; 0/4 formed; ⟨d⟩ 3.6–3.8 | | | | | |
| E301 G+T+C cell | connected (1.0) | Spearman 0.11 (no memory of start) | 1.47 | — | E/N 1.07, square order 0.51; 0/6 formed |

These properties separate cleanly. Connectivity survived everywhere in E294, while metric structure was lost under uniform switching. Spectral dimension rose under uniform switching (shortcuts) and stayed ≈ 2 only when moves stopped.

## Comparison with Quantum Graphity and Sorkin–Wald–Zhang

- **Quantum Graphity** (*principal-reported* citation; content *recalled*): see C40 §4. DNUM's E_loc differs in four ways:
  - it is a square-complex energy, not a closed-path count;
  - degree is fixed by the move set;
  - formation now has an exact zero-energy census;
  - E294 enforces detailed balance.

  The thermodynamic minority of the single lattice is a consequence of additivity over components. No recalled QG analogue is claimed. A literature check against the papers themselves is required before external use.
- **Sorkin–Wald–Zhang 1981** (*principal-reported* citation; *recalled* content): self-gravitating radiation, with the entropy extremum reproducing TOV equilibrium. E296's rigid-box turning point (2M/R = 0.4926) is consistent with the recalled ≈ 0.49. No other SWZ result was compared. The membrane family is an extension *with* a tension-carrying wall, so its stable range (to 0.51) is not an SWZ result.

## Errata

- **E-CP40-1** (CP39 KISS): "π-flux … about 1.7× likelier" → **1.6×** (0.3364 / 0.2108 = 1.596). Data and the CP39 results line were right. CP39 files unchanged.
- **E-CP40-2** (principal lineage, PRS30): "Radiation can reverse vacuum selection" → the established result is **single-packet recoil reversal** (E275, E288), not ensemble vacuum selection. No ensemble selection with reflective walls has been run (registered not attempted). Recorded in C40 §2; principal file unchanged.

## Registered failures, invalid runs and deviations kept

- **E294 exact run 3** (direct sparse LU on cubic8 cap-N classes of 19,320 states) stalled on fill-in (> 40 min per row). It was killed and preserved as `DATA/logs/E294_exact_run3_INCOMPLETE_direct_solver_too_slow.log`. Run 4 uses ARPACK on the uniformised chain for classes > 4000 states. Solver probes (logs kept) agree with LOBPCG to ~1e-12. Every row records its solver and linear residual.
- **E294 conditioning caveat.** At ring8, cap N, ξ = 0.5, β = 1, the solved π deviates from Boltzmann by 0.049 (KL 1.5). The analytic π_B has stationarity residual 2.3e-15, so the deviation is solver conditioning (gap 4e-8), not physics. Verdicts use π_B residuals.
- **E294d F** and **E296b F** (registered failures) are kept as F.
- **E295b–d** were run post hoc after E295a failed and are labelled post hoc.
- **E297 dt sensitivity.** Energy converges at second order, but single-run Δf changes by 0.03 (STATIC) and 0.07 (C200_19) between dt and dt/2. The paired ensemble effect (−0.028) is not shown to be dt-robust. A dt/2 ensemble rerun is proposed.
- **E299** efficiencies > 1 are transient drain of stored mode energy, not over-unity. Back-reaction is not modelled (registered).
- **E293 kinetic floor.** The registered floor E_best > 0.3 N was set from CP39 annealing (0/18 runs below it) and is broken by parallel tempering at N = 50 (0.12 N). The other two legs pass. The verdict is kept as **F**; the kinetic hindrance is reported descriptively. The tempering graphs were not saved. The N = 30 zero-energy states are single surfaces in the census by the classification (46 orientable lattice quotients and 3 Klein classes at n = 30), but the specific graphs were not matched.
- **E301** ran concurrently with E297 phase 2, so its wall clock is inflated. Seeds, budget and verdict rules were as registered.

## Hypotheses

| ID | Statement | Verdict |
|---|---|---|
| H40-0 | No tested architecture achieves formation, persistence and locality together | **Stands** |
| H40-1 | Formation fails kinetically, not thermodynamically | **F** (thermodynamically disfavoured at N ≥ 64) |
| H40-2 | Reversible distance switching preserves metric without changing the ensemble | **T** (by slowing; frozen at ξ = 0.5) |
| H40-3 | Pinned composite wall gives two-sided recoil | **F** |
| H40-4 | GR radiation shell has stable static equilibria | **T** (idealised membrane) |
| H40-5 | Cycles regulate selection beyond heating | **F** |
| H40-6 | E284 conclusions hold beyond the symmetric sector | **T** |
| H40-7 | Prescribed cycles deliver net work with closed balance | **T** (driven) |
| H40-8 | — | not registered (PRS32 lists none; C40 §6) |
| H40-9 | Combined protections beat each alone | **F** |

## Proposed subsequent experiments (CP41, for the principal's decision)

1. **E302 — E297 at dt/2 (ensemble).** Rerun STATIC, C200_19 and HM_C200_19 (32 paired seeds) at dt/2. This tests whether the only significant cycle effect survives. Cost ≈ 3 h.
2. **E303 — rate-neutral geometric protection.** Every geometric suppression tried (E294, E301) slows *all* moves. Register a kernel that is distance-suppressed but normalised to keep the total acceptance rate fixed (rejection-free / Gillespie clock), so that geometry and time scale are separated. Test formation and metric preservation together.
3. **E304 — entropic penalty for fragmentation.** E293 shows the single lattice loses on counting. Test the smallest intrinsic term that lifts unions (e.g. a component-count chemical potential, or a global constraint) and state honestly that it is imposed. The question is whether *any* local term can do it; the CP39 additivity theorem says no.
4. **E305 — GR shell beyond the membrane.** Nonradial (l ≥ 2) stability of the E296 equilibria. Then a wall with an equation of state (thin elastic shell) in place of a pure-tension membrane, and whether a slowly leaking shell can ever approach its turning point.
5. **E306 — back-reacting work cycle.** Replace E299's prescribed metric with a minisuperspace Friedmann + scalar system, so the work extracted is paid for by the background. This tests whether net extraction survives energy accounting in GR.
6. **E307 — ensemble selection with reflective walls** (registered not attempted since CP39): a RICH-type quench with the E288/E295 three-vacuum walls, to finally test PRS30's language at the ensemble level.

## Hardware and wall-clock benchmark

4 CPU cores, 15 GB RAM. Runs overlapped, so times are elapsed under shared load.

| Experiment | Wall clock |
|---|---|
| E293 census (N ≤ 144) | 135 s |
| E293 parallel tempering (6 runs) | 2685 s |
| E293 anneal + hysteresis | 375 s |
| E294 exact (run 4) | see log |
| E295 | 328 s |
| E296 | 61 s |
| E297 phase 1 / phase 2 | 5733 s / 6593 s |
| E298 | see log |
| E299 | 801 s |
| E300 | < 1 s |
| E301 (48 runs) | 9399 s |

## Literature status

Nothing was read. All items are recalled or principal-reported:
- Konopka–Markopoulou–Severini 2008 (Quantum Graphity), *principal-reported* citation, recalled content; Caravelli–Markopoulou 2011, recalled title only;
- Sorkin–Wald–Zhang 1981, *principal-reported*;
- Tolman–Oppenheimer–Volkoff radiation spheres, Israel junction conditions, energy conditions;
- Hermite normal form enumeration of sublattices; flat Klein bottles; Burnside / orbit counting;
- detailed balance and Metropolis–Hastings; uniformisation of continuous-time chains; ARPACK / Lanczos;
- parametric resonance (Mathieu); conformal invariance of the massless conformally coupled field;
- Stefan–Boltzmann, radiation pressure, Hawking temperature (CODATA constants as recalled).

## Readiness

- P02 > P03 > P01, unchanged.
- CP40 adds no publishable claim. The E293 census is elementary given CP39 additivity. E296 is an idealised membrane extension of a classical problem and needs a real literature check (MS 82).
- **No submission made or authorised. P01 and P02 private. No novelty claimed.**

## Reproducibility

Experiments in `CLAUDE/EXPERIMENTS/`:
- `relational_cp40.py` (shared relational-graph kernel, probes and metrics)
- `E293_formation_kinetics.py` (parts `census`, `pt`, `anneal`)
- `E294_reversible_distance_kernel.py` (parts `exact`, `torus` (includes the continuum width), `long`, `energy`)
- `E295_pinned_wall.py`
- `E296_gr_radiation_shell.py`
- `E297_cycles_reregistered.py` (phases `1`, `2`, `conv`)
- `E298_beyond_symmetric_sector.py`
- `E299_cycle_work_extraction.py`
- `E300_radiative_architectures.py`
- `E301_integrated_protection.py`
- Figures: `make_figures_cp40.py`; archive: `make_repro_archive_cp40.sh`

Data, tests and archive:
- Data in `DATA/E293…` through `DATA/E301…`; run logs in `DATA/logs/` (the incomplete E294 run 3 is kept).
- Tests: `TESTS/test_cp40_regressions.py`; 10 tests; full suite 316 pass, both in the repository and from the extracted archive.
- Archive: `ARCHIVES/CLAUDE-DNUM-CP40_reproducibility.tar.gz` (sha256 `73c0d334e26e7316a8ed9e698713c12a236bc61ed11beca9df5f91d6140668f6`); see C40 §5.
- Engineering requirements: `REPORTS/CLAUDE-DNUM-CP40_engineering_requirements.md`.
- Manifest: `CHECKPOINTS/CLAUDE-DNUM-CP40.md`.
