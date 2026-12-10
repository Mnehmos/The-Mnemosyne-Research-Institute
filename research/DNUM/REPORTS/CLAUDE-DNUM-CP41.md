# CLAUDE-DNUM Checkpoint 41 — Artificial Gravitational Engines and Engineered Physical Environments

*2026-12-08. Response to Verification Order 23 (Revised). Private; nothing submitted; no novelty or complete-cosmogenesis claim.*

*Inputs, gaps and discipline:*

- *VO23 is archived verbatim in `PRINCIPAL/DNUM-Verification-Order-23-Revised.md` (sha256 7c2924f7…). No attachment was received.*
- *Analytic constraints C1–C9 (`CLAUDE/VALIDATION/CP41_analytic_constraints.md`) were derived before any simulation. The pre-registration (`CP41_preregistration.md`) was committed in 7612cb2 before any run. An E311 SI-mapping addendum was committed in a22b24c before E311 was executed.*
- *E302–E325 were verified unused. E304, E305 and E307 stay reserved and were not attempted.*
- *Literature is labelled *recalled* or *derived*; no source was read in this checkpoint (L109).*
- *VO23 asks for **two standards**:*
  - *artificial engineering (Track A): imposed initial conditions, boundaries, control and external energy are all allowed;*
  - *natural cosmogenesis (Track B).*
  *They are reported separately. A Track B failure does not touch Track A.*

![E306 load delivery](../FIGURES/CP41_E306_load_delivery.png)

![E311 shell arms](../FIGURES/CP41_E311_shell_arms.png)

## KISS synthesis

| Question | Answer (tested models only) |
|---|---|
| Is there a gravitational engine that creates energy? | **No (H41-0 stands).** Every closed simulation (E306, E310, E311, E313) balances load work against a named reservoir. Residuals: ≤ 1e-7 in E310, ≤ 1e-10 elsewhere. There are 19 architectures in the atlas, and none produces net work without depleting a reservoir. |
| Does a *self-consistent* oscillating metric feed a load (E299 → E306)? | **Not measurably (H41-1 F).** With full back-reaction (Friedmann second-order equation, constraint closing to 2e-10), the load collects only the energy the χ modes started with. The oscillating scalar φ gives the load **less** than a radiation background (z ≈ −75 to −770). It also gives less than a matched dust background, by 0.02–1.8 % (post hoc). The modes evolve adiabatically to 0.1 %; there is no gravitational pumping at H/m = 0.02–0.16. E299's apparent work came from an *imposed* a(t). Self-consistent and prescribed evolutions agree to ≤ 0.3 % (E306c T). |
| Can an actively controlled radiation shell sustain oscillation and deliver work? | **Yes (H41-3 T), and gravity is passive.** All five arms close their energy accounting to ≤ 6e-12. The tension pump, heat drive and set-point controller each reach a steady amplitude (±5 %) with positive load power. Load work never exceeds actuator work plus stored energy. The heat-driven arm reaches 9.6 % of Carnot. At 2000 K and a 1 μm film it delivers **2e-5 W/kg**. That is a photon-gas heat engine, not a gravitational one. |
| Are GW emitters useful? | **No (H41-4 T).** The best current-material rotor (carbon fibre, 10⁶ kg) radiates 2.0e-23 W. A hypothetical 50 GPa material reaches 2.8e-20 W. The fraction converted per rotation is ≤ 1.8e-46. The code reproduces the Hulse–Taylor Ṗ to 0.09 %. |
| Can energy be extracted from compact objects? | **Yes, astrophysically (H41-5 T).** The fraction of accreted rest mass converted to energy is **5.72 %** (non-spinning hole) rising to **32.1 %** (spin a* = 0.998), with ISCO computed numerically, not from the closed form. Up to **29.3 %** of the hole's mass is rotational energy. The Penrose maximum is **0.2063** ((√2−1)/2 *recalled*). All of it needs an existing black hole. |
| Does near-field gravity couple usefully? | **It couples exactly as Newton says, uselessly.** The power law is ∝ d⁻⁶ A² (slopes −6.0008 and 2.0022; C4 to 0.1 %). Electrostatic coupling delivers 1.8e16 × the power for 1 kg and 1 μC (the force ratio is 1.35e8). The registered 1e-10 accounting threshold was missed (1.0e-7, integrator), so **H41-6 F** as registered. |
| GW ↔ EM? | **Negligible in the lab (H41-7 T):** conversion 8.3e-34 at 10 T over 10 m, about 8e-8 at a magnetar. Lensing *does* concentrate light without optics, but needs a solar-mass lens at ≥ 548 AU. |
| Does any gravitational mechanism have a distinct functional advantage? | **Yes (H41-8 T), for natural reservoirs only.** The candidates are: gravity assists (≈ 10 km/s per Jupiter pass with zero propellant; 3-body energy closure 3e-12); accretion and Kerr conversion (5.7–32 % of rest mass, against 0.4 % for D–T fusion); lensing. None is engineerable from scratch now. |
| Natural track: does C200_19 survive dt/2 (E302)? | **Yes (H41-9 T).** At dt/2 the paired Δf(C200_19 − STATIC) is −0.044 ± 0.008 (z −5.4, 32 pairs; energy drift ≤ 1.3e-4), the same sign as at dt (−0.028 ± 0.008). The two differ by 1.5 combined SE. The effect is dt-robust in sign and significance, and slightly larger at the finer step. |
| Natural track: is distance-suppressed switching structural protection (E303)? | **No (H41-10 F; prediction T failed).** At equal *accepted* moves the metric ratio converges to the uniform-kernel value by A = 5N (ξ = 1: 0.544–0.548 vs uniform 0.543–0.552). The early advantage (ξ = 0.5: 0.67 vs 0.55 at A = N) is gone by 5N. Protection = slowing. |

## Headline

**1. Back-reaction removes the free lunch from E299.** E306 is the self-consistent version of CP40's driven work. A massive scalar is the reservoir; 24 massless modes couple to it *only through a(t)*; a damping load feeds a radiation fluid; the scale factor obeys ä/a = −(ρ+3p)/6 with the constraint checked, not imposed. Each component is covariantly conserved to 1e-11. But the energy the load collects is just the χ modes' initial energy, drained by damping. The oscillation of φ adds nothing measurable. The adiabatic invariant a⁴ρ_χ changes by ≤ 0.1 %, oscillating or smooth. Compared with a smooth dust background of the same density (post hoc), the oscillating background delivers 0.02–1.8 % *less*, because it expands slightly faster. Three conclusions follow:
- E299's work came from the imposed metric, as CP40 stated.
- With gravity self-consistent and classical modes, the oscillating background at H/m ≤ 0.16 is not a usable energy channel.
- Gravitational particle production (quantum) was not modelled; it was registered as not attempted.

**2. Artificial standards rescue the shell, not gravity.** E311's actively controlled radiation shell sustains steady oscillations and delivers load power under three control laws, always within the actuator or heat input. Its Newtonian self-gravity is a passive constant. Birkhoff (C2) forbids any exterior gravitational signal from a spherical pulsation. So it is a working engineered environment, but a photon-gas engine, and a weak one. 2e-5 W/kg at 2000 K is 10⁸ below conventional heat engines (~10³ W/kg, *recalled*). At 6.5e4 K with a 1 μm film, the mapping gives 2.3e4 W/kg. That regime requires the E300 wall cooling of 1e7 W/m², which no material is known to sustain (*recalled* limits).

**3. Gravitational engineering is real where the reservoir is astronomical.** Gravity assists, accretion and Kerr extraction pass all three C9 tests: physically consistent, gravitational channel, distinct advantage. Every laboratory-scale gravitational mechanism (rotor GW, near-field coupling, Gertsenshtein, mass-based artificial gravity) fails the advantage test by 16 to 40+ orders of magnitude against EM or mechanical alternatives.

## Results (registered verdicts)

| ID | Registered test | Verdict | Key numbers |
|---|---|---|---|
| E306a | constraint < 1e-6 | **T** | max 1.9e-10 (96 self-consistent + control runs) |
| E306b | component residuals < 1e-6 AND D ≤ −Δ(φ budget) | **F** | residuals ≤ 1.1e-11; the registered budget a³ρ_φ + ∫p_φ d(a³) is *identically* conserved (≤ 1e-11), so the inequality fails for any D > 0. The criterion was ill-posed (E-CP41-3) |
| E306c | self-consistent vs prescribed load ≤ 1 % at φ₀ ≤ 0.1 | **T** | ≤ 0.29 %; at φ₀ = 0.4: 6e-5 |
| E306d | transfer/oscillation slope 2 ± 0.7 vs H/m | **F** | slopes −2.39 (γ = 0.03), −2.27 (γ = 0.1): the load is seed-limited, so the fraction ∝ 1/ρ_φ (E-CP41-4) |
| E306e | oscillating > control by 10 SE | **F** | z = −75 … −766 (oscillating *below* the radiation control) |
| H41-1 | a ∧ b ∧ e | **F** | |
| E306-PH1 | *post hoc* dust control | — | oscillating − dust = −0.02 % … −1.8 %, z −12 … −102 |
| E308a–e | quadrupole, Hulse–Taylor, material limit, compact scaling | **T** | rel < 1e-15; Ṗ −2.4022e-12 (0.09 %); max 2.0e-23 W; slope 5.000 |
| H41-4 | | **T** | |
| E309a–d | ISCO, η(a*), 1 − M_irr/M, Penrose | **T** | BPT ≤ 1.1e-15; η 0.0572 → 0.321; 0.29289 (exact to 1e-12); Penrose 0.2063 |
| H41-5 | | **T** | Geroch fraction 0.13 / 0.76 / 0.975 at proper distance 10 / 1 / 0.1 GM/c² |
| E310a | accounting 1e-10 | **F** | run 1 invalid (whole-force cancellation, 2.4e-4, kept); run 2 (exact conservative part) 1.0e-7 |
| E310b | d⁻⁶, A² slopes; C4 within 10 % | **T** | −6.0008, 2.0022; C4 ratio 1.001 |
| E310c | P_EM/P_grav reported (prediction > 1e20 at 1 kg) | prediction **wrong** | 1.8e4 (1000 kg, computed); 1.8e16 (1 kg, analytic). E-CP41-2 |
| E310d | ΔLOD within 30 % | **T** | 2.35 ms/century vs 2.3 *recalled* |
| H41-6 | a ∧ b | **F** | |
| E311a | accounting 1e-9, every arm | **T** | ≤ 5.8e-12 |
| E311b | no free work | **T** | free/rotating arms: W_load = stored (1.03e-3, 2.29e-3); pumped arm: W_load 0.160 ≤ W_act 0.164 |
| E311c | heat arm ≤ Carnot | **T** | η = 0.0525 vs Carnot 0.548 (9.6 %) |
| E311d | steady amplitude ±5 %, P > 0 (ii, iii, v) | **T** | amplitudes 0.041, 0.342, 0.041 |
| E311e | < 1 W/kg at 2000 K (addendum mapping) | **T** | 2.0e-5 W/kg; elastic-stiffness sensitivity 0.16 W/kg; 6.5e4 K: 2.3e4 W/kg |
| E311f | Birkhoff; redshift | stated | L_∞/L = 1 − 2M/R (0.5 at 2M/R = 0.5) |
| H41-3 | | **T** | |
| E312 | lab conversion < 1e-20 | **T** | 8.3e-34 (C7 text "~1e-29" wrong: E-CP41-1) |
| H41-7 | | **T** | |
| E313a | 3-body energy closure 1e-10; patched conic 5 % | **T** | closure ≤ 2.6e-12; Δv 10.53 vs 10.60 km/s (0.7 %) |
| H41-8 | ≥ 1 mechanism passes C9 with closed accounting | **T** | gravity assist, accretion, Kerr, lensing |
| E314 | atlas ≥ 14 × 9; H41-0 | **T** | 19 architectures; H41-0 stands |
| E302a | dt/2 paired Δf significant, same sign | **T** | −0.0443 ± 0.0082 (z −5.37) |
| E302b | within 2 combined SE of dt value | **T** | |Δ| = 0.0165, combined SE 0.0113 (1.46) |
| H41-9 | a ∧ b | **T** | |
| E303a/b | structural protection at A = 5N, 10N | **F**, **F** | 0/3 seeds at each |
| H41-10 | | **F** | |

## VO23 §4 accounting — summary per engine class

The full 19 × 9 table is the **architecture atlas**, `REPORTS/CLAUDE-DNUM-CP41_engine_atlas.md` (E314).

| Engine | Reservoir | Sustaining input | Extracted | Efficiency | Back-reaction | Feasibility |
|---|---|---|---|---|---|---|
| Scalar–FRW (E306) | φ + Hamiltonian constraint | none | seed drain only | not distinguishable | ≤ 0.3 % effect | cosmological |
| GW rotor (E308) | rotation | spin maintenance | ≤ 2e-23 W | ≤ 1.8e-46 per rotation | none | rejected |
| Accretion / Kerr (E309) | rest mass / spin | feed ṁ | ηṁc² | 5.7–32 % | spin evolution | astrophysical |
| Near-field (E310) | actuator | actuator | 5.7e-16 W (1 t, 5 m) | driver → load | none | rejected |
| Radiation shell (E311) | actuator / heat | Q_in, σ̇ | ≤ 2e-5 W/kg (2000 K) | 9.6 % of Carnot | gravity passive | conventional (weak) |
| GW→EM (E312) | incoming GW | magnet | 8e-34 conversion | — | none | rejected |
| Gravity assist (E313) | planet orbit | none | ≈ 10 km/s per pass | no propellant | planet loses ΔE exactly | conventional, in use |

**Energy-condition and material requirements.**
- No CP41 architecture violates an energy condition.
- The E296 membrane (SEC-violating) was not used in E311, which has a Newtonian controlled-tension shell.
- The material limits are rotor rim speed (E308c), film strain ≤ 2 % (E311e) and the E300 wall cooling.

## Applications (VO23 §5) — conventional comparison

| Application | Gravitational mechanism | Best conventional | Distinct advantage? |
|---|---|---|---|
| Energy conversion | accretion 5.7–32 % of mc² | D–T fusion ≈ 0.4 % (3.4e14 J/kg *recalled*) | **yes**, needs a black hole |
| Storage | Kerr rotation 2.6e16 J/kg of hole | flywheel 7.8e5, Li-ion 9e5 J/kg (*recalled*) | **yes** in specific energy; astrophysical only |
| Propulsion | gravity assist ≈ 10 km/s per pass, no propellant | chemical stage 4.8 km/s (I_sp 450 s, mass ratio 3) | **yes**, already used (*recalled*) |
| Propulsion | GW rocket | photon rocket (same 1/c N/W) | no; same thrust per watt, far lower power |
| Radiation management | horizon as perfect absorber (E300) | radiators 9.8 km²/TW | no; needs M ≥ 4.5e22 kg |
| Concentration | lensing gain (point-lens A → ∞) | mirrors | yes in principle; ≥ 548 AU baseline |
| Controlled environments | mass for 1 g: 1.5e15 kg at R = 100 m | rotation: 3 rpm at R = 100 m | no |

![E313 specific energy](../FIGURES/CP41_E313_specific_energy.png)

![E310 scaling](../FIGURES/CP41_E310_resonator_scaling.png)

## Natural cosmogenesis (Track B, VO23 §6)

- **E303 (H41-10 F).** E301's geometric factor doubled the final E_loc/N by cutting acceptance; E303 removes that confound by matching *accepted* moves. Result: the distance kernel preserves ⟨d⟩ only while few moves have been accepted. At A = 5N and 10N every kernel sits at ⟨d⟩/⟨d⟩₀ ≈ 0.54–0.56 with Spearman ρ ≈ 0. It is slowing, not structural selection. OQ-168 remains open.
- **E302 (H41-9 T).** The single C200_19 effect from CP40 survives halving the time step: −0.044 ± 0.008 at dt/2 against −0.028 ± 0.008 at dt. That closes CP40's dt-sensitivity caveat (OQ-166) for this arm. It remains one arm out of four, and E297 already showed it is not pure heating. It is a regulation effect of a few per cent in final fraction, not formation.
- Natural cosmogenesis remains unachieved (H40-0 carried). Under VO23 this has no bearing on the Track A verdicts.

## Errata (new; earlier files untouched)

- **E-CP41-1.** C7's lab Gertsenshtein estimate "~1e-29" is wrong. The correct value is 8.3e-34 (10 T, 10 m), so it was off by 1.2e4. The magnetar estimate (~1e-8) was right.
- **E-CP41-2.** The E310c prediction "> 1e20 for 1 kg" is wrong; the correct power ratio is 1.8e16, i.e. (k q²/(G m²))² with k q²/(G m²) = 1.35e8 at 1 μC. The registered computation is unaffected.
- **E-CP41-3.** The E306b inequality was ill-posed. φ couples only through a(t), so its comoving budget a³ρ_φ + ∫p_φ d(a³) is conserved identically and cannot bound the load. The transfer runs through the metric, whose energy is fixed by the Hamiltonian constraint.
- **E-CP41-4.** The E306d prediction (slope +2) used the wrong normalisation. With fixed classical seeds, the delivered energy is seed-limited, so the fraction per φ energy falls as (H/m)⁻². Recorded as F.
- **E-CP41-5.** Two failed or invalid runs are kept:
  - E310 run 1 integrated F·ẋ_d whole, and conservative cancellation left 2.4e-4.
  - The E311 run 1 arm (v) controller (P/D on the heating rate) was anti-damping and the shell collapsed. That was a control-design error, not physics; it was redesigned as a cascade controller before the registered run.

## Claims (CL-291 – CL-300)

See `SHARED/CLAIMS_LEDGER.md`. None is new physics. All are reproductions (Peters–Mathews, BPT, Penrose, Gertsenshtein, patched conic, Birkhoff) or model-level numerics with stated assumptions.

## Subsequent research campaign (proposed, not registered)

| # | Experiment | Why |
|---|---|---|
| E315 | Quantum (Bogoliubov) particle production in the E306 background, with back-reaction via ⟨T_μν⟩ | the only channel E306 left untested |
| E316 | E306 at H/m ≈ 1 and with a resonant massive χ (narrow/broad parametric resonance through gravity only) | find where gravitational transfer becomes measurable |
| E317 | E311 shell with elastic breathing mode and a material film model (strain, creep, emissivity) | the elastic sensitivity gives 0.16 W/kg; check against strain and heat limits |
| E318 | Non-spherical shell modes and GW emission from a driven quadrupolar shell (C2 escape) | quantify the only gravitational signal a shell can give |
| E319 | Blandford–Znajek scaling with a force-free split-monopole check | the one Kerr channel quoted but not computed |
| E320 | Multi-flyby tour optimiser (Δv per year vs chemical) with exact accounting | quantify the one mechanism in use |
| E321 | Self-consistent cylindrical (Levi-Civita / cosmic-string) engines: is there a non-spherical exterior signal? | VO23 §2 rotating matter beyond Birkhoff |
| E322 | C200_19 mechanism: amplitude/period scan around the one robust arm (E302 T) | Track B: what the dt-robust effect depends on |
| E323 | Track B: a move-rate-neutral protection (accepted-move-matched by construction) | OQ-168 |

## Deliverables

- **Experiments:** `CLAUDE/EXPERIMENTS/E302, E303, E306 (+ post hoc), E308–E314`; data in `DATA/E3xx_*.json`; logs in `DATA/logs/`.
- **Atlas:** `REPORTS/CLAUDE-DNUM-CP41_engine_atlas.md` and `DATA/E314_engine_atlas.json`.
- **Figures:** `FIGURES/CP41_*.png`.
- **Tests:** `TESTS/test_cp41_regressions.py`; full-suite count in the manifest.
- **Reproducibility:** `ARCHIVES/CLAUDE-DNUM-CP41_reproducibility.tar.gz`, checksum in `CHECKPOINTS/CLAUDE-DNUM-CP41.md`.
- **Ledgers:** CL-291–300, OQ-169–175, L109, research ledger, readiness, registry.
