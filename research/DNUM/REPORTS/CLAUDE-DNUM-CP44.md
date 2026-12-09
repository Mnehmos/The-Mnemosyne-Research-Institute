---
title: "CLAUDE-DNUM Checkpoint 44 — From One Tether to a Power System, and the Shape of the Friction Effect"
author: "CLAUDE-DNUM verification layer"
date: "2026-12-09"
---

| Item | Detail |
|---|---|
| Date | 2026-12-09 |
| Lineage | Claude verification layer (separate from QGC, NEON and Principal) |
| Directive | Principal Research Synthesis 43 (`PRINCIPAL/DNUM-Principal-Research-Synthesis-43.md`, sha256 03b6ea50…): sustained planetary power and the physics of periodic geometry |
| Analytic constraints | `CLAUDE/VALIDATION/CP44_analytic_constraints.md` (F1–F7), derived before simulation |
| Pre-registration | `CLAUDE/VALIDATION/CP44_preregistration.md`, committed 32d6c83 before any run |
| Tracks | Track A (applied) and Track B (natural cosmogenesis toy) share no hypotheses or data |

There is no submission, no novelty claim and no complete-cosmogenesis claim. P01 and P02 remain private. Literature is *recalled* or *principal-reported* (L112); none of it was read in this session. The QGC nonadiabatic-bounce findings cited in PRS43 are not in the repository (MS 84) and were not reconstructed.

---

## KISS summary

**The question.** CP43 found that a tethered craft parked about 24° ahead of Io could draw about 10 kW per tonne from Jupiter's spin indefinitely. PRS43 asked whether that survives as a *system*:

- real current collection from the plasma;
- a realistic gravitational environment;
- the choice of moon;
- a whole fleet.

It also asked whether the CP42 friction effect is about energy at all.

**Track A (engineering): five findings.**

1. **The Principal's new numbers are right** (all within 0.3 %). One clarification: the fleet's "730 kW usable" is power *while operating*. Averaged over the year it is 511 kW.
2. **The free-parking spot is not stable in the real Jupiter system.**
   - With Jupiter's oblateness, Io's small eccentricity and the other moons included, the craft's orbit slowly grows lopsided. Within 5 years it swings by up to 19 % in radius.
   - At higher power it escapes altogether.
   - CP43's statement "stable up to 45 kW/t" was an artifact of simulating only 2 years. That is corrected here (erratum E-CP44-1).
3. **A simple control law appears to fix it** (post hoc, not pre-registered).
   - Make the tether current proportional to the square of the craft's distance from Jupiter.
   - The craft then stays locked within about 1 % in radius for 5 years at 10, 28 and 45 kW per tonne.
   - My own pre-stated reasoning predicted the *opposite* direction of correction, and that direction crashes the craft into Io. So the fix is empirical, and the theory is open (OQ-187).
4. **Collecting current from the plasma is the real bottleneck.**
   - A self-consistent bare aluminium tape (orbital-motion-limited collection) delivers about 12 W per kg of tether at 10 km and about 21–30 W/kg at 20–50 km. CP43 assumed an ideal 10 A; the best a ≤ 730 kg, 10 km tape can collect is about 4 A.
   - Thinner tapes do somewhat better (24–30 W/kg at 2 μm, post hoc). How thin a tape can survive is a materials question (OQ-188).
   - For comparison, solar arrays at Jupiter give roughly 2 W/kg (recalled).
5. **Io wins, and the plasma circuit sets the ceiling.**
   - Io gives 20 W/kg; Europa 1 W/kg; Ganymede 0.01 W/kg; Callisto 0.0001 W/kg. Callisto converts spin to electricity most efficiently but has almost no plasma. Density, not efficiency, decides.
   - A 1 GW fleet would need about 9 million craft carrying 1.2 MA in total. That is about 40 % of the current Io itself drives through Jupiter's magnetosphere. The fleet would become a significant part of the circuit it feeds on (H44-4 F).
   - The effects on Io's orbit and Jupiter's spin are negligible.
   - **The limit is the plasma circuit, not the size of the energy reservoir.**

**Track B (natural toy model; kept separate).**

- **PRS43's tighter control was run.** A constant friction tuned to do *exactly the same net work* (712 vs 725) as the modulated friction gives no significant effect: −0.011 against −0.067 (difference z = +5.7). **Net friction work is excluded as the mechanism.**
- **Phase and timing matter, in a specific shape.**
  - Most of the effect is *rectified*: it appears whichever way the modulation runs (average over phase −0.056, z = −8.2).
  - The phase with almost zero net work (W_H = −50) gives the *largest* effect.
- **Scaling.**
  - The rectified part shrinks by 4× when the amplitude is halved, as a second-order effect should.
  - The phase-sensitive part almost vanishes at half amplitude, where a first-order effect would only halve.
  - So the effect is *not* a simple perturbative response (H44-5 F as registered). It looks like a threshold in the phase-sensitive part (OQ-190).
- **None of this is cosmogenesis.** It is kinetics in a prescribed-background toy. The shared mathematics with QGC bounces (F5) is noted only as structure, not as evidence for either program.

**Scorecard:** H44-A T · H44-1 **F** · H44-2 T · H44-3 T · H44-4 **F** · H44-5 **F** · H44-0 stands.

---

## 1. PRS43 audit (E346, H44-A **T**)

All 13 PRS43 quantities reproduce within 0.3 %:

- resistance 10.43 Ω; cross-section 27.04 mm²; Al mass 730.0 kg;
- solar area 690.7 m²;
- fleet 1.043 MW / 730.1 kW / 4.480 GWh/yr / 22.40 GWh;
- equilibrium 10.427 / 13.607 / 3.181 kW, 23.552°, 457.0 MWh.

The 730.1 kW figure applies only the 70 % loss factor. The 4.48 GWh/yr applies both duty and loss. The time-average is therefore 511 kW. This is consistent once labelled.

## 2. The co-orbital equilibrium in a fuller model (E347, H44-1 **F**)

**Model.**

- Jupiter J2 = 0.014696, J4 = −5.87e-4 (recalled).
- Io on a precessing ellipse, e = 0.0041.
- Europa and Ganymede Laplace-phased.
- Indirect terms; the E342 tether force.

**Results.**

| Thrust/mass (m/s²) | Libration λ | max \|Δr\|/a | Late P_el | 5-yr energy | E347a |
|---|---|---|---|---|---|
| 1.835e-4 | 11.0–53.5° (late mean 26.8°) | 18.7 % | 10.41 kW/t | 456.7 MWh/t | F |
| 5e-4 | circulates (escapes the 1:1) | 1183 % | — | — | F |

E347b (late mean within 3° of 23.55°) is **F** (26.8°). Craft at the nominal thrust keep producing power, but are not confined.

**Post-hoc ablation (E347-PH).** Adding one ingredient at a time at 1.835e-4:

- CR3BP and +J2/J4 stay within 0.2 %;
- adding Io's eccentricity starts exponential growth of the radial excursion (e-folding about 1.7 yr; about 0.6 yr at 5e-4);
- Europa and Ganymede change little.

At 5e-4 even the CR3BP fails within 5 yr. **Erratum E-CP44-1:** CP43's "stable for thrust/mass ≤ 8e-4" (CL-315) was a 2-yr window artifact.

**Post-hoc current scheduling (E347-PH2).** The current is scheduled as I = I₀ (r/a)^(3+β), so thrust ∝ r^β. β = −3 is the unscheduled model; job 6 reproduces E347 to 1e-6 MWh/t.

| Thrust | β = −3 | −2 | −1 | 0 | +1 | +2 | +3 / +10 |
|---|---|---|---|---|---|---|---|
| 1.835e-4 | 18.7 % | 4.0 % | **1.33 %, λ 22–25°** | 1.15 %, λ 22–25° | 1.04 %, λ 18–30° | 3.0 %, λ 6–81° | Io impact (day 1450 / 554) |
| 5e-4 | escape | escape | **1.11 %, λ 13.7–15.7°** | Io impact | Io impact | — | not completed |
| 8e-4 | — | escape | **1.05 %, λ 10.8–12.6°** | escape | — | — | not completed |

- β = −1 (I ∝ r², thrust ∝ 1/r) confines all three thrust levels for 5 yr:
  - 10.4 kW/t;
  - 28.4 kW/t (1245 MWh/t in 5 yr);
  - 45.5 kW/t.
- The residual |Δr|/a ≈ 1 % is comparable to Io's own forced radial motion. It narrowly misses E347a's registered 1 % limit, and no verdict is changed.

My diagnosis (an r⁻³ thrust pumps eccentricity, so β > 0 should damp it) predicted the wrong direction: β ≥ 0 fails at higher thrust. The working schedule is empirical.

**Caveats.**

- Post hoc.
- One initial condition per case.
- 5 yr.
- Ideal current.

With OML collection the current can be *reduced* below the collection limit by load control, which is what an r² schedule requires near periapsis. It cannot be raised. Jobs 2–4 (β = 3 or 10 at 5e-4 or 8e-4) became stiff after escape. They were stopped unfinished and recorded.

## 3. Self-consistent bare tether (E348, H44-2 **T**)

**Model (F1).** OML electron collection on a bare Al tape: dI/dx = (eN p/π)√(2eΔV/m_e) and dΔV/dx = I/(σA) − E_m, with a hollow-cathode drop of 20 V and the load at the cathodic end. It is solved by shooting.

**Plasma at Io** (recalled): N_e 2000 cm⁻³, T_e 5 eV, B 1.835 μT, v_rel 56.8 km/s, E_m 0.104 V/m, λ_D 0.37 m.

**Energy closure.** F·v_rel = P_load + P_ohm + P_hc + P_coll holds to 7.8e-7. The electron-impact term ∫ΔV dI is needed for closure.

| Check | Result | Verdict |
|---|---|---|
| E348a | Max load current at 10 km, ≤ 730 kg: 4.08 A < 10 A | T |
| E348b | Best specific power at 10 km: 11.9 W/kg | T (window 3–300) |
| E348c | Fixed 5 cm × 50 μm tape: I(20 km)/I(5 km) = 6.85 (L^(3/2) → 8) | T |

**Best designs** (×1 density) are all at w = 1 cm, h = 10 μm:

| Length | P_load | Specific power | Load current |
|---|---|---|---|
| 10 km | 32 W | 11.9 W/kg | 0.079 A |
| 20 km | 111 W | 20.6 W/kg | 0.13 A |
| 50 km | 392 W | 29.0 W/kg | 0.17 A |

At 50 km, ohmic loss is comparable to the load. ×0.5 and ×2 density move these by about −30 % and +20 %.

**Post hoc (E348-PH).** The registered optimum sat on the grid corner. Extending the grid to w = 2–20 mm and h = 2–10 μm gives:

- 24.0 W/kg at 10 km (w 2 mm, h 2 μm);
- 29.5 W/kg at 20 km (w 5 mm, h 2 μm).

Specific power keeps rising as the tape thins, but less than 2.5× over the range. The binding constraint becomes survivability (OQ-188). The E348 verdicts are unchanged.

**Thrust per tether mass is about 1e-3 m/s².** That exceeds the unscheduled stability ceiling (§2, §4). A craft therefore needs payload mass, or the β = −1 schedule, to stay co-orbital.

## 4. Which moon? (E349, H44-3 **T**)

Usable specific power is the lesser of the OML limit (20 km) and the co-orbital stability ceiling (CR3BP, 2-yr scan):

| Moon | 1 − n/Ω | Stability ceiling (m/s²) | Usable, ×0.5 | Usable, ×1 | Usable, ×2 |
|---|---|---|---|---|---|
| Io | 0.766 | 4.08e-4 (23.2 W/kg) | 15.0 | 20.6 | 23.2 |
| Europa | 0.884 | 3.04e-4 | 0.54 | 1.0 | 1.8 |
| Ganymede | 0.942 | 2.43e-4 | 0.0048 | 0.0096 | 0.019 |
| Callisto | 0.975 | 8.7e-5 | 4.3e-5 | 8.5e-5 | 1.7e-4 |

All values are in W/kg. Io ranks first at every density (E349a T) and Callisto last (E349b T). Dipole B, rigid corotation and the recalled densities are the main uncertainties (magnetodisk and subcorotation not modelled).

## 5. Fleet and environment (E350, H44-4 **F**)

For 1 GW_e using the 20-km design (111 W, 0.130 A each):

| Check | Result | Verdict |
|---|---|---|
| E350a | 8.98e6 craft; total current 1.17 MA = 0.39 × the recalled Io flux-tube current (3e6 A) | **F** |
| E350b | Power into Io's orbit 0.31 GW = 3.1e-6 × Io's tidal dissipation (1e14 W, recalled) | T |
| E350c | Jupiter's Ω changes by 5.4e-13 per Myr | T |

The Alfvén-wing conductance at Io is Σ_A ≈ 4.0 S (V_A ≈ 2.0e5 m/s). A fleet of this size is a comparable load on the same circuit. Its back-reaction on the torus is not modelled (OQ-189).

**Economic reading (PRS43).** The reservoir (about 10³⁴ J) is irrelevant at this scale. What binds is plasma supply and current closure, followed by orbital control and tape survivability.

## 6. Track B: natural cosmogenesis (separate) — E351

**Setup.** Friction modulation H = s H₀ sin(2πt/P + φ), P = 200, a ≡ 1. There are 32 paired runs per arm (seeds 7000–7015 × ±), against E344 STATIC.

- E351-0 (bitwise reproduction of FRICTION_ONLY) is **T**.
- Arms PH000 and PH180 are the existing E344/E345 data.
- Run 1 (all 8 new arms in one call) was stopped at the 2-h limit with no output. Run 2 was split by arm with caching (E-CP44-2).

| Arm | φ | s | Δf vs STATIC | z | W_H |
|---|---|---|---|---|---|
| PH000 | 0 | 1 | −0.067 ± 0.010 | −6.9 | +725 |
| PH045 | π/4 | 1 | −0.072 ± 0.010 | −7.4 | +576 |
| PH090 | π/2 | 1 | −0.059 ± 0.011 | −5.5 | +233 |
| PH180 | π | 1 | −0.025 ± 0.008 | −3.2 | −510 |
| PH225 | 5π/4 | 1 | −0.054 ± 0.008 | −7.2 | −445 |
| PH270 | 3π/2 | 1 | −0.074 ± 0.009 | −8.1 | −50 |
| AMP50_000 | 0 | ½ | −0.013 ± 0.008 | −1.7 | +333 |
| AMP50_180 | π | ½ | −0.011 ± 0.007 | −1.5 | −282 |
| CONST_M | γ = −1.86e-4 | — | −0.011 ± 0.007 | −1.5 | +712 |
| CONST_P | γ = +1.86e-4 | — | +0.012 ± 0.006 | +1.9 | −625 |

**Verdicts.**

| Verdict | Result | Score |
|---|---|---|
| E351a | C₄ (mean over 0, π/2, π, 3π/2) = −0.056 ± 0.007, z −8.2 | **T** |
| E351b | W_H matched within 2 % (712 vs 725); CONST_M − FRICTION_ONLY = +0.056 ± 0.010, z +5.7 | **T** |
| E351c | CONST_P − CONST_M = +0.023 ± 0.007, z 3.5. Constant friction acts at first order with opposite signs | **T** |
| E351d | Even part E = −0.046 → E½ = −0.012: R_E = 0.27 (quadratic 0.25; inside window). Odd part O = −0.021 (z −4.7, scored) → O½ = −0.001: R_O = 0.04 (SE ≈ 0.2; window 0.25–1.0) | **F** |
| E351e | Fit C + A cos φ + B sin φ + C₂ cos 2φ + D₂ sin 2φ: C −0.056, A −0.021, B +0.008, C₂ +0.010, D₂ −0.007; χ²/dof = 0.004 | **T** |

**H44-5 F** (registered conjunction a ∧ c ∧ d ∧ e).

**Reading.**

- The rectified, sign-independent part dominates. It scales as amplitude², as the −¼H² term of the Liouville map (F5) would. That is consistent with, not a demonstration of, a frequency-shift mechanism. The direct test is to apply −¼H² alone (OQ-190).
- The phase-sensitive part does not scale linearly. It is below detection at half amplitude.
- Net friction work is now excluded by three independent contrasts: E344, E345 and the matched-work E351b.

**QGC connection (PRS43 §9).** F5 shows that friction modulation and a nonadiabatic bounce share the parametric-oscillator structure. The QGC findings are absent (MS 84). The two programmes are kept independent: neither result is used as evidence for the other.

## 7. Errata and stopped runs (kept)

- **E-CP44-1.** CP43 CL-315 claimed the co-orbital equilibrium was "stable for thrust/mass ≤ 8e-4 m/s²". This came from 2-yr CR3BP runs. In 5-yr runs and the fuller model the passive equilibrium grows slowly unstable (§2). The CP43 files are unedited.
- **E-CP44-2.** Process failures, all logs kept in `DATA/logs/`:
  - E347-PH2 run 1 was stopped at the 30-min limit;
  - run 2 was OOM-killed (dense output);
  - run 3 was stopped near the 2-h limit (no partial output);
  - E351 run 1 was stopped at the 2-h limit.
  Reruns cache each job or arm.
- **E-CP44-3.** The E347-PH2 script comment said "β = 0 is E347 itself". Since thrust ∝ r^β, the unscheduled model is β = −3. This was caught when job 6 reproduced E347 exactly. The registered verdicts are unaffected.
- **Wrong prior (kept).** The pre-stated remedy direction (β > 0) was wrong (§2).

## 8. Literature and novelty

- **L112** (not read):
  - principal-reported: Io Exploration with EDTs (2008); Jupiter Plasma Torus Self-Powered EDT (2009); Jupiter Power Generation at Constant Orbital Energy (2009);
  - recalled: Sanmartín et al. bare-tether OML theory; the Io flux-tube current; Gauss's equations.
- The OML model, the moon comparison and the fleet bounds are standard-physics system estimates. They very likely overlap the cited works.
- The current-scheduling stabilisation is a model-level post-hoc observation.
- **No novelty claimed.** MS 77 has been updated to request L112.

## 9. Deliverables

| Deliverable | Location |
|---|---|
| Report and PDF | `REPORTS/CLAUDE-DNUM-CP44.md`, `REPORTS/CLAUDE-DNUM_Checkpoint_44.pdf` |
| Constraints and pre-registration | `CLAUDE/VALIDATION/CP44_analytic_constraints.md`, `CP44_preregistration.md` |
| Experiments | `CLAUDE/EXPERIMENTS/E346_prs43_audit.py`, `E347_fuller_dynamics.py`, `E347_posthoc_ablation.py`, `E347_posthoc_control.py`, `E348_bare_tether_oml.py`, `E348_posthoc_boundary.py`, `E351_phase_scan.py` |
| Data and logs | `DATA/E346*` … `DATA/E351*`, `DATA/E347_control_jobs/`, `DATA/E351_arms/`, `DATA/logs/E34[6-9]*`, `E35[01]*` |
| Figures | `FIGURES/CP44_system.png` (Track A), `FIGURES/CP44_phase.png` (Track B) |
| Tests | `TESTS/test_cp44_regressions.py` |
| Archive and manifest | `ARCHIVES/CLAUDE-DNUM-CP44_reproducibility.tar.gz`, `CHECKPOINTS/CLAUDE-DNUM-CP44.md` |

![Track A: (left) radial excursion at 10 kW/t as model ingredients are added, and with current scheduling (post hoc); (middle) OML specific power at Io against tether length; (right) usable specific power by moon.](../FIGURES/CP44_system.png)

![Track B: (left) Δf against modulation phase with a 2-harmonic fit and half-amplitude points; (right) modulated friction against matched-work constant friction.](../FIGURES/CP44_phase.png)

## 10. Next questions (proposed, not registered)

- **OQ-187.** Theory of the libration–eccentricity coupling and the β ≈ −1 schedule. Robustness across initial conditions, beyond 5 yr, and with OML current.
- **OQ-188.** Tape thickness lower bound: micrometeoroids, radiation, manufacture.
- **OQ-189.** Fleet back-reaction on the Io torus and Alfvén wings.
- **OQ-190.** Track B: an amplitude scan, and a −¼H²-only control.
- **OQ-191.** QGC bounce comparison, once MS 84 arrives.
