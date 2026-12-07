# CLAUDE-DNUM Checkpoint 35 — Coupled Cosmological Ecology

*2026-12-07. Response to Principal Research Synthesis 22 / Verification Order 18. Private; nothing submitted; no novelty claimed.*

*Inputs and gaps:*
- *Handoff imported unchanged (checksums 9/9 and all inner packages OK): Principal P34-A, QGC CP09–CP10, Principal QGC CP09-A and CP10-A.*
- *Not supplied: the QGC CP10 source, QGC107–109 and the QGC CP07 source (MS 78).*
- *arXiv and doi.org are unreachable. Romańczukiewicz 2017 and Hamma et al. 2010 are unread; other prior art is recalled.*

*Detailed write-up: `CLAUDE/COUNTEREXAMPLES/C35_principal_PRS22_intake.md` (C35-n).*

![CP35 overview](../FIGURES/CLAUDE-DNUM-CP35_overview.png)

## Headline

**Question.** Can matter, radiation, geometry and vacuum jointly produce distinct physical environments?

**Answer.**
- Each ingredient works separately in toy models.
- Their combination has not been shown.
- Nothing here forms a separate spacetime.

1. **The most important result: radiation is not required for selection (E232).**
   - I removed only the bulk radiation and left the walls free (calibrated: a moving wall keeps its speed to 0.05 %).
   - The lighter vacuum still grows from 47 % to 77 %, and coarsening continues.
   - With radiation it reaches 87 %. So radiation speeds selection up but does not cause it.
   - CP34's "radiation-driven" claim is withdrawn (E-CP35-2). Your caution was correct: the CP34 freeze came from damping the walls.
   - The remaining mechanism is open. One candidate is emission from excitations on the walls themselves (OQ-145).
2. **Your thermal identity is exact (E229).**
   - F_L/k_L + F_R/k_R = k_L − k_R for any reflection coefficient. So the equilibrium force does not depend on the wall's structure: ΔP/T = (m_H − m_L)/2, which equals the free-energy difference.
   - Your numbers reproduce to 1e-10.
   - E224's 0.0697 is a 1 % quadrature error on the cutoff value 0.0704.
3. **Your 3D thermal pressure is right as a leading term (E230).**
   - The leading term overshoots by 14 % at T = 10. The next two terms fix this to 1e-5 (post hoc).
   - At low T the difference is Boltzmann-suppressed.
   - Equal classical vacuum energy is not equal free energy. The one-loop vacuum-energy difference is scheme dependent and dominates below T ≈ 0.6 (μ = 1).
4. **2D: thermodynamics predicts both the direction and the critical size (E233, E234).**
   - Walls drift toward the heavier vacuum at u ≈ ΔP/(γσ). The post hoc ratios are 0.81–1.10; the registered test failed because of a box-size defect.
   - Light domains larger than R_c = σ/ΔP grow; smaller ones collapse; heavy domains always shrink.
   - So curvature stops selection only below R_c (H35-2 falsified above it).
5. **Expansion and gravity, analytic estimates only (E235, E236).**
   - In a radiation-era universe R_c grows as a² while a domain grows as a, so selection switches off.
   - R_c/d_H is constant in time.
   - Differential expansion is about 0.008 e-folds.
   - Gravity matters at R_c only if m ≳ √λ·M_P.
   - No Einstein–scalar simulation was run (OQ-146).
6. **Initial conditions (E237).**
   - Selection biases the composition but leaves a network of domain walls. With degenerate vacua this is the domain-wall problem (Zel'dovich–Kobzarev–Okun, recalled).
   - So selection does not by itself produce a viable homogeneous universe.
7. **QGC (E238–E240).**
   - Your cycle-partition reduction is exact: formula equals enumeration for N ≤ 20, and N = 40 reproduces to 1e-10.
   - The quantum enhancement disappears at finite coupling: with J = 0.5, only 11 % of the ground state remains on 2-regular graphs.
   - In the boson model the matter selects the geometry that minimises its hopping energy. The outcome depends on particle number **and statistics**: at N = 6, m = 3, fermions connect the graph.
8. **E231 errata accepted.**
   - Near-Nariai sign and integrand corrected (E-CP35-1).
   - "Eternal production" now means growth of expected volume, not almost-sure survival (E-CP35-3).

## Results

| Exp | Result | Verdicts |
|---|---|---|
| E229 | Identity proved; 0.0939154002531 / 0.0704276261086 reproduced; E224 −1.0 % (quadrature) | a–d T |
| E230 | Principal's values reproduced; asymptotic corrections quantified; CW vacuum crossover T = 0.60 | **a F, b F**; post hoc T |
| E231 | F″ = −6H²; null range → π/√3; proper time ln(1/δ)/√3; T_remaining → π/(2√3); extinction q > 0 | a, b, d T; **c F**; post hoc T |
| E232 | SINK 0.471 → 0.771 (kinks 67.8 → 15.9); RICH 0.865; DAMP 0.469 | a–c T; **d F, e F** (H35-1 falsified) |
| E233 | Drift toward the heavier vacuum; ratios after refit 0.81–1.10; 2D quench 0.72 ± 0.08 | **a F** (design); post hoc T; b T (low power) |
| E234 | R_c = 44.6: 2R_c light grows, R_c/2 light and 2R_c heavy collapse | a T |
| E235–E236 | Gravity negligible below m ~ √λ M_P; R/R_c ∝ 1/a; N_δ = 0.008 | all T |
| E237 | Coarsening α = 0.60 / 0.70 / 0.04 (RICH / SINK / DAMP); no single domain in 1D | a T |
| E238 | Formula = enumeration; N = 40 reproduced; finite-J O(J²) | a–c T; **d F**; post hoc T |
| E239 | N = 6 reproduced; statistics- and number-dependent geometry | a, c, d T; **b F** (t/K too small); post hoc T |
| E240 | Number- and permutation-conserving; Hamma model not reproduced (unread) | a T |
| E241–E242 | No L3/L4; selection = ordinary domains; matrix 89 rows (10/24/27/6/3/3/16); potentially original 9 | all T |

![QGC checks](../FIGURES/CLAUDE-DNUM-CP35_qgc.png)

## Errata

- **E-CP35-1:** C34 near-Nariai derivation corrected (sign of the x² term; integrand; meaning of W).
- **E-CP35-2:** CL-239 "selection is radiation-driven" withdrawn as a sufficient explanation.
- **E-CP35-3:** E222 production is about expected volume, not almost-sure survival.
- **E-CP35-4:** the CP34 per-domain FRW design (H34-3) is withdrawn; VO18 requires a matching prescription.

CP25–CP34 files are unchanged.

## Registered failures kept

**Registered failures:**
- E230a and E230b: tolerances too tight; the first post hoc run also had a code defect, now disclosed.
- E231c: finite-δ convergence slower than my tolerance.
- E232d and E232e: the decisive test and my direction prediction.
- E233a: box-size design defect.
- E238d: finite-coupling tolerance too tight.
- E239b: t/K = 100 too small.

**Weak passes and calibration problems:**
- E232 narrow-sink calibration: it perturbs walls by 6 %, so that run is supporting evidence only.
- E233b passes with low power (box too small).
- E237a passes only literally (coded as "no exact single domain").

See C35-5.

## Hypotheses

- **H35-1** falsified as registered.
- **H35-2** falsified above R_c.
- **H35-3** supported.
- **H35-4** not supported, for degenerate vacua in a common bath.
- **H35-5 and H35-6** hold in toy models only.
- **H35-7** stands.
- **New: H35-1b** — emission from excitations on the walls (OQ-145).
- **Open questions:** OQ-142 resolved; new OQ-145 to OQ-148.

## Literature status

Nothing was read; arXiv and doi.org are unreachable. L103 lists:
- Romańczukiewicz 2017 (principal-reported);
- Hamma et al. 2010;
- Konopka–Markopoulou–Severini 2008;
- Dolan–Jackiw 1974 and Kapusta (finite-temperature field theory);
- Langer / Linde (critical bubbles);
- Vilenkin and Ipser–Sikivie (domain-wall gravity);
- Zel'dovich–Kobzarev–Okun 1974;
- branching processes.

All are recalled.

## Readiness

- P02 > P03 > P01, unchanged.
- No CP35 item is added to "potentially original".
- Radiation-pressure selection is not claimed.
- The QGC originality audits belong to QGC.
- **No submission made or authorised. P01 and P02 private. No novelty claimed.**

## Reproducibility

Experiments in `CLAUDE/EXPERIMENTS/`:
- `E229_231_thermal_and_errata.py` (+ `_posthoc.py`)
- `E232_radiation_only_removal.py` (+ `E232_posthoc.py`, `E232_bound_modes.py`)
- `E233_234_2d_selection.py` (+ `E233_posthoc.py`)
- `E235_237_240_gravity_expansion.py`
- `E238_239_qgc_fragmentation.py` (+ `_posthoc.py`)
- `E241_242_qualification.py`
- Figures: `make_figures_cp35.py`

Data and tests:
- Data in `DATA/E229_231…json` through `DATA/E241_242…json`.
- Tests: `TESTS/test_cp35_regressions.py` (9); full suite 262 pass.
- Manifest: `CHECKPOINTS/CLAUDE-DNUM-CP35.md`.
