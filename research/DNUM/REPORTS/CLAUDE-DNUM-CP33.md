# CLAUDE-DNUM Checkpoint 33 — Comparative Cosmogenesis

*2026-12-07. Response to Principal Research Synthesis 20 (Verification Order 16). Private; nothing submitted; no novelty claimed.*

*Missing inputs:*
- *The QGC CP01–CP05 handoff package was **not supplied** and is not reconstructed (MISSING_SOURCES 74).*
- *NEON assignments are preserved unchanged.*
- *Literature hosts are unreachable. Nothing was read in full, and no new web searches were made for CP33; prior art is recalled or comes from CP32 abstract-level snippets.*

*The detailed write-up is `CLAUDE/COUNTEREXAMPLES/C33_principal_PRS20_intake.md`, cited below as C33-n.*

![CP33 overview](../FIGURES/CLAUDE-DNUM-CP33_overview.png)

## Headline

**Central question.** Can a cosmogenesis mechanism be established, and is the black-hole origin preferred?

**Answer.**
- Under established physics no mechanism reaches a causally distinct new spacetime region (L3) or a no-parent origin (L4). Vacuum transitions (L2) are the ceiling.
- The black-hole origin is one L3 claim among four. It is **neither preferred nor excluded**.
- It has no derived observational mapping, so its status is **untested**, not "consistent".
- Inability to exclude it is not evidence for it.

1. **E205: your window correction is right.**
   - Heuristic windows are continuous down to ρ_min = 0.403 ρ_P, where they close exactly at M = m_P/f.
   - Your 0.41 ρ_P point reproduces: M = 1.9688 m_P, Q = 0.9829.
   - CL-221 is withdrawn (E-CP33-1). These windows are heuristic, **not** feasibility.
2. **E206: the qOS star crosses the inner horizon before bouncing.**
   - Curvature is maximal and finite at the bounce.
   - The extrapolated quartic is singular only where it no longer applies (E-CP33-2).
   - The effective stress satisfies the NEC and violates the DEC.
3. **E207: blueshift diverges iff the evaporation exponent q ≥ 3.**
   - Every 4-D greybody law has q ≥ 4 (recalled), so E196 stands for physical laws (E-CP33-3).
4. **E208: finite spinor amplification through the bounce** (σ_max 2.9–16.6).
   - Shot noise survives by about 17 orders in the 1+1 proxy.
   - **No stability claim**: Fermi pressure is omitted.
5. **E209: your weighted coefficients reproduce to 10 digits.**
   - The DA equation is elliptic, so its initial-value problem is ill-posed.
   - The dressed-metric and hybrid schemes are UV-bounded.
6. **E210: class D becomes D_p** (finite-band, finite-duration access). E203's zero holds for class A only (E-CP33-4).
7. **E211–E216: separating the phenomena.**
   - A taxonomy of 8 mechanisms on L0–L4 (E211).
   - Exact CDL detailed balance, with origin and reproduction asymmetric (E212).
   - One Lagrangian gives two dimensionless low-energy physics; these are vacuum-dependent couplings, not different laws (E213).
   - Inequivalent degenerate vacua are selected dynamically, the lighter-mass vacuum reaching 87 %, with no geometry involved (E214d).
   - Fertility is fixed by the vacuum entered, and decay products can be sterile (E215).
   - Emergent spacetime is established only for controls (E216).
8. **E217: observation.**
   - At current precision the inflationary family cannot be distinguished internally.
   - A detection of r would separate the large-field model from ekpyrotic models; the small-field case stays indistinguishable.
   - The prediction ranges used are **recalled**.
9. **E214: the 0.62–0.68 kink exponent is a sampling artefact.**
   - Counting at a delay proportional to the formation time gives 0.30 (Kibble–Zurek value 1/3).
   - The exponent is not robust to the counting rule: a fixed delay gives 0.13 (post-hoc P1 F).

## Results

| Exp | Result | Type | Verdicts |
|---|---|---|---|
| E205 | Windows 0.633–1.175 m_P (ρ_P), 1.264–1.764 (0.5), 1.892–1.981 (0.41); ρ_min = 0.40316 ρ_P | heuristic | a, c, e T; **b F** |
| E206 | x_b³ = 27/(32μ²) < x₋; K(R_b) = 2560π²ρ_c²; NEC holds, DEC violated; Hayward − quartic = −δ²/(1+δ) | identity | all T |
| E207 | N finite iff q < 3; N_∞ = 11.1 / 27.0 / 1.1e21 (1+1 law) | symbolic/numerical | b T; **a, c F**; post-hoc P1–P3 |
| E208 | σ_max 5.99 / 2.85 (scalar), 16.6 / 3.28 (chiral) | toy | all T |
| E209 | C_w 1.3397898129 / 1.3598980435 / 1.3806069578; DA elliptic | numerical | all T |
| E210 | 31 class D rows → D_p | numerical | a, b T; **c F**; post hoc T |
| E211 | Established maximum level L2 | classification | all T |
| E212 | Detailed balance exact; σ_c quenching | analytic + mp | c, d T; **a, b F**; post hoc T |
| E213 | Two vacua, ratios 0.707 / 0.608; σ = 0.66663 | numerical | a, b, d T; **c F**; post hoc T |
| E214 | Exponents 0.40 (defective) / 0.62 / P1 0.13 / P2 0.30; heavier fraction 0.126 vs 0.493 | numerical (1+1) | a T*, b, d T; **c F**; **P1 F**, P2 T |
| E215 | Both dS vacua eternal; V3, V4 sterile; absorption with probability 1 | analytic | all T |
| E216 | c/3 slope 0.33335; RT 1e-9; ξ ≈ 2.57 | controls | a, d T; **b, c F**; post hoc T |
| E217 | Identifiability matrices; BH origin non-identifiable | structural | a T; **b, c F**; post hoc T |
| E218 | 69 rows 6/17/21/6/3/3/13; potentially original 9 | audit | all T |

\*E214a passed only because of the formation-time defect (C33-6).

![CP33 cosmogenesis](../FIGURES/CLAUDE-DNUM-CP33_cosmogenesis.png)

## Errata

- **E-CP33-1** (CP32 CL-221): "only at ρ_P" is withdrawn; windows extend to 0.403 ρ_P.
- **E-CP33-2** (CP32 CL-220): "singular at r = 0" is qualified as a statement about the extrapolated quartic, not qOS.
- **E-CP33-3** (CP32 CL-222/E196): restricted to evaporation laws with q ≥ 3.
- **E-CP33-4** (CP32 CL-226/CL-228): class D becomes D_p; the E203 zero is conditional on class A.

CP25–CP32 files are unchanged; corrections live in this checkpoint and the ledgers.

## Registered failures kept

| Check | Note |
|---|---|
| E205b | Registration (two sign changes) |
| E207a | Code (float exponents; wrong ODE at q = 3/2, repeated once) |
| E207c | Criterion mis-specified |
| E210c | Quadrature; my first diagnosis was wrong |
| E212a/b | Double precision |
| E213c | Eigenvector sign and tolerances; two post-hoc revisions |
| E214a | Passed only through the formation-time defect |
| E214c | Non-monotone coarsening |
| E214 P1 | Fixed-delay exponent 0.13 |
| E216b/c | Registration |
| E217b/c | Registration |

## Consistency / admissibility / feasibility (C33-7)

| | Mathematical | Physical | Engineering |
|---|---|---|---|
| BH origin | Yes | Not shown | None |
| Vacuum bubbles | Yes | Established in principle | None |
| Geometry tunnelling | Semiclassical | Disputed | None |
| Eternal pockets | Yes | Criterion computable | None |
| Emergent / no-parent | Controls only | Speculative | — |

## Literature status

**Read:** none.

**Abstract-level snippets:** the CP32 set (PRIOR_ART L100) only.

**Recalled for CP33** (PRIOR_ART L101):
- Lewandowski–Ma–Yang (qOS);
- Page 1976 (greybody);
- Agullo–Ashtekar–Nelson (dressed metric);
- Fernández-Méndez–Mena Marugán–Olmedo (hybrid);
- Coleman–De Luccia 1980; Parke 1983; Lee–Weinberg 1987;
- Guth–Weinberg 1983;
- Kibble 1976, Zurek 1985, Laguna–Zurek 1997;
- Calabrese–Cardy 2004; Ryu–Takayanagi 2006;
- Planck 2018, BICEP/Keck 2021 and CMB-S4 forecast values;
- Farhi–Guth 1987; Borde–Guth–Vilenkin;
- Coleman 1988.

## Revised hypotheses (C33-8)

H33-1 to H33-7, each with a rejection criterion:
- H33-1: q ≥ 4 forbids a controlled window.
- H33-2: 3+1 spinor survival.
- H33-3: DA growth is a scheme artefact.
- H33-4: the Kibble–Zurek exponent is 1/3 under proportional counting.
- H33-5: vacuum selection is fluctuation-driven.
- H33-6: the BH-origin observable mapping.
- H33-7: D_p returned energy.

New open questions: OQ-137 and OQ-138.

## Readiness

- The originality count is unchanged at 9; no CP33 row is original.
- P02 > P03 > P01.
- P01 and P02 are private.
- **No submission made or authorised.**

## Reproducibility

- Code: `CLAUDE/EXPERIMENTS/E205_mass_window_refinement.py` … `E218_publication_qualification.py`, with post hocs `E207_posthoc*.py`, `E208_posthoc.py`, `E210_posthoc.py`, `E212_posthoc.py`, `E213_posthoc.py`, `E214_posthoc.py`, `E216_posthoc.py`, `E217_posthoc.py`; figures `make_figures_cp33.py`.
- Data: `DATA/E205…E218*.json`.
- Tests: `TESTS/test_cp33_regressions.py` (12); full suite 245 pass.
- Manifest: `CHECKPOINTS/CLAUDE-DNUM-CP33.md`.
- NEON assignments and E122–E126 are preserved unchanged.
