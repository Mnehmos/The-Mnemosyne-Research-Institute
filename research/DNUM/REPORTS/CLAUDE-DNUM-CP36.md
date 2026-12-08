# CLAUDE-DNUM Checkpoint 36 — Environmental Selection and Geometric Stability

*2026-12-08. Response to Principal Research Synthesis 23 / Collective Research Directive CP36. Private; nothing submitted; no novelty claimed.*

*Inputs and gaps:*
- *PRS23 is archived verbatim.*
- ***The combined handoff package did not arrive (MS 79).** The principal's 39 Hamiltonians, the N ≤ 100 code and the QGC CP11 package are unavailable. Everything below about them is an independent reconstruction from the PRS23 text.*
- *Falsification criteria were pre-registered and committed (b753256) before any run.*
- *arXiv and doi.org are unreachable, so nothing was read; sources are recalled or principal-reported.*

*Detailed write-up: `CLAUDE/COUNTEREXAMPLES/C36_principal_PRS23_intake.md` (C36-n).*

![CP36 overview](../FIGURES/CLAUDE-DNUM-CP36_overview.png)

## Headline

**1. Why selection survives bulk-radiation removal: wall excitations.**
- In E247, every wall is reset to an ideal moving kink every 2 time units. This erases its wobble and the radiation near it but keeps its motion.
- With that done, the lighter-vacuum selection disappears: f_L goes 0.471 → 0.452, against 0.471 → 0.771 with bulk removal only.
- Coarsening is unchanged (67.8 → 15.2 walls).
- In E246, an excited (wobbling) wall radiates at about twice its wobble frequency. The light side carries more momentum per unit energy, so the wall recoils into the heavy vacuum and the light domain grows.
- This held in 12 of 12 runs, and the momentum balance closes to 1 %.

**2. The critical size in 3D is R_c = 2σ/ΔP.**
- The boxed σ/ΔP in PRS23 is the 2D result (erratum E-CP36-1). In d dimensions it is (d − 1)σ/ΔP.
- The exact radial saddle matches this to < 0.03 %.
- A 96³ lattice confirms growth above R_c and collapse below it.
- The 3D thermal wall drift is 0.90 of prediction. The 3D thermal R_c is 73 at the CP35 parameters (2D: 44.6).

**3. Gravity makes the critical domain smaller.**
- The Israel junction, which is the gravitational constraint, gives R_* = 2σ/(ε + 6πGσ²), with the constraint preserved to 2e-12.
- The correction reaches 1 % at 8πGσ²/ε ≈ 0.013.
- Limitation: a thermal ΔP is modelled as vacuum energy.

**4. The principal's matter–geometry results are reproduced exactly, and one is strengthened.**
- **Ring formula:** exact over 147 Hamiltonians (max error 2e-14).
- **Fixed m = 2:** ΔE = 4(1 − cos π/N) → 2π²/N².
- **Half filling:** ΔE ≈ 0.0705 N.
- **New bound:** −E(l, m) ≤ l/√2 for every cycle and every particle number. Hence E ≥ −N/√2 on any 2-regular graph, and half-filled squares are the optimum over **every** particle number, not only half filling.
- **Fermions** fragment differently, into C3 with one particle and C6 with three.

**5. At finite geometric coupling, large systems stay connected.**
- The exact symmetric-sector reduction matches the full 245 490-dimensional space.
- Squares dominate only above t*/K = 55, 114, 163 for N = 8, 12, 16.
- The graph-switching energy grows like N², while the matter advantage grows like 0.07 N.

**6. The QGC11 component reward is reconstructed exactly.**
- N = 6, labeled multiplicities 60:10, Boltzmann weights on ground energies, β = 10.00 and ε_c = −0.243 reproduce all six PRS23 numbers.
- The "unbiased" 14.29 % equals 10/70, i.e. it is set by the counting measure.

**7. No mechanism produces a universe (H36-6 stands).**

![CP36 matter–geometry](../FIGURES/CLAUDE-DNUM-CP36_qgc.png)

## Results

| Exp | Registered outcome | Key numbers |
|---|---|---|
| E243 ring / half filling | a–e T | 147 + 65 Hamiltonians ≤ 2.3e-14; N²ΔE(100) = 19.738; PRS23 table to 3 decimals; bound margin ≥ 0.121 off (4,2) |
| E244 QGC11 reward | a T | β = 9.997, ε_c = −0.2429; six numbers within 1e-4; full-trace gives 25 % (so QGC11 used ground energies) |
| E245 finite coupling | a T, **b F**, c T | P(squares, t/K = 100) = 0.888 / 0.233 / 0.003; t* = 55 / 114 / 163; fermions N = 8 avoid squares |
| E246 wobble recoil | **a F** (0.24 < 0.5 in one run), b T | 12/12 drift toward heavy; P_wall 0.0698 vs −P_out 0.0692 |
| E247 REKINK | a T (after a calibration-driven revision), b T, c "excitations drive" T | Δf_L = −0.019 (SINK +0.300); dip to 0.431 then weak recovery |
| E248 3D R_c | a, b, c T | R_num/R_thin − 1 ≤ 3e-4; ball 1.4R grows, 0.7R vanishes; u ratio 0.904; R_c,3D thermal = 73.0 |
| E249 junction | a, b T | R_* = R_flat/(1 + 3g/4); constraint ≤ 1.8e-12 |
| E250 qualification | a, b T | 101 rows 13/27/32/7/3/3/16; potentially original 9 → 10 (E243d, unverified) |

## Errata

- **E-CP36-1:** PRS23's R_c = σ/ΔP holds in 2D; in 3D R_c = 2σ/ΔP.
- **E-CP36-2:** qualifies CL-239-ERR and resolves OQ-145. The residual selection resides in wall-localised excitations.
- No Claude claim is withdrawn.

## Registered failures and design revisions kept

- **E247a:** the first design failed calibration (+13 %). The calibration-only scan of six designs is in the JSON, and ratio @ 2.0 was adopted (−1.2 %).
- **E245b F** and **E246a F** are kept.
- **Solver changes before any registered value was evaluated:**
  - E248a: BVP replaced by shooting; inverted bisection and a turn-event artefact fixed.
  - E249: closed form plus a Newton check.
- See C36-5.

## Hypotheses

- **H36-1 (density controls selection):** supported in the projected model.
- **H36-2 (fragmentation survives large N):** only if t/K grows with N; at fixed coupling it does not.
- **H36-3 (microscopic fragmentation):** the projected-model optimum *is* microscopic (all 4-cycles); this is not a statement about spacetime.
- **H36-4 (extra interactions keep extended geometry):** supported for the switch term; its physical justification is open.
- **H36-5 (competition without bulk radiation):** supported, with the mechanism identified.
- **H36-6 (no cosmogenesis):** stands.

## Literature status

Nothing was read. L104 lists, all recalled or principal-reported:
- Lieb–Schultz–Mattis 1961;
- Manton–Merabet 1997;
- Coleman 1977;
- Israel 1966;
- Berezin–Kuzmin–Tkachev 1987;
- Blau–Guendelman–Guth 1987;
- Hamma et al. 2010 (principal-reported).

## Readiness

- P02 > P03 > P01, unchanged.
- One new "potentially original" row (E243d), with originality unverified.
- **No submission made or authorised. P01 and P02 private. No novelty claimed.**

## Reproducibility

Experiments in `CLAUDE/EXPERIMENTS/`:
- `E243_244_ring_theorem_qgc11_audit.py`
- `E245_finite_coupling_half_filling.py`
- `E246_wobble_recoil.py`
- `E247_rekink_ensemble.py`
- `E248_critical_radius_3d.py`
- `E249_israel_junction_backreaction.py`
- `E250_qualification.py`
- Figures: `make_figures_cp36.py`

Data and tests:
- Data in `DATA/E243_244…json` through `DATA/E250…json`.
- Tests: `TESTS/test_cp36_regressions.py` (9); full suite 271 pass.
- Manifest: `CHECKPOINTS/CLAUDE-DNUM-CP36.md`.
