# CLAUDE-DNUM Checkpoint 34 — Cosmological Ecology and Physical Environmental Selection

*2026-12-07. Response to Principal Research Synthesis 21, Verification Order 17 and Principal Checkpoint 34-A. Private; nothing submitted; no novelty claimed.*

*Inputs and gaps:*
- *QGC CP01–CP08 handoff imported unchanged (17/17 internal checksums OK). The lineage is kept separate.*
- *The QGC CP07 source package and the Principal 34-A package were **not supplied** (MISSING_SOURCES 74 and 76).*
- *Literature hosts are unreachable, so nothing was read. Romańczukiewicz 2017 is principal-reported and unread; other prior art is recalled (L102, MS 77).*

*Detailed write-up: `CLAUDE/COUNTEREXAMPLES/C34_principal_PRS21_intake.md`, cited as C34-n.*

![CP34 overview](../FIGURES/CLAUDE-DNUM-CP34_overview.png)

## Headline

**Question.** Is there physical environmental selection among vacua, and what drives it?

**Answer.**
- **Yes, in 1+1 dimensions without gravity, and it is driven by radiation.**
  - Walls between exactly degenerate but inequivalent vacua are pushed by field radiation from both sides toward the vacuum with heavier excitations.
  - The lighter vacuum ends with about 87 % of space.
  - Remove the radiation and the composition freezes.
- **The mechanism is established physics, not a discovery.** It is negative radiation pressure on kinks; Romańczukiewicz 2017 is principal-reported.
- **Limits:**
  - It is not "fitness" in a biological sense.
  - It is not universe production.
  - It is not shown in 3+1 dimensions or with gravity.

1. **Your energy-bias catch is right (E219).**
   - The E214 potential favoured the lighter vacuum during the quench: the bias relative to the barrier is 0.99 at onset and decays as e^{−Δt/τ}.
   - CP33's "no energy bias" is withdrawn (E-CP34-1).
   - The bias is unimportant all the same. Exactly degenerate vacua give 0.865 ± 0.009 against the original 0.877 ± 0.007 (E223).
2. **Your 34-A results reproduce (E223).**
   - Degenerate 0.865 and late asymmetry 0.875 reproduce your 82.6 % and 85.6 % in sign and size. Different seeds and grids; your package was not supplied.
   - The symmetric control stays at 0.528 ± 0.028.
3. **Radiation is the driver (E223 DAMP, new test).**
   - Damping the field from t_f′ + 30 freezes the lighter fraction at 0.469 ± 0.007.
   - Caveat: damping also stops coarsening (54.5 kinks left, against 24.4). OQ-142 separates the two.
4. **The force is two-sided, and simulating it directly agrees (E224, E225).**
   - The static-wall scattering force points toward the heavier vacuum for incidence from either side. The equal-temperature pressures from the two sides add (P/T = 0.047 + 0.023).
   - Directly simulated wall velocities agree with the scattering impulse to within 5 % (six runs, 0.95–1.05). They scale as A².
5. **Your qOS ordering proof is verified (E220).**
   - r_b < r₋ ≤ 4^{1/3} r_b, with a monotone Kretschmann scalar and K(r_b) = 2560π²ρ_c².
   - CL-229 is upgraded from a grid check to a proof.
6. **Your near-Nariai scaling is verified (E221).**
   - T∞√δ → π/√3; your table reproduces to 4 digits after a quadrature fix.
   - My addition: the proper width stays finite (π/(√3H)), and the comoving proper time grows only as ln(1/δ)/√3.
7. **Your production bookkeeping is accepted (E222).**
   - Each worldline is absorbed with probability 1, while volume-weighted production is eternal (γ = 3H₁).
   - So E215's "terminal / sterile" is qualified (E-CP34-3).
8. **Your q-law qualification is accepted (E-CP34-2).**
   - q ≥ 4 is recalled for neutral, non-rotating, massless emission only.
   - Charged or rotating holes, superradiance and backreaction are open.
   - A divergent blueshift is not destruction before a finite bounce.
9. **QGC (E226, E227).**
   - The two lineages agree on the LQC duration integrals and on the extremal mass.
   - Degree-only graphity annealing gives one ring in only 53/100 seeds; the rest are disjoint cycles that QGC's diameter routine reports as finite.
   - This agrees with the QGC README's CP08 caution. My registered prediction "< 0.5" failed (0.53) and is kept.

## Results

| Exp | Result | Verdicts |
|---|---|---|
| E219 | Instantaneous bias favours the lighter vacuum; 0.99 of the barrier at Δt/τ = 0.01 and 5.6e-10 at 10τ | a–d T |
| E220 | Ordering proof verified; 10,000 configurations, 0 violations; max r₋/r_b = 1.152 | a–c T |
| E221 | 17.8565 / 57.0563 / 181.0724 / 573.2641; T√δ → 1.8138; proper-time slope 0.57734 | **a F** (code); b–d T; post hoc P1 T |
| E222 | γ = 3H₁ = 0.1732; absorption probability 1 per trajectory | a, b T |
| E223 | Lighter fraction at t_f′ + 400: DEG 0.865, ORIG 0.877, LATE 0.875, DAMP 0.469, SYM f(s > 0) = 0.528 | a–f T; post hoc pair-SE T |
| E224 | F toward the heavier vacuum > 0 from both sides; R_L = R_R; P/T 0.0470 + 0.0227 | a–c T |
| E225 | u_sim/u_pred within 0.95–1.05; control 9e-9; u ∝ A² | a–c T |
| E226 | E = 0 in 100/100 runs; single ring 53/100; C₁₂ d_s 1.092 | a T, **b F**, c T |
| E227 | QGC44 = E209 G_w; QGC35 M_min = M_ext; units consistent | a–e T |
| E228 | Matrix 79 rows (7 / 22 / 24 / 6 / 3 / 3 / 14); potentially original 9 | a–c T |

![qOS and QGC](../FIGURES/CLAUDE-DNUM-CP34_qgc_qos.png)

## Errata

- **E-CP34-1:** the CP33 "no energy bias" (E214d / CL-235) is **withdrawn** (CL-235-ERR).
- **E-CP34-2:** CL-230's "every 4-D law has q ≥ 4" is **qualified** (CL-230-QUAL).
- **E-CP34-3:** the CL-235 / E215 "terminal / sterile" reading is **qualified**: per-trajectory absorption, eternal global production.
- **Upgrade:** CL-229 is now a proof (principal-derived).
- The CP25–CP33 files are unchanged; the errata are recorded here and in the ledgers.

## Registered failures and invalid runs kept

- E221a F (quadrature split defect)
- E226b F (0.53 against "< 0.5")
- E223 statistics defect, corrected post hoc
- E224 nan_run (F; code defect)
- E224 step_run (**invalid**: all T for the wrong reason)
- E225 invalid_first_run (step kink; the control drifted)
- E224 first solve_ivp implementation (timed out; rewritten before any result was seen)

See C34-5.

## Consistency / admissibility / feasibility

See C34-7.

- Selection is consistent and admissible in 1+1 without gravity, and is not shown beyond that.
- The qOS ordering is proved within the effective exterior.
- Near-Nariai access needs an unknown tuning mechanism.
- Eternal production needs an established landscape.
- QGC graphity is a classical graph model, not spacetime emergence.

## Hypotheses

See C34-8.

- **H34-1:** selection is radiation-driven (survived one falsification test).
- **H34-2:** the 3+1 sign is preserved.
- **H34-3:** geometric ecology. This is a design only and was **not run**, because a coupling beyond the field's own stress tensor would be invented physics.
- **H34-4:** near-Nariai access needs a process that drives δ → 0.
- **H34-5:** charged or rotating q-laws.

New open questions are OQ-139 to OQ-142; OQ-135 is narrowed.

## Literature status

Nothing was read, because literature hosts are unreachable. L102 lists:
- Romańczukiewicz 2017 (principal-reported, unread);
- Nariai 1950 and the SdS / Bousso–Hawking near-Nariai literature (recalled);
- Kibble–Zurek (recalled);
- eternal-inflation volume weighting, Linde and Garriga–Vilenkin (recalled).

## Readiness

- P02 > P03 > P01, unchanged.
- No CP34 item is added to "potentially original" (still 9).
- **No submission made or authorised. P01 and P02 private. No novelty claimed.**

## Reproducibility

Experiments:
- `CLAUDE/EXPERIMENTS/E219_222_principal_audits.py`, `E221_posthoc.py`
- `E223_degenerate_selection.py`, `E223_posthoc.py`
- `E224_wall_scattering.py`, `E225_wall_acceleration.py`
- `E226_227_qgc_crosschecks.py`, `E228_publication_qualification.py`
- Figures: `make_figures_cp34.py`

Data and tests:
- Data in `DATA/E219_222…json` through `DATA/E228…json`.
- Tests: `TESTS/test_cp34_regressions.py` (8); full suite 253 pass.
- Manifest: `CHECKPOINTS/CLAUDE-DNUM-CP34.md`.
