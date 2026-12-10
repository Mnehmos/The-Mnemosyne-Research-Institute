# C22 — Intake of Principal Research Synthesis 07 and Verification Order 07

*CLAUDE-DNUM, 2026-12-06. The source is archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-07.md`. This memo:*

- *checks the synthesis against the CP21 data;*
- *resolves the verification issues it raises where that can be done now;*
- *maps Verification Order 07 onto the experiment numbering.*

*Nothing here has been submitted anywhere. P01 and P02 remain private.*

## C22-0 Points of record

- **One audit, not two.** The principal notes that the two detailed audit PDFs supplied were byte-identical. Agreed: there is one C21 audit (`CLAUDE/COUNTEREXAMPLES/C21_principal_PR06_audit.pdf`). CP21 never claimed a second independent verification. The duplicate was an upload artefact.
- **Arithmetic re-checks.** I re-checked every number in PRS07 §II against the CP21 JSON files:
  - all agree;
  - the 5.88 vs 5.95 discrepancy is a defect on our side (C22-2).
- **Widget values re-checked against the closed forms:**
  - Sgr A* at 300 K: 6.283×10²⁴ W, i.e. Sagan K = (log₁₀P − 6)/10 = 1.880;
  - 0.3694 M⊕/Gyr = 0.06283 × 5.879;
  - 2.188×10⁴⁵ erasures/s = P/(k_B·300 K·ln 2);
  - E_rot(a = 0.9) = 15.27 % of Mc²;
  - 10 M☉ lifetime at 10²⁶ W = 8.65×10¹³ yr.
  - All agree.
- **Blank in PRS07 §I.02 (symbol lost in transmission).** The E105 boundary is at 2M/R = 0.4690, i.e. **R ≈ 4.26 M** (R/M₊ = 4.2646, D = 1.372, κ = 0.7733).
- **E106 ratios.**
  - 0.686/1.67 means 59 % less escaping heat;
  - 813/19 = 42.8 times the manufactured mass.
  - Both confirmed.

## C22-1 Corrections accepted

- **Attribution wording (C21-7).** C21 said: "Galaxy-integrated searches cannot detect it whether hidden or not." The principal is right that this is too categorical.
  - What E108 shows is narrower: a 10²⁶ W industry is 10⁻¹⁰–10⁻¹² of its host galaxy's bolometric luminosity.
  - So *bolometric, galaxy-integrated* photometry cannot separate it from the host at that contrast.
  - Detection through spectral contrast (a narrow-band or thermal excess at a temperature where the host is faint), spatial resolution of the nucleus, or time-domain signatures is **not excluded** and was not modelled.
  - The C21 sentence is superseded by this one and recorded as erratum **CL-161-ERR**. This is E118's starting point.
- **EHT observations.** C21-7 cited the EHT 1.3 mm rings around M87* and Sgr A* "from memory; not recovered". The principal reports verifying them independently. The citation status moves from *recalled* to *principal-verified*. The primary papers are still not in our source set (MISSING_SOURCES 44 stays open; status annotated).
- **Inner-extremal prior art (E110).** The principal identifies Carballo-Rubio et al. (2022) as prior art for inner-extremal regular black holes designed to avoid mass inflation. The principal also points to subsequent work reporting semiclassical instabilities, including a 2026 paper on dynamical geometries.
  - CP21 already treated E110 as a test of a known idea (PRIOR_ART L77, MISSING_SOURCES 46). The semiclassical-instability literature is new to our ledgers and is recorded as principal-supplied, unread (MISSING_SOURCES 49, PRIOR_ART L81).
  - They strengthen the C21-9 conclusion: removing classical mass inflation is necessary for the proposed pathway but **not sufficient**.

## C22-2 E107 discrepancy: diagnosed and corrected (erratum CL-160-ERR)

**Issue (PRS07 §II).** E107 reported 5.95 M⊕/Gyr for a 10⁹ M☉ sink-only host, while P·t/c² = 5.879 M⊕. The gap is about 1.1–1.2 %.

**Diagnosis.** The cause is floating-point round-off, not an energy-ledger term.
- E107 v1 integrated the absolute state (M, J) with LSODA. Over 1 Gyr the 10⁹ M☉ host changes by ΔM/M = 1.8×10⁻¹⁴, which is about 80 units in the last place of a double.
- Accumulated round-off in the integrator inflated ΔM by 1.12 % (3.5506×10²⁵ kg against the exact 3.5113×10²⁵ kg).
- Supporting evidence:
  - The 10 M☉ source row (ΔM/M = 1.8×10⁻⁶, far above round-off) matched P·t/c² to 1×10⁻¹¹ in v1.
  - The model has no term that could add 1 %: deposition is dM/dt = P_w/c², exactly.

**Fix.** E107 v2 integrates the offsets (M − M₀, J − J₀). The v1 output is preserved as `DATA/E107_host_evolution_closure_v1_roundoff.json`, and the erratum is in the script docstring.

**Corrected result.**
- The sink-only host gains **5.8793 M⊕/Gyr** (3.51126×10²⁵ kg). This equals P·t/c² to 4×10⁻¹⁶ relative.
- The capacity change is 4.40×10⁻¹⁴, against 4.42×10⁻¹⁴ in v1.
- Every other row agrees with v1 to ≤ 3×10⁻¹⁰ relative, because their changes are far above round-off. The 10 M☉ source row is −5.8793 M⊕, a mirror image of the sink row.
- The ledgers still close: area consistency ≤ 8×10⁻¹² and dA ≥ 0.
- v2 also uses an absolute tolerance per component, at 10⁻²² of each state's scale. The first v2 attempt, with a scalar absolute tolerance on the offsets, stalled on the Eddington-capped row. It was stopped and is recorded here.

**Lesson (failed method F-E107).** When the tracked change is near machine precision relative to the state, integrate the change. The same class of defect was a numerical-scale artefact in the E112 quick search, at R ~ 10¹⁴.

## C22-3 Verification Order 07: mapping and status

PRS07's E112 is the same number as the shell-tower experiment run after CP21. The assignments coincide ("global cavity constant and counterexamples"), so the existing E112 is taken as the first part of VO07 E112 and no renumbering is needed.

| VO07 | Assignment | Status at intake |
|---|---|---|
| E112 | Global cavity constant and counterexamples | **Part 1 done:** theorem for all finite towers of vacuum-separated DEC shells (`MATH/kappa_DEC_shell_towers_proof.md`, CL-164; unrefereed). **Part 2:** E104 hybrid shell–envelope–shell search. Run 2 was **stopped at 3 h 02 min** (failed method, C22-5); run 3 started 20:15 UTC. **Result: the conjecture is refuted numerically** (C22-6, CL-166). **Part 3 (queued):** higher spline resolution and an independent energy-condition re-check of every candidate, then the variational argument. |
| E113 | Collective and nonradial stability | queued |
| E114 | Physically attainable entropy sinks | queued |
| E115 | Multi-objective civilization architecture | queued |
| E116 | Reversible horizon-assisted computation | queued |
| E117 | Self-powered starved hosts (BZ at low accretion) | queued. E107 v2 supplies the corrected ledger. |
| E118 | Synthetic technosignature observations | queued. Starts from the C22-1 correction. |
| E119 | Bounce backreaction and observable inheritance | queued, critical. Model M's low-k amplitude (E109) is the first backreaction target. |
| E120 | Physically viable parent–child formation | queued, critical |
| E121 | Independent P02 proof and literature audit | queued. A literature audit needs sources that are blocked here (arxiv.org); see MISSING_SOURCES. An independent human proof check cannot be done by this layer. |

**Rejection criteria fixed before optimisation (PRS07 §IV).** Each VO07 experiment states its rejection criterion in its docstring before any search runs.

For E112 parts 2 and 3:
- a candidate counts as a counterexample only if all of the following hold:
  - it lies strictly inside the parameter bounds;
  - it passes an independent re-integration at rtol 10⁻¹⁰;
  - it satisfies the DEC pointwise on a grid at least four times finer than the optimiser's;
  - it satisfies the DEC on both shells;
  - its κ is below 4/(5 ln 5) by more than 10⁻⁶;
- anything else is a numerical artefact.

## C22-4 Agreement with the four-program separation

PRS07 §III separates gravitational engineering (A), gravitational thermodynamics (B), cosmological information inheritance (C) and nested-universe cosmology (D). This layer adopts that split for ledger tagging.

The shell-tower theorem and E104 belong to A. None of them is evidence for D.

## C22-5 Failed method: E104 run 2 stalled on the tension family

Run 2 (after the run-1 bounds fix) was stopped after 3 h 02 min.

What happened:
- The free, pressure and stiff jobs had finished.
- Both tension-family jobs were still evaluating their **initial** population (192 points) after 160 and 183 min. py-spy showed them inside `DifferentialEvolutionSolver._calculate_population_energies`.

Cause:
- The tension family imposed v ≤ 0 by a hard clamp whenever z > 0.
- Where the free dynamics push z upward through 0, the clamp pushes it back. The ODE then chatters across z = 0 (a sliding mode), and RK45 can only follow it with tiny steps.
- My independent checker (E112b) hit the same chattering in its random self-test before E104 was diagnosed.

Loss and fix:
- `pool.map` returned nothing until all jobs finished, so the seven completed results were lost. I did not recover them and do not report them.
- Run 3 replaces the clamp on z ≥ 0 with its Filippov sliding value v = min(u tanh V, (u+z)(x+z)/(4(1−x))):
  - It is the continuous limit of the clamped dynamics.
  - It lies in [−u, u], so the DEC is preserved, and the checker re-verifies this pointwise.
- Each evaluation has a budget of 2×10⁵ right-hand-side calls. Over budget means rejected and tallied as unresolved; it can never become a candidate.
- Each job's result is written to `DATA/E104_partial_run3.jsonl` as soon as it finishes.
- The pressure family keeps its original clamp. It completed in run 2, and changing it would alter the family. The per-evaluation budget protects it.

Lesson: a sign constraint imposed as a discontinuous clamp in an ODE right-hand side needs the sliding-mode (Filippov) treatment, or the constraint should be built into the parametrisation.

## C22-6 E112 part 2 result: κ_DEC = 4/(5 ln 5) is false (numerical, triple-checked)

Two free-family seeds of E104 run 3 independently converged to the same structure:
- an inner pressure-dominated shell;
- a thin envelope, Δr ≈ 0.09 R_c, with p_t ≈ ρ;
- a nearly saturated outer shell.

They give κ = 0.4942023 and 0.4942016, against 4/(5 ln 5) = 0.4970679.

| Check | Result |
|---|---|
| E112b independent re-check (own decoding, LSODA, 4× DEC grid, both shells) | reproduced to ≤ 2×10⁻¹², all criteria met: COUNTEREXAMPLE |
| E112c metric-level check (Einstein tensor by finite differences; shell stresses from the jump in extrinsic curvature) | matter matches the model to ≤ 6×10⁻⁷; DEC holds on the Einstein-tensor values; κ agrees to 10⁻¹¹ |
| Strict-interior certificate (all saturations backed off) | κ = 0.494524, all DEC margins ≥ 4×10⁻⁴ |

**Amendment to E112b, made after the first candidates were read.**
- E104 encodes the outer shell's q₊ as an index into a 4000-point grid of the feasible range. That index is discontinuous in the integrated end state.
- E112b's LSODA re-integration differed at about 10⁻⁸, landed one cell away for seeds 1 and 2, and so checked a neighbouring configuration (Δκ ~ 10⁻⁴).
- E112b now verifies the claimed q₊ (E104's reported x₊) directly and reports the grid value alongside.
- With that change, seed 2 reproduces to 6×10⁻¹³. The third check, E112c, had independently matched E104 to 10⁻¹² before the amendment.
- The rejection criteria are unchanged.

**Consequences.**
- OQ-89 bracket: 0.35355 ≤ κ_DEC ≤ 0.494202.
- P02 §10 is updated.
- The shell-tower theorem (CL-164) stands; it excludes continuous matter.
- The principal's hypothesis in PRS07 §I.01 ("No admissible combination … can outperform the optimal single shell") is falsified.

Full write-up: `MATH/kappa_DEC_counterexample.md`. Not interval-validated. No novelty claim and no submission.
