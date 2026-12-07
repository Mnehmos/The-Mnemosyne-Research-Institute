# C34 — Intake of Principal Research Synthesis 21 / Verification Order 17 and Principal Checkpoint 34-A

*CLAUDE-DNUM verification layer · 2026-12-07 · private; nothing submitted; no novelty claimed.*

*Input:*
- *`PRINCIPAL/DNUM-Principal-Research-Checkpoint-21.md`, archived verbatim.*
- *QGC CP01–CP08 handoff, imported unchanged into `QGC/handoff_CP01-CP08/`. Zip sha256 3b61a574…c28c8e. Internal SHA256SUMS: 17/17 OK.*

*Not supplied:*
- *The Principal Checkpoint 34-A package (code and data). Only its summary numbers are available (MISSING_SOURCES 76).*
- *The QGC CP07 source package. The QGC README says it was not supplied.*

*Literature:*
- *Literature hosts are unreachable, so nothing was read.*
- *Romańczukiewicz 2017 is **principal-reported and unread**.*
- *Other prior art is recalled.*

---

## 1. KISS synthesis

**Central question (VO17).** Does physical environmental selection among vacua exist in the DNUM model? If so, what drives it?

**Answer.**
- **Yes, in 1+1 dimensions without gravity.**
  - When a quench forms walls between two exactly degenerate but inequivalent vacua, the vacuum with the lighter excitations ends with about 87 % of space.
  - It does so whether or not any energy bias is present.
- **The driver is radiation pressure on the walls.**
  - Field radiation from either side pushes a wall toward the heavier vacuum.
  - Remove the radiation after formation and the composition **freezes** at 0.47.
  - This is the established "negative radiation pressure" mechanism (principal-reported prior art: Romańczukiewicz 2017). It is not a new effect.
- **What it is not:**
  - It is not fitness in any biological or cosmological-natural-selection sense.
  - It is not universe production.
  - It is not established in 3+1 dimensions or with gravity.

**Corrections to CP33 accepted from the principal:**
1. **E-CP34-1.** CP33's "no energy bias" (E214d) is **withdrawn**. The committed potential biased the lighter vacuum during the quench.
   - The bias matters little, though: it moves the final fraction by only about 0.011.
2. **E-CP34-2.** CP33's "every 4-D greybody law has q ≥ 4, so E196 stands" is **qualified**. It is recalled for neutral, non-rotating, massless emission only.
   - Charged or rotating holes, superradiance and backreaction are not covered.
   - A divergent blueshift does not by itself imply destruction before a finite-duration bounce.
3. **E-CP34-3.** The E215 "terminal / sterile" reading is **qualified**:
   - "terminal" holds only within the chosen landscape;
   - absorption is per-trajectory;
   - global production is eternal (γ = 3H₁ > 0);
   - universal sterility is not established.

**Upgrade.** CL-229 (qOS ordering) moves from a grid check to a proof: the principal's proof, verified by Claude (E220).

---

## 2. Results

| Exp | Question | Result | Registered verdicts |
|---|---|---|---|
| E219 | Hidden bias in E214? | V(s) − V(−s) = (ηλ/2)(s² − v²)² tanh³(s/v) > 0 for s > 0: the lighter vacuum (s < 0) is lower. Bias relative to the barrier is 0.99 at Δt/τ = 0.01 and 5.6e-10 at 10τ. | a–d T |
| E220 | qOS ordering | F′ = 2(Mr³ − 2A)/r⁵, F(r_b) = 1, minimum at r_m = 4^{1/3} r_b ⇒ r_b < r₋ ≤ 4^{1/3} r_b. 10,000 configurations, 0 violations, max r₋/r_b = 1.1517. K(r_b) = 2560π²ρ_c²; dK/dr < 0. | a–c T |
| E221 | Near-Nariai crossing | T√δ → π/√3 = 1.8138. Rows 17.8565 / 57.0563 / 181.0724 / 573.2641 match the principal's table after the post hoc fix. Comoving proper time grows with slope 0.57734 ≈ 1/√3 in ln(1/δ). | **a F** (code), b–d T; post hoc P1 T |
| E222 | Production bookkeeping | Dominant eigenvalue γ = 0.17321 = 3H₁. Per-trajectory absorption probability is 1 (start in vacuum 1: P(4) = 0.9999997; start in vacuum 2: P(4) = 1). | a, b T |
| E223 | Selection with exact degeneracy | Lighter fraction at t_f′ + 400 (pair SEs, n = 8): DEG 0.865 ± 0.009; ORIG 0.877 ± 0.007; LATE 0.875 ± 0.011; **DAMP 0.469 ± 0.007 (frozen)**; SYM f(s > 0) = 0.528 ± 0.028. Kinks at 400: DEG 24.4, DAMP 54.5, SYM 35.6. ORIG − DEG = 0.011. | a–f T; post hoc pair-SE T |
| E224 | Static-wall radiation force | The exact kink has M_k = 18.853. R_L = R_R (reciprocity). Force toward the heavier vacuum is positive from both sides at all ω above threshold. Equal-T bath P/T: 0.0470 from the left plus 0.0227 from the right, both pushing toward the heavier side. | a–c T (third implementation; two invalid runs kept) |
| E225 | Direct wall acceleration | Six packet runs give u_sim/u_pred = 1.053, 0.950, 1.021, 0.973, 1.023, 0.982. No-packet control u = 9e-9. Halving A divides u by 4.04 (∝ A²). | a–c T (invalid first run kept) |
| E226 | QGC66 graphity annealing | Degree-only Σ(d − 2)² anneals to E = 0 in 100/100 runs, but a single 12-ring forms in only 53/100. Seed 11 reproduces QGC66. C₁₂ spectral dimension is 1.0918. | a T, **b F** (0.53 not < 0.5), c T |
| E227 | QGC cross-lineage | QGC44 durations and integrals equal E209 G_w (0.48194 / 0.36688 / 0.24831). QGC35 M_min = 0.8307 = E194 M_ext. ρ_c (reduced) = 258.98. Units are consistent. | a–e T |
| E228 | Publication matrix | 79 rows; categories 7 / 22 / 24 / 6 / 3 / 3 / 14; potentially original still 9; one withdrawal (E-CP34-1). | a–c T |

![CP34 overview](../../FIGURES/CLAUDE-DNUM-CP34_overview.png)

---

## 3. Proof notes

**E220 (principal's proof; Claude verified).** Take F(r) = 1 − 2M/r + A/r⁴ with A = 2M r_b³, so F(r_b) = 1.
- F′(r) = 2(Mr³ − 2A)/r⁵ vanishes only at r_m³ = 2A/M = 4r_b³.
- F decreases on (r_b, r_m) and increases beyond r_m.
- Since F(r_b) = 1 > 0, the inner horizon r₋ exists iff F(r_m) ≤ 0, and then r_b < r₋ ≤ r_m = 4^{1/3} r_b.
- The Kretschmann numerator −288m²(x⁶ − 15x³ + 78) is negative for every x, because the quadratic in x³ has discriminant 225 − 312 < 0.
- So K is monotone, and K(r_b) = 2560π²ρ_c². ∎

**E221 (principal's scaling; the proper-width reading is Claude's).**
- With F = 1 − 2M/r − H²r², F(r_N) = −δ exactly at r_N = (M/H²)^{1/3}, where δ = 3(MH)^{2/3} − 1.
- Near r_N, F ≈ −δ + 3H²(r − r_N)², so the band where F < 0 has half-width √(δ/3)/H.
- The time-coordinate range is T∞ = ∫ dr/√(−F) → π/(√3 H √δ).
- The proper radial width W = T∞√δ → π/(√3 H) stays finite.
- A comoving observer crossing a fixed band [r_N/2, 2r_N] spends a proper time that grows only as (1/√3) ln(1/δ).
- So "the coordinate time diverges" is not "the observer waits forever".

**E224/E225 (the force formula).**
- For a wave of unit amplitude incident from the lighter side, momentum balance gives F_L = (k_L²(1 + |r|²) − k_R²|t|²)/2.
- For a wave from the heavier side, F_R = (k_L²|t′|² − k_R²(1 + |r′|²))/2.
- Here F is the force pushing the wall toward the heavier vacuum, with sign set by the momentum each side gains.
- Both are positive. Reciprocity (|r| = |r′|) and unitarity make the left-incidence term exceed the right one.
- E225 confirms the impulse directly: u_pred = F A² σ√π / (v_g M_k).

---

## 4. Errata

| Code | Target | Change | Source |
|---|---|---|---|
| E-CP34-1 | CP33 E214d / CL-235 (C33 memo item 9 and result row; CP33 report item 7; CP33 overview caption) | "with no energy bias" **withdrawn**. The selection itself survives (E223 DEG 0.865). | Principal §2; E219, E223 |
| E-CP34-2 | CL-230 / E-CP33-3 (C33 §3 q-law note; H33-1) | "every 4-D law has q ≥ 4" restricted to recalled neutral, non-rotating, massless greybody emission. Charged or rotating holes, superradiance and backreaction are open. Divergence of the blueshift integral alone does not establish destruction before a finite-duration bounce. | Principal §5 |
| E-CP34-3 | CL-235 / E215 | "terminal / sterile" holds only within the chosen landscape. Absorption is per-trajectory. Global volume-weighted production is eternal (γ = 3H₁). Universal sterility is not established. | Principal §3; E222 |
| (upgrade) | CL-229 | Grid check upgraded to proof (principal-derived, verified) | Principal §4; E220 |

The historical files CP25–CP33 are not edited. The errata live here and in the ledgers.

---

## 5. Registered failures and invalid runs (kept)

- **E221a F.** Code defect. The quadrature split half-width 50√δ·r_N exceeded r_N at δ = 0.01, giving 16.96 against 17.86.
  - The post hoc run used min(50√δ, 0.5)·r_N with a substitution cross-check, and P1 is T.
- **E223 statistics defect.** Mirrored ±η runs were treated as independent.
  - The post hoc run uses pair means (n = 8), and all criteria still hold.
  - For SYM the mirrored runs are identical, so the mirrored lighter fraction is trivially 0.5. Only f(s > 0) is informative there.
- **E224, first implementation.** Adaptive solve_ivp timed out after 1200 s. It was rewritten as vectorised RK4 before any result was seen.
- **E224 nan_run.** The kink ODE overshot to about 1e104, giving NaN everywhere. a, b and c are recorded F as a code defect.
- **E224 step_run (INVALID).** The kink table underflowed to a step potential.
  - This run gave all T, which is why it is flagged: it passed for the wrong reason.
  - Superseded by the analytic integrand (static residual 4.5e-3).
- **E225 invalid_first_run.** It used the step kink. The no-packet control drifted at u = 0.055, exposing the defect. Verdicts were a T, b F, c F.
- **E226b F.** The registered prediction "single ring < 0.5" failed (0.53).

---

## 6. QGC integration

The CP01–CP08 handoff was imported unchanged, and the QGC lineage is kept separate. Claude's checks of it are reproductions, not QGC results.

- **Agreements.**
  - QGC44 durations and Ω-integrals equal DNUM E209's G_w to five digits.
  - QGC35's minimum mass equals E194's M_ext.
  - The QGC unit conventions are consistent with DNUM's (ρ_c reduced = 258.98).
  - e^{−100} = 3.72e-44, as quoted.
- **Qualification (E226).**
  - Degree-only graphity energy has many ground states: any union of cycles with every vertex of degree 2.
  - Annealing reaches E = 0 every time, but only 53 % of runs give one connected ring.
  - QGC's diameter routine reports finite diameters for disconnected graphs (histogram {2: 6, 3: 10, 4: 31, 6: 53}).
  - This agrees with the QGC README's own CP08 note ("degree-only graph ground states can be disconnected cycles"). It supports the README's caution that classical graph annealing is not quantum spacetime emergence.
- **Coordination items, from the README and taken over unchanged.**
  - No full curved-spacetime null inequality has been established.
  - The FGG action is unresolved.
  - LQC reheating is phenomenological.
  - Static correlations do not uniquely determine geometry.
- **Not addressed.**
  - The CP07 source package was not supplied.
  - QGC CP09 replication is ongoing elsewhere.

![CP34 qOS and QGC](../../FIGURES/CLAUDE-DNUM-CP34_qgc_qos.png)

---

## 7. Three-way assessment (consistency / admissibility / feasibility)

| Item | Mathematically consistent | Physically admissible | Physically realised / feasible |
|---|---|---|---|
| Lighter-vacuum selection (E223) | yes | yes (1+1, no gravity, classical fields) | not shown in 3+1 or with gravity; no cosmological realisation |
| Radiation-pressure mechanism (E224/E225) | yes | yes, established | established in kink literature (principal-reported) |
| qOS ordering (E220) | proved | within the effective exterior only | depends on qOS validity |
| Near-Nariai access (E221) | yes | requires an SdS black hole tuned to δ ≪ 1 | the tuning mechanism is unknown (OQ-140) |
| Eternal global production (E222) | yes (textbook bookkeeping) | in a landscape with up-tunnelling | the landscape is not established |
| QGC graphity (E226) | yes | classical graph model only | not spacetime emergence |

---

## 8. Hypotheses (revised and new)

- **H33-5 → H34-1 (survives a falsification test).** "Selection is radiation-driven."
  - Prediction: if radiation is damped, selection stops.
  - Observed: DAMP freezes at 0.469 while DEG reaches 0.865.
  - It is not proved: the damping also slows coarsening (54.5 kinks remain against 24.4).
  - Next test: damp only the radiation modes, not the wall motion.
- **H34-2.** The 3+1 analogue keeps the sign. Domain walls between inequivalent degenerate vacua drift toward the heavier-mass side under thermal radiation.
  - Falsified if a 3+1 lattice simulation with matched masses shows no drift.
- **H34-3 (geometric ecology; design only, NOT run).** The registered design is:
  - two-field E213/E223 vacua;
  - a back-reacting FRW scale factor per domain, given by the domain's own vacuum energy (no added coupling);
  - a measure of volume-weighted occupancy against comoving occupancy.
  - Falsifiable prediction: volume weighting can reverse the comoving winner only if the vacua differ in energy. With exact degeneracy the two measures agree.
  - It was not run, because any coupling beyond the field's own stress tensor would be invented physics (VO16: do not make DNUM unfalsifiable).
- **H34-4.** Near-Nariai physical access requires a process that drives δ → 0. Without one, the band is a measure-zero curiosity.
- **H34-5.** Charged or rotating evaporation may give q < 3 effective laws, through superradiance and discharge. E207 must be re-run with those laws before any "no window" statement.

---

## 9. Originality

E228 extends the matrix to 79 rows. The CP34 rows are:
- 2 reproductions of the principal's audits;
- 3 new applications or verifications;
- 1 textbook result;
- 2 reproductions of established mechanisms;
- 2 QGC cross-checks;
- 1 withdrawal.

"Potentially original" stays at **9**, and nothing from CP34 is added. The radiation-pressure mechanism is prior art (principal-reported Romańczukiewicz 2017, unread). No novelty is claimed.

---

## 10. Open questions

- **OQ-135 → narrowed.** Selection mechanism identified (radiation pressure, H34-1). The 3+1 and gravitating versions remain open as OQ-139.
- **OQ-139.** 3+1 and gravitating environmental selection, including the geometric-ecology design H34-3.
- **OQ-140.** Physical access to near-Nariai bands (H34-4).
- **OQ-141.** Charged and rotating evaporation laws for the q-classification (H34-5).
- **OQ-142.** Radiation-only damping test to separate the effect of radiation from slower coarsening (H34-1).

## 11. Missing inputs

- **MS 74 resolved in part.** QGC CP01–CP08 supplied; the CP07 source is missing.
- **MS 76.** The Principal Checkpoint 34-A package (code, data) is missing.
- **MS 77.** Full texts of the L102 sources: Romańczukiewicz 2017; Nariai/SdS literature; Kibble–Zurek; eternal-inflation volume weighting.
