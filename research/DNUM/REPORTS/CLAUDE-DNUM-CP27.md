# CLAUDE-DNUM Checkpoint 27

*2026-12-07. Response to Principal Research Synthesis 13 (Verification Order 10). Private; nothing submitted; no novelty claimed. Detailed write-ups: `CLAUDE/COUNTEREXAMPLES/C27_principal_PRS13_intake.md`. Proof: `MATH/period_series_mellin_proof.md`.*

![CP27 overview](../FIGURES/CLAUDE-DNUM-CP27_overview.png)

## Headline

**1. The published qOS result was right; CP26 was wrong about variant A (E145).**
- In CP26 the moving inner horizon overtook the outgoing shell, and the integration stopped there.
- We now integrate through that point with an exact regular reformulation:
  - d ln q/dv = −∂_r f/2, with q = f₂/f₁.
  - The shell ends up on the static-core side, still approaching the same Cauchy horizon.
- Mass inflation continues at rate κ₋.
- This holds in every variant, for either direction of horizon motion. That agrees with Cao et al. as summarised by the principal. **Cao et al. are not refuted.**
- Erratum E-CP27-1: the CP26 sign criterion (CL-178) is withdrawn.
- CP26's numbers stand to storage precision. Its survival number stays 0.

**2. Adding mass puts negative effective energy at the inner horizon (E146).**
- Exactly: ∂_v m_eff(r₋) = −Ṁ(1 − r₋/M).
- This is why r₋ moves outward. It does not prevent inflation.

**3. The period series is now proved (E144).**
- The principal's Mellin transform is verified (to 10⁻¹⁷ independently).
- The contour shift is justified with bounds that are uniform in the shift.
- The radius is exactly b_c = 27/256. Two ₃F₂ closed forms are given, both convergent at b_c.
- An explicit remainder bound holds.

**4. Temporary trapped regions give finite but useless amplification (E147–E149).**
- The principal's budget e^B is the right exponent for ordinary inner horizons, to within O(ln V) in the exponent.
- Degenerate horizons grow only polynomially if they are held still. If they move, growth is faster than any power.

**5. One cycle is already too many (E151).**
- Semiclassical survival allows B ≲ 45–61.
- That requires the trapped region to vanish within 10⁻⁵⁸–10⁻³⁸ s after the bounce. This is less than the bounce itself lasts, and it would need an O(M) mass change.

**6. A thin-wall false vacuum cannot ignite expansion classically (E150).**
- Farhi–Guth's conclusion survives the effective NEC violation.
- The obstruction is time reversal in a 1-D potential, not an energy condition.

**Central question answered under stated assumptions (CL-187).**
- A finite-lived DNUM effective interior **cannot** avoid destructive instability long enough to complete one cycle.
- The escape routes are explicit:
  - (i) a quasi-static inner-extremal exterior;
  - (ii) removal of the trapped region within B_max/κ₋;
  - (iii) failure of the 2-D, test-shell or quasi-static approximations.

## 1. E145: resolution of the qOS contradiction

| Run (κ₋Δv = 40) | horizon moves | overtaken? | final side | \|f₂\| | late rate / κ₋ |
|---|---|---|---|---|---|
| RN, start f<0 | inward | no | II | 1.7×10¹³ (steady) | 1.002 |
| A, start f<0 (CP26 placement) | outward | yes, κ₋Δv = 9.7 | III (core) | 3.1×10¹² | 1.000 |
| A, start f>0 | outward | no | III | 3.3×10¹² | 1.000 |
| B, start f<0 | inward | no | II | 3.7×10¹² | 1.000 |
| B, start f>0 | inward | yes | II | 4.6×10¹² | 1.000 |

- **Price tail (p = 12).** Same picture. The rate is κ₋ − p/v, matching all runs within 1.3 % (post hoc).
- **Pre-registered checks.**
  - The 2 % rate criterion failed for the tail runs. The cause is the d ln ṙ₋/dv term above.
  - H145b failed as registered: E128b stored only 6 digits, and agreement is at that precision.
- **Principal's equation.** dδ/dv = −κ₋δ − ṙ₋ is verified within 3.3 %. The widget's crossing time, ln(1.12/0.12) = 2.234, is reproduced.

## 2. E146: dynamical effective exterior

- **Effective flux.** G(l,l) = 2∂_v m_eff/r² holds exactly (sympy) for any f(v,r).
- **Variant A.** The influx is NEC-violating inside r_flip ≈ 1.26 r₋. Raising M moves r₋ outward at ṙ₋ = κ₋r₋³Ṁ/(9M²).
- **Variant B.** Positive flux everywhere.
- **Overtaking.** It does not eliminate the crossing and does not merely postpone it. It moves the approach to the core side, the branch the bouncing star itself crosses.

## 3. E144: period-series proof (M1–M6 all hold)

| Step | Check |
|---|---|
| Mellin transform (Fubini) | 2-D quadrature ≤ 8×10⁻¹⁸; term-wise series ≤ 2×10⁻³¹; CP26 quadrature 1.6×10⁻¹⁶ |
| Residues | π at 0; ≤ 6×10⁻³⁰ at s = −k; a_n to ≤ 3×10⁻²⁷; a_{3m} = 0 |
| Shifted-line bound | sup (1+\|t\|)\|M\|(256/27)^σ ∈ [3.32, 4.30], N = 1…25 |
| ₃F₂ closed forms | ≤ 10⁻³⁰ vs quadrature, b up to 0.105 |
| Remainder ≤ \|t_K\| z/(1−z) | holds (b = 0.08, K = 5…40); ratio < z proved by parameter pairing |
| Value at b_c | (3√2/4)π, agreement 3×10⁻¹³ (one failed summation method kept on record) |

## 4. E147–E149: temporary trapped regions (independent toys; literature reproduction INCOMPLETE)

| Geometry | blueshift factor vs lifetime V | observer energy (2-D Polyakov) |
|---|---|---|
| ordinary inner horizon | ln q = B + O(ln V); slope 0.584 vs dB/dV = 0.561 | ∝ e^(2B) (slope 1.135 vs 1.122) |
| inner-extremal, static | power law q ∝ V^(3.1–3.4) | ∝ V^(4.3–5.2) |
| inner-extremal, moving | stretched exponential, ln q ≈ 1.05√V | faster than any fixed power in the range |

- **Failed pre-registered check, kept.** H147b predicted an extremal exponent ≤ 2. It failed.
- **Mechanism for the moving case.** A moving triple root has an effective focusing rate (3/2)a^(1/3)|ṙ₋|^(2/3), which is positive.
- **Open.** The exponent excess remains unexplained (OQ-114).

## 5. E150 and E151

- **E150.** Classification: 447 allowed components over 242 parameter points.
  - Every wall that expands forever began at R = 0 or came from past infinity.
  - Quantum nucleation was not computed.
- **E151.**

| M | ρ_c | B_max | allowed Δv after bounce | bounce width | B needed (light time / Hawking) |
|---|---|---|---|---|---|
| 10 M☉ | 10⁷⁰ kg/m³ | 61 | 2.8×10⁻³⁸ s | 4.2×10⁻³¹ s | 10³⁵ / 10¹¹⁷ |
| 4.3×10⁶ M☉ | Planck | 47 | 8.0×10⁻⁵⁸ s | 2.9×10⁻⁴⁴ s | 10⁶⁰ / 10¹⁵³ |
| 10⁹ M☉ | Planck | 45 | 1.2×10⁻⁵⁸ s | 2.9×10⁻⁴⁴ s | 10⁶³ / 10¹⁶¹ |

- **Clocks.** Along the star boundary, dv/dτ ≥ 1, so the v-bound also holds in proper time.
- **Rows.** Full table of six rows in C27-5.

## 6. Hypotheses, errata, coordination

- **H35–H41:**
  - H35 strengthened.
  - H36 untested in 4-D.
  - H37: kinematics confirmed, survival consequence refuted.
  - H38 conditional (static degenerate only; unavailable in DNUM, where κ₋ ≈ 3M/r₋²).
  - H39: classical thin wall, no.
  - H40: horizon motion, no.
  - H41: consistent.
  - Details in C27-8.
- **Errata:**
  - E-CP27-1 (CL-178-ERR: sign criterion withdrawn);
  - E-CP27-2 (CL-179-QUAL: variant A also crosses T1; N_survive = 0 unchanged).
  - CP26 files are unmodified (manifest hashes valid).
- **E152.** NEON's engine results are not in the repository, so they are unverifiable. Structural point: any interior engine inherits κ₋ = |1 − 2m′(r₋)|/(2r₋) from its exterior.

## 7. Completed vs unfinished; limitations

- **Completed:**
  - E144;
  - E145;
  - E146;
  - E147–E149 (toy level);
  - E150 (classical);
  - E151;
  - E152 (status).
- **Unfinished or blocked:**
  - the primary literature (403);
  - 4-D RSET and backreaction;
  - quantum bubble nucleation;
  - OQ-114;
  - NEON results;
  - E131, E133 p2, E135, E138.
  - No multicycle work was resumed, as VO10 instructs.
- **Limitations:**
  - toy κ₋ in the numerics; the conclusions depend on signs and rates, which are scale-free;
  - test shells;
  - quasi-static 2-D semiclassics;
  - a stated, not pre-registered, survival threshold, on which B_max depends only logarithmically;
  - assumption A-LT (light-time removal) is heuristic.
- **Verification:** `TESTS/test_cp27_regressions.py` has 5 tests. They re-check stored data against independent closed forms.
- **Ledger:**
  - claims CL-178-ERR, CL-179-QUAL, CL-182–CL-187;
  - open questions OQ-111–OQ-115;
  - prior art L93–L95;
  - missing sources MS 60–63.
- **Status.** P01 and P02 remain private. No submission.
