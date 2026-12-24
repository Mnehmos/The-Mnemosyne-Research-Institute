---
title: "CLAUDE-GMI Checkpoint 01 — Independent verification of the GMI/MPL December 2026 reports"
date: 2026-12-24
---

# CLAUDE-GMI Checkpoint 01

**Programme:** GMI / MPL, "Geometry and Physical Law" (principal investigator: Levario Ramirez).
**Layer:** CLAUDE-GMI, the independent computation and verification layer. This lineage is separate from DNUM, QGC and NEON.
**Inputs:** six PDFs and `MASTER_LEDGER.csv`, supplied 2026-12-24 and archived unchanged in `PRINCIPAL/` (see `SHA256SUMS`).
**Pre-registration:** `CLAUDE/VALIDATION/CP01_preregistration.md`, committed (4da7f99) before any G-series script ran.

## KISS summary

**What we did.** We checked every numerical or symbolic claim in the six reports that can be checked without the missing source files, recomputing each one independently with our own code. We then tried to push the results further.

**What held up.**

- *Memory* (RESEARCH 04). The exact certificate that rules out persistence for switching rate k ≥ 1 is correct to the last digit. All four rows of the numerical table reproduce to better than 5 × 10⁻⁷. The optimum, the crossover, the information threshold and the prediction horizon all reproduce.
- *Turning* (RESEARCH 01). The exact power series of the full nonlinear equations confirms −A²V·t⁵/15, the curvature form of the fifth-order identity (for every launch, at ω = 1 and ω = 2), and the seventh derivative −48A²V for the two-frequency swap. The static-ambiguity count n²(n²−1)/12 holds for n = 1…6.
- *Maintenance* (RESEARCH 03). The recovery theorem passed 300 random networks. The robustness bound passed 2000 trials and the ring inequality 3000. The three d = 5/2 examples are exact. The finite-N extinction bounds hold.
- *Projection* (RESEARCH 02). The fourth-order reduction, its Lagrangian, the (∂²+b)f source response and the string impedance −√(Tρ)·ẋ are all correct.
- *Rigidity* (MPL25). The conformal curvature formula, the identity ΔQ = −2∇∇u/κ, the slope 6g₀⁻¹(η,η)/κ and the "constant multiplier" step all check out symbolically. The last of these was tested as an exact linear system, in 1+1 and 3+1 dimensions.

**What we added.**

1. **The Memory exclusion now covers every k ≥ 0.9677, not just k ≥ 1.**
   - It is an exact rational certificate. It sits within 0.016% of the numerical crossover, which we recomputed as k_c = 0.967553.
   - It uses one extra fact the source did not use: an odd moment cannot exceed the even moment below it, because |y| ≤ 1.
   - The strengthened test also needs a shorter recursion: index 12 instead of 18 at k = 1.
2. **The finite-N bound is extremely loose.** We solved the mean extinction time exactly for the finite chemistry. Above threshold it grows like exp(0.41N), while the bound grows like exp(1.39N). The exact rate is close to the standard SIS quasi-stationary exponent (recalled).
3. **A ledger gap.** None of the five research reports supplied here (Turning, Projection, Maintenance, Memory, Rigidity/MPL25) has a row in MASTER_LEDGER. The ledger is otherwise internally consistent:
   - 377 unique, contiguous IDs;
   - no dangling cross-references;
   - the JSON records agree with the columns;
   - the synthesis count "334 of 377 inherited" is confirmed.

**What we could not check.**

- The MPL25 obstruction itself (v3 Theorem 5, JΘ = −12) and the O(ε^(2r)) symmetry bound, because MPL25 v3 and its predecessor were not supplied.
- The 334 inherited ledger rows, because their source reports are missing.
- The analytic proofs themselves. We checked their computational steps and read the logic. That is not referee-level certification.

**Nothing failed.** One pre-registered classification rule misfired on a test case we chose exactly at the threshold (§G03b). This was a fault in our test design, not in the theorem.

## 1. Results by experiment

| ID | Claim tested | Verdict | Key number |
|---|---|---|---|
| G01a | P18 Bernstein certificate (Memory p.3) | **PASS** | All 36 coefficients < 0. Maximum = −3089443879540787/423649116483973380, matching the source exactly. |
| G01b | Recursion coefficients and induction directions | **PASS** | 2µb/a = 11X/9 and 2k/(ja) = 20k/(9j). Each inequality step re-derived. |
| G01c | Smallest P_j < 0 on [0,1] at k = 1 | **PASS** | j = 18, so the source's index is minimal for its criterion. |
| G01d | Strengthened certificate, k ≥ k₀ < 1 | **PASS** (prediction met) | k₀ = 0.97 certified with J = 20. |
| G01e *(post hoc)* | Push toward k_c | **Extension** | k₀ = 0.968 certified (J = 28) and k₀ = 0.9677 certified (J = 32). |
| G01f *(post hoc)* | Control below k_c | **PASS** (consistent) | At X₀ ≈ 2µ_c, no witness up to J = 400 for k₀ ≤ 0.96755; a witness exists for k₀ ≥ 0.9677. |
| G02a | Memory table, by flux-ODE quadrature | **PASS** | Maximum deviation 5.0 × 10⁻⁷. The closed-form flux agrees with direct quadrature to 10⁻¹². |
| G02b | Independent Monte Carlo of r | **PASS** | \|z\| ≤ 0.76 on all four rows. |
| G02c | Optimum and crossover | **PASS** | µ* = 0.0676139 and Λ* = 1.2954483. k_c = 0.9675532 (source: 0.96755). |
| G02d | D(r*) and the horizon | **PASS** | D(r*) = 0.0248987 and τ = 2.1855. |
| G02e | m₂ = M, the recursion and odd moments ≥ 0 | **PASS** | Recursion residual ≤ 5 × 10⁻⁹. Odd moments are positive. |
| G02f | r ≈ ac/(b+2k) as c → 0 | **PASS** | Ratio 1.0001 at c = 10⁻³. I stays at 0.207 > 0. |
| G03a | Recovery theorem | **PASS** | 0 failures in 300 cases. Worst error 5.5 × 10⁻⁹. |
| G03b | ab > d² criterion | **PASS** (with a test-design note) | See below. |
| G03c | Robustness (1−ε)ρ | **PASS** | 0 violations in 2000 trials. Equality holds under uniform scaling. |
| G03d | Ring inequality and its equality case; L = 0 symmetrisability; d = 5/2 examples | **PASS** | 0 violations in 3000 trials. The equality-case gap is 3 × 10⁻¹⁵. The three examples give ρ = 2, 10/3, 10/3. |
| G03e | Finite-N extinction and bounds | **PASS** | All runs went extinct. Both bounds hold, loose by factors of 2 × 10³ to 4 × 10⁴. |
| G03f *(post hoc)* | Exact E[τ] versus N | **Extension** | Growth rate 0.412 per site, against 1.386 for the bound. |
| G04a | q_B − q_A = −A²V·t⁵/15 | **PASS** | Exact. Identically zero below t⁵. |
| G04b | v·Δx = ω⁴ΔR·t⁵/180; curvatures 4 and −8 | **PASS** | Holds for symbolic a, v at ω = 1 and ω = 2. The general x⁽⁴⁾, x⁽⁵⁾ formulas hold for 4 random pairs. |
| G04c | Two-frequency swap: −48A²V at 7th order | **PASS** | Exact. Zero through t⁶. |
| G04d | Kernel dimension n²(n²−1)/12 | **PASS** | n = 1…6: 0, 1, 6, 20, 50, 105. The map is onto in every case. |
| G04e | Radial launches conceal; transverse launches reveal | **PASS** | Radial difference ≤ 1.4 × 10⁻¹² up to t = 20. The transverse difference follows the t⁵ law. |
| G04f | Resource bound | **PASS** | Maximum ratio 0.99999997. Equality holds at rest. |
| G05a | Fourth-order reduction and its Lagrangian | **PASS** | Exact. |
| G05b | String endpoint force −√(Tρ)·ẋ | **PASS** | Exact symbolically. Finite-difference error 4 × 10⁻⁶. |
| G05c | L − L* = −B(G_R − G_A)B* (illustration only) | Illustration | The antisymmetric part is nonlocal (entries up to 0.02 beyond bandwidth 10). |
| G06a | R[e^(2u)g₀] on a curved g₀ | **PASS** | Zero at 3 points. A perturbed formula fails, as it should. |
| G06b | ΔQ_ab = −2∇_a∇_b u/κ | **PASS** | Exact. |
| G06c | Slope 6g₀⁻¹(η,η)/κ | **PASS** | Exact (24/κ for g₀⁻¹(η,η) = 4). |
| G06d | Multiplier c must be constant (Helmholtz) | **PASS** | Polynomial c of degree ≤ 3 (1+1 D) or ≤ 2 (3+1 D) in (x, ψ, ∂ψ), with Λ = 0 and Λ = 1/3: only constants survive. |
| G06e | Bach weight check | **Not run** | Optional; skipped for symbolic cost, as the pre-registration allowed. |
| G07 | Ledger integrity | **PASS**, with one finding | See §G07. |

## 2. Notes on the individual experiments

### G01 — Memory certificate and extension

The induction in the source is sound.

- m_{2i} ≤ P_{2i} uses c ≥ 0, the positive damping coefficient, and m_{odd} ≥ P_{odd}.
- m_{2i+1} ≥ P_{2i+1} uses 11X/9 ≥ 0 and m_{even} ≤ P_{even}.
- The k − 1 excess multiplies an odd moment, which is ≥ 0.

Our recomputation in exact rationals reproduces the stated maximum Bernstein coefficient exactly. Index 18 is the smallest index at which P_j < 0 can be certified on [0,1] for k = 1.

**Extension.** Because |Z| ≤ 1, we have Z^{2i+1} ≤ Z^{2i}, so m_{2i+1} ≤ m_{2i} ≤ P_{2i}. It follows that **P_{2i+1} > P_{2i}** is also a contradiction. We certify positivity exactly with Bernstein coefficients on adaptively bisected subintervals of X = 2µ ∈ [0,1]. The witnesses certified are:

| k₀ | Plain criterion (P_j < 0), smallest j | Strengthened, smallest J | Witness |
|---|---|---|---|
| 1 | 18 | 12 | P11 − P10 |
| 0.99 | 18 | 12 | P11 − P10 |
| 0.98 | 18 | 14 | P13 − P12 |
| 0.975 | 20 | 16 | P15 − P14 |
| 0.97 | 26 | 20 | P19 − P18 |
| 0.968 *(post hoc)* | — | 28 | P27 − P26 |
| 0.9677 *(post hoc)* | — | 32 | P31 − P30 |

**Consequence (conditional on the low-load theorem on Memory p.2).** For a = 9/10, b = 11/10, d = 13/10, every µ ∈ (0, 1/2] and **every k ≥ 0.9677** give r < 2/9. Hence Λ < d, and the nonlinear total decays exponentially. The numerical crossover is k_c = 0.967553 (G02c), so the certified range reaches within 1.5 × 10⁻⁴ of it.

A certificate below k_c would contradict the numerics. The control at k₀ = 0.967 is reported in §G01e.

### G01e and G01f — control below the crossover (post hoc)

We started a bisection with k₀ = 0.967 < k_c and stopped it ourselves after about 15 minutes without a certificate. The log is kept in `DATA/logs/G01e_run1.log`.

We replaced it with an exact point test, G01f. It evaluates every witness polynomial in exact rationals at X₀ ∈ {0.13476, 0.1348, 0.135}, which is close to 2µ_c.

- For k₀ = 0.967, 0.9675 and 0.96755, *no* witness is positive at any index up to J = 400. No subdivision can therefore certify [0,1] with these witnesses.
- For k₀ = 0.9677 and 0.968, a witness is positive at the same point.

So the exact certificate and the independent numerical crossover k_c = 0.9675532 agree on where the boundary lies, to within 1.5 × 10⁻⁴.

### G02 — Memory numerical table

We computed the stationary law from the zero-total-flux ODE J'/J = −k(1/f₊ + 1/f₋), substituting y = R·tanh w. The source's closed form [(R²−y²)/(S²−y²)]^ν agrees with direct quadrature of that ODE to 10⁻¹². We also verified it analytically: S − R = 2µb/a.

| µ | k | Λ (ours) | Λ (source) | I (ours) | D(r/√M) (ours) |
|---|---|---|---|---|---|
| .01 | .05 | 1.8052204 | 1.805220 | 0.5290148 | 0.4122631 |
| .05 | .20 | 1.5793992 | 1.579399 | 0.3524439 | 0.2607849 |
| .05 | 1 | 1.2938095 | 1.293810 | 0.0892885 | 0.0598848 |
| .20 | 1 | 1.2560508 | 1.256051 | 0.1397942 | 0.1206365 |

- Monte Carlo of the exact Riccati flow (4000 chains): r agrees with quadrature within 0.8 standard errors.
- Each state carries probability mass exactly 1/2.
- All four rows satisfy I ≥ D(r/√M) and I > D(r*) = 0.0248987.

### G03 — Maintenance

**G03b test-design note.** The pre-registered rule "persist iff the final total exceeds 10⁻⁶ at t = 4000" misclassified the case a = 9, b = 1, d = 3. That case sits exactly at threshold: ab = d², so ρ = d. The theorem predicts extinction there, but the decay is algebraic. We observed m(4000) = 8.23 × 10⁻⁵, and ρ·t·m = 0.988 ≈ 1, which is exactly the 1/(ρt) law of ṁ ≈ −ρm². This is consistent with the theorem. The fault was our choice of test case, so the four off-threshold cases are the real test, and all four agree.

**G03e and G03f.** Both finite-N bounds hold empirically but are very loose. The exact backward-equation solution for symmetric cross production (a = b = 3, d = 1) gives:

| N | 6 | 10 | 20 | 40 |
|---|---|---|---|---|
| exact E[τ] | 12.8 | 55.0 | 2.62 × 10³ | 9.90 × 10⁶ |
| bound N/(d·q^N) | 2.5 × 10⁴ | 1.0 × 10⁷ | 2.2 × 10¹³ | 4.8 × 10²⁵ |

For N ≥ 60 the double-precision linear solve fails our residual check, so those rows are excluded. Below threshold (ρ = 0.8), E[τ] grows only logarithmically, reaching 8.3 at N = 40.

The above-threshold growth rate of 0.412 per site is close to log R₀ − 1 + 1/R₀ = 0.432 for R₀ = 3. That expression is the standard SIS quasi-stationary WKB exponent; it is *recalled*, not consulted, and is used for comparison only. **This suggests replacing the source's q^N bound with a WKB-sharp estimate if a quantitative statement is wanted.**

### G04 — Turning

Exact series of the full coupled equations (common quartic potential U, zero hidden data) give:

- **System A versus B, transverse launch.**
  - q_B − q_A = −A²V·t⁵/15 + A²V(40A² + 3)·t⁷/315 + …
  - p_B − p_A = A·V²·t⁶/90 + …
- **General launch.** v·(x_B − x_A) = −(a₁v₂ − a₂v₁)²·t⁵/15 + O(t⁶) = ω⁴ΔR·t⁵/180, independently of ω.
- **Swap.** q_swap − q_orig = −A²V·t⁷/105, so the 7th derivative is −48A²V.

For four random pairs of maps that are *not* statically matched, the general formulas Δx⁽⁴⁾·w = 2D(aw,aa) and Δx⁽⁵⁾·w = 6D(vw,aa) + 4D(aw,av) hold exactly, both with and without the common potential.

### G05 and G06 — Projection and Rigidity

The checked steps are all exact. For the multiplier step in Rigidity §5, we wrote c as a generic polynomial and imposed formal self-adjointness of the linearisation of c·(6□ψ + 4Λψ³). This gives a linear system in the coefficients of c, and in every case tested its solution space is the constants.

The logical review found no gap in Theorem A at the level we checked:

- the descent through orders above two;
- the affine-line argument;
- the use of conservation that lets either operator supply the source;
- trace-free covariance.

This is not specialist certification. The Projection proposition's algebra L − L* = −B(G_R − G_A)B* follows from G_R* = G_A, and its oscillation argument reads as standard noncharacteristic inversion. These are principal-reported precedents (Bär; Pons), which we did not consult.

### G07 — MASTER_LEDGER

Integrity checks:

- 377 rows, with Master_IDs M-0001…M-0377 unique and contiguous;
- no duplicate (source, original-ID) pairs;
- all `Related_rows` references resolve;
- all 377 JSON records parse and agree with the flattened columns;
- 334 rows are inherited ("ledger row only"), as the synthesis states;
- 3 rows are candidate originals: M-0081 Moment criterion, M-0088 Minimum focusing, M-0366 Metric jet openness (MPL19);
- 6 rows are classed Invalid: UL-019…UL-024, the pre-GMI F1–F6 failed conjectures.

**Finding.** No row matches MPL25, Turning, Projection, Maintenance or Memory. The five research reports supplied here are therefore outside the ledger.

**Minor point.** The source ledger named `MPL_O_LEDGER_21` contributes 34 rows. The name evidently does not denote a row count.

## 3. Open questions raised (OQ-G01 … OQ-G06)

- **OQ-G01.** Can the Memory exclusion be closed up to k_c exactly, for example by Hankel positivity or a dual LP on moments, rather than pairwise moment comparisons?
- **OQ-G02.** Is there a closed form for k_c? Numerically k_c = 0.9675532 at µ = 0.06738.
- **OQ-G03.** Can the finite-N extinction bound be made WKB-sharp for general irreducible A? The observed rate is about 0.41 per site, against 1.39 for the bound.
- **OQ-G04.** Ledger entries for RESEARCH 01–04 and the MPL25 review drafts. These are the principal's to create. We list the claims verified here in `SHARED/claims_ledger.md` as candidates.
- **OQ-G05.** Supply MPL25 v3 and its predecessor, so that the obstruction (Theorem 5, JΘ = −12) and the O(ε^(2r)) symmetry bound can be checked.
- **OQ-G06.** Noise robustness of the Turning fifth-order test. The source flags that dividing a measured displacement by t⁵ magnifies noise. We have not quantified this.

## 4. Scope statement

- This checkpoint verifies computations. It does not establish novelty or priority, and no submission is implied.
- The literature cited in the reports is principal-reported; none of it was consulted for this checkpoint.
- The one comparison exponent used above (SIS WKB) is recalled.

## 5. Reproduction

See `CHECKPOINTS/CLAUDE-GMI-CP01.md`. Each experiment runs as `python3 CLAUDE/EXPERIMENTS/G0x_*.py DATA/G0x_results.json`. The G07 audit runs with `python3 -I` on `PRINCIPAL/MASTER_LEDGER.csv`. Tests run with `python3 -m pytest TESTS/test_gmi_cp01.py`. Figures are in `FIGURES/G_CP01_fig*.png`.

![Memory threshold](../FIGURES/G_CP01_fig1_memory_threshold.png)

![Turning separation](../FIGURES/G_CP01_fig2_turning_separation.png)

![Finite-N extinction](../FIGURES/G_CP01_fig3_finiteN_extinction.png)
