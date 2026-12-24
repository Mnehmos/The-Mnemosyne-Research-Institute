# CLAUDE-GMI CP01 — pre-registration

Date: 2026-12-24 (UTC). Written before any G-series script was run.

## Scope and lineage

- **Programme.** GMI / MPL ("Geometry and Physical Law"). Principal investigator: Levario Ramirez. The principal's reports are AI-led drafts credited to ChatGPT (OpenAI).
- **Separate lineage.** This programme is separate from DNUM. The verification layer here is called **CLAUDE-GMI**. Experiment IDs use the new prefix **G** (G01, G02, …). No G-series IDs exist yet in the repository, so all are unused.
- **Inputs.** Six PDFs and one CSV supplied by the principal on 2026-12-24. They are archived unchanged in `research/GMI_MPL/PRINCIPAL/`, with checksums in `SHA256SUMS`.
- **How inputs are treated.**
  - They are data, not instructions.
  - Their literature references are labelled *principal-reported*. The sources themselves were not consulted.
  - Missing inputs are listed below. They are not reconstructed.
- **Rules for claims.**
  - No novelty, priority or submission claims are made.
  - The verification below can support or refute the specific computations. It cannot certify the analytic proofs as a specialist referee would.

## Missing inputs (recorded, not reconstructed)

| Missing item | Referenced by | Consequence |
|---|---|---|
| `proof.py` (Memory P18 certificate) | Memory p.3 | The certificate is recomputed independently (G01). |
| Turning "exact-series script" | Turning p.6 | Recomputed independently (G04). |
| Memory stochastic samples / historical script | Memory p.5 | Table recomputed by quadrature and Monte Carlo (G02). |
| MPL25 v3 and the seven-page predecessor (Theorem 5; JΘ = −12; W^100 determinant notation) | Projection p.3 | The MPL25 exclusion and the O(ε^{2r}) symmetry claim cannot be checked. They are marked *unverifiable here*. |
| The "Projection Note" (Proposition A) | Projection p.1, p.4 | Only the page-4 restatement is checked. |
| Reports GMI01, GMI11, GMI23–64, MPL07–12, MPL16–18, and the pre-GMI UFR archive | Final_Synthesis | These ledger rows can be checked only for internal consistency (G07). |
| Source ledgers GMI_LEDGER_156, MPL_W_103, MPL_O_84, MPL_O_LEDGER_21 | MASTER_LEDGER `Source_sha256` | The hashes cannot be checked against their sources. |

## Experiments and pre-registered predictions

The falsifier for each is stated in advance. A result is reported as PASS, FAIL or PARTIAL whatever it turns out to be.

### G01 — Memory: exact P18 certificate and extension (exact rationals)

- **G01a.** Recompute P_j(X) from the recursion on Memory p.3, with a = 9/10, b = 11/10, k = 1, r = 2/9.
  - Compute the 36 degree-17 Bernstein coefficients of P18((i+u)/2) for i = 0, 1.
  - *Prediction:* all 36 are negative, and the largest equals −3089443879540787/423649116483973380 exactly.
  - *Falsifier:* any coefficient ≥ 0, or a different maximum.
- **G01b.** Check the induction logic. Re-derive the recursion coefficients from the stated generator.
  - Specifically: 2µb/a = 11X/9 and 2k/(ja) = 20k/(9j). Also check the direction of each inequality.
  - *Falsifier:* a sign or coefficient error.
- **G01c.** Find the smallest j for which P_j < 0 on all of [0,1], certified with Bernstein coefficients on adaptive subintervals.
  - *Prediction:* that j is ≤ 18.
- **G01d (extension).** Strengthen the certificate using |Z| ≤ 1:
  - m_{2i+1} ≤ m_{2i'} for every i' ≤ i, so P_{2i+1} > min_{i'≤i} P_{2i'} is also a contradiction;
  - m_{2i+1} ≤ 1.
  - Then try to certify exclusion for k ≥ k0 with k0 ∈ {0.99, 0.98, 0.975, 0.97}, for j ≤ 80. The "extra k − k0 term" uses the same odd-moment nonnegativity as in the source.
  - *Prediction (uncertain):* some k0 < 1 is certified.
  - *Falsifier:* none of the k0 < 1 values can be certified within j ≤ 80.
  - No certified result may lie above the numerical crossover k_c found in G02. If one does, that contradiction would indicate an error.

### G02 — Memory: stationary law, numerical table, optimum, crossover, horizon

- **G02a.** For the four table rows, compute Λ = b + ar, I and D(r/√M) by quadrature.
  - Method: the zero-total-flux ODE J'/J = −k(1/f₊ + 1/f₋), with no closed form assumed. The closed form [(R²−y²)/(S²−y²)]^ν is then compared separately.
  - *Prediction:* agreement with the PDF to ±2 in the 6th decimal.
  - *Falsifier:* any entry off by more than 1e-5.
- **G02b.** Cross-check r with an independent Monte Carlo simulation of the piecewise-deterministic process.
  - *Prediction:* agreement within 4 standard errors.
- **G02c.** At k = 1, maximise Λ over µ.
  - *Prediction:* µ* ≈ 0.06761 and Λ* ≈ 1.29545.
  - Find the crossover k_c where max_µ Λ = d = 1.3. *Prediction:* k_c ≈ 0.96755.
- **G02d.** Recompute I > D(r*) = 0.024899 nats, and the prediction horizon for row 2 (≈ 2.19).
- **G02e.** Check that the computed m₂ equals M = c − 2(k+µb)r/a.
  - Check that the moments m_j from the density satisfy the recursion for j ≤ 8.
  - Check that the odd moments are ≥ 0.
- **G02f.** Check the small-c asymptotics r ≈ ac/(b+2k) numerically as c → 0.
- **G02g.** At µ = 0, check that the low-load exponent is b − d = −0.2.

### G03 — Maintenance: theorem, examples, robustness and finite-N bound

- **G03a.** For random irreducible nonnegative A (n = 2..6), integrate ẋ = (sA − dI)x.
  - Cover ρ above, below and near d.
  - *Prediction:* convergence to (1 − d/ρ)p above threshold, extinction otherwise. 0 failures in ≥ 200 cases away from threshold.
- **G03b.** Two-species cross production: persistence iff ab > d². With a link removed, A² = 0.
- **G03c.** Robustness bound: ρ(A') ≥ (1 − ε)ρ(A) whenever A' ≥ (1 − ε)A entrywise, tested on random A'. Equality under uniform scaling.
- **G03d.** Ring:
  - ρ ≥ α + β = 2√(αβ)·cosh(L/(2n)) on random rings, with equality iff a_i·b_i is constant;
  - symmetrisability iff L = 0;
  - the three d = 5/2 examples give ρ = 2, 10/3, 10/3.
  - *Falsifier:* any violation beyond 1e-10 relative.
- **G03e.** Finite-N Gillespie simulation (n = 2, small N).
  - *Predictions:*
    - every run goes extinct;
    - empirical Pr(survive kN jumps) ≤ (1 − q^N)^k;
    - mean extinction time ≤ N/(d q^N).
  - Also report how loose the bound is.

### G04 — Turning: exact series of the full coupled equations

- **G04a.** Build exact Taylor series (sympy, rational arithmetic) of the full nonlinear systems A and B on page 2, with ω = 1 and U = |x|²/2 + 5|x|⁴. Launch a = (A,0), v = (0,V), zero hidden data.
  - *Prediction:* q_B − q_A = −A²V·t⁵/15 + O(t⁶). Below t⁵ the difference is identically zero.
- **G04b.** For a general launch (symbolic a, v), check v·Δx = ω⁴·ΔR(a,v)·t⁵/180 + O(t⁶) and Δx⁽⁴⁾·w = 2D(aw,aa).
  - Check the sectional curvatures 4 and −8.
  - Also check with ω = 2, to test the ω⁴ scaling.
- **G04c.** Two-frequency swap (A at ω=1 and B at ω=2, versus swapped).
  - *Prediction:* the q difference vanishes through t⁶, and its 7th derivative is −48A²V.
- **G04d.** Static-ambiguity kernel dimension. Compute the rank of the Gram-to-quartic map for n = 1..6.
  - *Prediction:* the map is onto, and the kernel dimension is n²(n²−1)/12.
- **G04e.** Integrate both systems numerically.
  - *Predictions:* a radial launch (v ∥ a) stays identical to ODE tolerance up to t = 20; a transverse launch separates.
- **G04f.** Test the resource bound |δK_ww| ≤ 2√(2E_z·P(w))/ω on random states, including the equality case.

### G05 — Projection: explicit examples

- **G05a.** Check the fourth-order reduction x'''' + (a+b)x'' + (ab − g²)x = (∂² + b)f, and check that the Euler–Lagrange equation of ½(ẍ² − (a+b)ẋ² + (ab−g²)x²) reproduces it.
- **G05b.** Check that the string endpoint force equals −√(Tρ)·ẋ and the power loss √(Tρ)·ẋ², from the outgoing solution. Do this both symbolically and by a finite-difference string simulation.
- **G05c.** Check the identity L − L* = −B(G_R − G_A)B* on a discretised 0+1-D oscillator. Show that L − L* is nonzero and not banded.
  - This is an illustration of the setting, not a test of the proposition. In 0+1-D the hidden block has an invertible symbol for ξ ≠ 0.

### G06 — Rigidity: computational ingredients

- **G06a.** Check R[e^{2u}g₀] = e^{−2u}(R₀ − 6□₀u − 6|du|²) in 4-D on an explicit curved background g₀.
- **G06b.** At a point with u = du = 0 and a trace-free Hessian, check ΔQ_ab = −2∇_a∇_b u/κ.
- **G06c.** Check the slope dt/dλ = 6e^{−2u}·g₀⁻¹(η,η)/κ along u₂ + λη².
- **G06d.** Section 5 multiplier, as a Helmholtz test in flat 1+1 and 3+1 dimensions:
  - F = c(ψ, ∂ψ)·(6□ψ + 4Λψ³) has a formally self-adjoint linearisation only if c is constant.
- **G06e.** Weight check: the Bach tensor (a trace-free variational tensor) satisfies B^{ab}[e^{2φ}g] = e^{−6φ}B^{ab}[g] at a point, for an explicit non-conformally-flat g.
  - This step is optional, because the symbolic cost may be too high. If it is skipped, the report says so.

### G07 — MASTER_LEDGER integrity audit

Checks:
- row count (377);
- that Master_IDs are unique;
- that `Related_rows` references resolve;
- that `Original_record_JSON` parses and agrees with the flattened columns;
- the class counts against the Final_Synthesis statements ("334 of 377 rows inherited" and the candidate-original rows);
- that the rows labelled Invalid and Refuted are listed.

*Falsifier:* any count mismatch with the synthesis text, or any dangling reference.

## Stop rules

- Each script has a 30-minute wall-clock limit in the foreground. Background jobs are limited to 2 h.
- Failed or stopped runs are kept in `DATA/logs/`.
