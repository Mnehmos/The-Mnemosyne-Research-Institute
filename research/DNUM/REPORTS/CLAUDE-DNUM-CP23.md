# CLAUDE-DNUM Checkpoint 23

*2026-12-06. Verification of Principal Research Synthesis 08 and Supplemental Verification Order 07A. Private; nothing submitted; no novelty claimed.*

![CP23 overview](../FIGURES/CLAUDE-DNUM-CP23_overview.png)

## Headline

**1. The principal's closed-form counterexample is correct.**
- κ = 0.49507228490689804581500834…, enclosed in 60-digit interval arithmetic. This matches PRS08's bracket.
- Checked independently three ways:
  - the Riccati solution symbolically;
  - the Einstein tensor computed from the metric;
  - the shell stresses from the jumps in extrinsic curvature.
- Every DEC margin is strictly positive. (CL-167)

**2. Constant-compactness layers now beat E104.**
- **One layer.** The exact saturated optimum is κ₁* = 0.4942247150, which is 2.3×10⁻⁵ above E104.
- **Three layers.**
  - Saturated: an interval-certified **0.4941679**, below E104's 0.494202.
  - Strict interior: 0.4943742.
- **New bracket:** 0.35355 ≤ κ_DEC ≤ 0.4941679.
- The multilayer search is multimodal and not converged. (CL-168)

**3. A new qualification: no counterexample found so far can be made of a causal barotropic fluid.**
- Reading the static profiles as an equation of state gives dp_r/dρ = 1.5 to 4. (CL-169)
- Whether an anisotropic causal material (an elastic solid, say) can carry these stresses is now the key open question (OQ-102).

## 1. Supplemental Verification Order 07A

| Task | Rejection criterion (pre-set) | Outcome |
|---|---|---|
| E112d: verify the closed form | Any error in equilibrium, junctions or DEC invalidates | **Verified.** Riccati residual ≡ 0. Einstein-tensor residual 3×10⁻³⁹. Interval κ < κ₀ by 1.9957×10⁻³. D = 5.46795, M_p = 0.84108048, 𝒫/σ = 0.995499 / 0.993603, all agreeing with PRS08. |
| E112e: optimise the family | Compare with 0.494202 | κ₁* = 0.4942247149877585 (40 digits, Hessian > 0) at λ = 1, x = 0.890137, S = 0.089903, x₊ = 0.917260. Saturation is optimal, which supports H05. It does **not** reach E104 (+2.3×10⁻⁵). |
| E112f: multilayer | Must improve by more than 10⁻⁶ and be interval-certified in the strict interior | **n = 3 improves.** 0.4941679 saturated (interval margin ≥ 10⁻¹⁶); 0.4943742 strict interior. n = 2: no improvement. n = 4: none within the search budget. 19 seeds scatter over 0.49415–0.49428. |
| E112g: variational lower bound | Search for counterexamples to every proposed inequality | **No proof.** κ ≥ κ₁* is refuted (by E104 and E112f). κ ≥ 0.494202 is refuted (by E112f). κ ≥ 0.494 has no counterexample, but has not been tested analytically. The proved lower bound stays 1/(2√2). |
| E121a: formalise and audit E112d | Verify every step and interval inequality | `MATH/kappa_DEC_closed_form_counterexample.md`: steps P1–P9, each mapped to its check. An independent human review is still needed. |
| E113b: causal EOS (first pass) | Flag if profile-gradient speeds leave [0, 1] | **Flagged** for all three cases. dp_t/dρ = λ ≤ 1 is fine; dp_r/dρ is 1.5–4 for the constant-x envelopes. In E104, ρ is non-monotone. This diagnostic only; it does not prove inadmissibility. |
| E113a: stability | — | Queued. It needs a radial-perturbation model with an equation of state for each shell. |
| E117a / E117b | — | Queued, with the PRS08 caveats applied. |

The three-layer optimum (panel b) is:
- an ultra-thin inner layer (Δr ≈ 5×10⁻⁴), acting as a soft shell;
- an x ≈ 0.881 layer;
- an x ≈ 0.899 outer layer;
- p_t ≈ ρ throughout;
- every shell at 𝒫 ≈ σ.

## 2. PRS08 corrections and points of record (C23)

- **Unresolved, not inadmissible.**
  - The E112b verdict string is corrected; no published row carried it.
  - The x ≥ 0.9995 horizon cutoff of E104 and E112b (x ≤ 0.9999 in E112ef) is now documented as a search restriction. The band below x = 1 has not been explored.
- **Bondi prior art.**
  - Logged as PRIOR_ART L82 and MISSING_SOURCES 51: Bondi 1964, and maximum-redshift bounds for anisotropic spheres such as Ivanov 2002. Both are from memory and unread.
  - No novelty claim is possible until they are read. The title suggested in PRS08 §VIII is not adopted.
- **E117 caveats accepted.** The CL-165 status is narrowed to "energetically plausible under assumed parameters; engineering feasibility unverified" (CL-165-NARROW).
- **Independent reproduction.** The principal's reproduction of the CP22 certificate (κ = 0.494524227) is recorded as the first outside check of CL-166.

**Hypotheses H01–H08 (PRS08 §VI):**

| Hypothesis | Status |
|---|---|
| H01 | falsified (now certified) |
| H02 | our proof; unreviewed |
| H03 | supported |
| H04 | supported, not proved |
| H05 | supported |
| H06 | untested; constrained by CL-169 |
| H07 | conditionally supported |
| H08 | untested |

## 3. Bounds hierarchy

| Bound | Status |
|---|---|
| 0.353553 = 1/(2√2) | proved lower bound |
| 0.4941679 | best upper bound: 3 layers, saturated, interval-certified |
| 0.4942016 | E104 non-constant envelope (numerical, triple-checked) |
| 0.4942247 | exact one-layer constant-compactness optimum |
| 0.4943742 | best strict-interior certificate (3 layers) |
| 0.4950723 | principal's closed form (interval-certified) |
| 0.4970679 | single-shell optimum; global only for vacuum-separated towers (CL-164) |

## 4. Priority

PRS08 states that E119 and E120 remain critical and must not be displaced by gravitational-engineering progress. This checkpoint advanced only the VO07A κ items and E113b.

**The next checkpoint takes E119 (bounce backreaction and observable inheritance) and E120 (viable parent–child formation) before any further κ optimisation.**

## Integrity

- **Tests.** `TESTS/test_cp23_regressions.py` has 5 tests:
  - the E112d verdict, and the interval κ recomputed;
  - the E112e stationary minimum;
  - the E112f certificates re-decoded and re-certified;
  - the E113b flag.
  - Full suite: **177 pass**.
- **Ledgers.**
  - Claims CL-165-NARROW and CL-167 to CL-169.
  - OQ-89 updated; OQ-102 opened.
  - MISSING_SOURCES 51; PRIOR_ART L82.
  - Registry entries E112d, E112e/f, E112e-sat, E112f-ext, E113b and T-CP23.
- **P02 (private).** §10 updated with the new bracket and the causality qualification.
- **Failed methods (kept).**
  - Two runner errors in E112d: a symbol-substitution mismatch and a point-versus-interval value of π. Both were caught before any result was read.
  - A test written at 15-digit precision against a 20-digit claim.
- Nothing submitted. No novelty claimed. P01 and P02 are private.
