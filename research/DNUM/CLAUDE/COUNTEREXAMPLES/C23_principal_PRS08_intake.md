# C23 — Intake of Principal Research Synthesis 08 and Supplemental Verification Order 07A

*CLAUDE-DNUM, 2026-12-06. The source is archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-08.md`. Nothing here has been submitted. P01 and P02 remain private. No novelty is claimed.*

## C23-0 Points of record

- **Independent reproduction.** The principal reproduced the CP22 strict-interior certificate (κ = 0.494524227) from the published parameters. This is the first check of CL-166 from outside this layer. It is recorded as such in CL-166's evidence.
- **Scope of the principal's checks.** The principal states what was and was not checked (PRS08 §IX):
  - not checked: E117's full simulation, the latest commits, the shell-tower theorem;
  - not yet subjected to: stability testing, peer review or a novelty search.
  - This layer has not had the shell-tower theorem (CL-164) checked by anyone else either. It stays "proof reported, awaiting review".
- **Hierarchy (PRS08 §III).** The table is updated by this checkpoint (C23-3):
  - closed-form certificate 0.495072 → verified;
  - best numerical upper bound 0.494202 → superseded by 0.4941679, which is interval-certified but saturated.

## C23-1 Corrections accepted

**"Unresolved", not "inadmissible".** PRS08 is right. A configuration that exceeds its step budget or reaches the near-horizon cutoff has been shown nothing about.
- The E112b verdict string read "re-integration failed or near-horizon (x ≥ 0.9995): inadmissible". It now reads "UNRESOLVED (not shown inadmissible)".
- No published row carried that verdict, so no result changes.

**Search restriction recorded.** E104 runs 1–3, E112b and E112ef all terminate at x ≥ 0.9995 (E112ef: x ≤ 0.9999).
- This is now documented in each docstring as a **search restriction**.
- The band 0.9995 ≤ x < 1 was never explored. A global bound cannot be inferred from these searches.
- E104 run 3 tallied unresolved evaluations separately. They were never counted as rejections of the conjecture's alternatives.

**Bondi prior art.** Accepted and recorded:
- PRIOR_ART L82 and MISSING_SOURCES 51:
  - Bondi (1964), *Massive spheres in general relativity*, Proc. R. Soc. A;
  - later work on maximum surface redshift of anisotropic spheres, e.g. Ivanov (2002), PRD.
  - Both are cited from memory and unread.
- Our objective differs: κ is proper mass per unit ln-redshift from an interior flat cavity, with thin shells allowed. But overlap is likely.
- No novelty claim may be made until those papers are read. The suggested title in PRS08 §VIII is not adopted.

**E117 caveats.** Accepted:
- Published GRMHD supports efficient extraction under MAD conditions, but not at arbitrarily low Ṁ.
- Raw jet power is not delivered power.
- The thermodynamic and magnetic subsystems must be solved together.
- CL-165's status line is narrowed to "energetically plausible under assumed parameters; engineering feasibility unverified".
- Principal's order-of-magnitude check: Ṁ/Ṁ_Edd ≃ 7.9×10⁻¹⁶/η_BZ. Against E117 data (η = 0.1–1.9 → λ ≈ 4×10⁻¹⁶ – 8×10⁻¹⁵): consistent.

## C23-2 Hypotheses H01–H08 (PRS08 §VI): this layer's status

| H | Principal | This layer, after CP23 |
|---|---|---|
| H01 single DEC shell globally optimal | falsified | **Falsified**. It is now interval-certified (E112d, E112ef). |
| H02 vacuum-separated towers cannot beat a single shell | proof reported | Proof (CL-164) is ours and **unreviewed**. It is consistent with E112f, where every improvement needs continuous matter. |
| H03 continuous anisotropic envelopes improve mass efficiency | reproduced | **Supported**: certified in closed form and in multilayer families. |
| H04 constant-compactness envelopes are near-optimal | new | **Supported, not proved.** One layer reaches 0.4942247, which is 2.3×10⁻⁵ above E104. Three layers reach 0.4941679, which is 3.4×10⁻⁵ *below* E104. Constant-x families are within the best-known values but are not known to be optimal. |
| H05 optimum approaches DEC saturation | supported | **Supported.** Every optimiser run drives p_t → ρ, the inner-shell window to its top, and the outer shell to 𝒫 → σ. |
| H06 a stable envelope can beat stable collisionless shells | untested | **Untested** (E113a queued). E113b adds a constraint: no candidate found so far is realisable by a causal barotropic fluid. |
| H07 SMBH hosts sustain Type-II-scale output at low accretion | conditionally supported | Conditionally supported (CL-165), with the C23-1 caveats. |
| H08 rotational energy efficiently delivered to infrastructure | untested | **Untested** (E117b queued). OQ-101 remains open. |

## C23-3 Supplemental Verification Order 07A: mapping and results

| VO07A | Rejection criterion (fixed before running) | Result |
|---|---|---|
| **E112d** verify the closed-form counterexample | any error in equilibrium, junctions or DEC invalidates | **VERIFIED.** Independent code. The Riccati closed form is checked symbolically (residual ≡ 0). The Einstein tensor is computed from Christoffel symbols; ρ, p_r, p_t are recovered to 3×10⁻³⁹. The shell stresses come from the extrinsic-curvature jumps. A 60-digit interval enclosure gives κ ∈ [0.4950722849068980458150083, …083]. Every DEC margin is positive. D, M_p and both 𝒫/σ ratios agree with PRS08. |
| **E112e** optimise the family | compare with 0.494202 | One-layer optimum κ₁* = **0.4942247149877585** (40-digit stationary point; Hessian positive definite). Attained at full saturation: λ = 1, x* = 0.890137, S* = 0.089903, x₊ = 0.917260. It is **2.31×10⁻⁵ above** E104's 0.494202: the family does not reach the non-constant envelope. Strict-interior (10⁻³ back-off) interval certificate: 0.4944541. |
| **E112f** multilayer | improvement must exceed 10⁻⁶ and be interval-certified in the strict interior | **n = 3 improves** (pre-set verdict). Saturated, interval-certified with margin ≥ 1×10⁻¹⁶: **0.4941679111** < E104. Strict interior: 0.4943742 < 0.4944541 (n = 1). n = 2 shows no improvement. n = 4 does not beat n = 3 within budget. The landscape is multimodal: 19 seeds scatter over 0.49415–0.49428. Not converged. |
| **E112g** variational lower bound | search for counterexamples to every proposed inequality | **No proof.** Candidate inequalities tested against all data: (G1) κ ≥ κ₁* (constant-x optimum) is refuted by E104 and E112f. (G2) κ ≥ 0.494202 (E104) is refuted by E112f. (G3) κ ≥ 0.494: no counterexample found, but each richer family has lowered κ by 10⁻⁵ – 6×10⁻⁵, so G3 is a hypothesis only. The proved lower bound stays 1/(2√2). |
| **E121a** audit and formalise E112d | verify every analytical step and interval inequality | **Done.** `MATH/kappa_DEC_closed_form_counterexample.md` has steps P1–P9, each mapped to its check. Independent human review is still outstanding. |
| **E113a** stability of both counterexamples | — | Queued. It needs a radial-perturbation model for anisotropic matter with two shells. The shell EOS is not determined by the static solution. |
| **E113b** causal material EOS | flag if the profile-gradient speeds leave [0, 1] | **Flagged (first pass).** Reading the static profile as a barotropic EOS gives dp_r/dρ = 1.54–3.98 across the PRS08 envelope and 1.49–4.01 for κ₁*. For the E104 certificate, ρ is non-monotone, so no barotropic reading exists. dp_t/dρ = λ ≤ 1 is fine. Caveat: anisotropic or non-barotropic matter (elastic solids, fields) is not excluded. The true characteristic speeds then depend on the material model (OQ-102). |
| **E117a / E117b** | — | Queued. Start from CL-165 and the C23-1 caveats. |

## C23-4 Consequences

**OQ-89 bracket.** 0.35355 ≤ κ_DEC ≤ 0.4941679.
- The upper value is interval-certified but saturated (margin 10⁻¹⁶).
- The best strict-interior certificate is 0.4943742.
- Whether the infimum is approached only at saturation is open. H05 suggests it is.

**New open question OQ-102.** Under a *causal* material model (DEC plus characteristic speeds ≤ 1), is κ < 4/(5 ln 5) still achievable?
- If no causal material can realise these envelopes, the physically relevant constant may revert towards the single-shell value.
- This is now the most important qualification on CL-166 and CL-167.

**Priority.** PRS08 says E119 and E120 remain critical and must not be displaced. This checkpoint advanced only VO07A's E112 items, plus a first pass at E113b. **The next checkpoint takes E119 and E120 before any further κ optimisation.** E112 part 4 (convergence of the multilayer search, more knots) is deferred behind them.
