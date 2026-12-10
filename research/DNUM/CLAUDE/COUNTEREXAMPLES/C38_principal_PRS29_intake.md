# C38 — Intake of Principal Research Synthesis 29 / Verification Order 20

*CLAUDE-DNUM, 2026-12-08. Private; nothing submitted; no novelty claimed. The QGC, Claude, NEON and Principal lineages are kept separate.*

**Inputs.**
- PRS29 is archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-29.md`.
- The combined handoff `DNUM_CP37_QGC17_Claude_Handoff.zip` **arrived** and was imported into `QGC/handoff_CP37_QGC17/`. Outer checksums pass 10/10 and every nested `SHA256SUMS` passes. The import is recorded in `COORDINATION.md` there.
- **MS 79 and MS 80 are resolved,** because the actual artefacts are present: Principal CP36-A–D, QGC CP11–14 and the PRS23 materials.
- **MS 78 remains partial.**
- **New MS 81** lists what was not received:
  - PRS24, PRS26, PRS27 and PRS28. VO20 asks us to "recover PRS28", but it is not in the archive.
  - The 600-run CP17 audit cited in PRS28.
  - QGC18, including QGC154–157 and QGC164.
  Nothing from these items was reconstructed.

**Pre-registration.**
- `CLAUDE/VALIDATION/CP38_preregistration.md` was committed (587b012) before any CP38 run.
- E263–E282 were verified unused.

**Literature.** Hosts are unreachable. No source was read, and every citation below is marked *recalled*, *principal-reported*, *QGC-reported* or *internal*.

**Coordination with Gemini/QGC18.** QGC18 results were not received, so nothing was duplicated or merged.
- E266 audits the QGC17 source only, which is the input to QGC154–157.
- E270 is Claude's own single-particle propagation test and is offered for comparison with QGC164.

---

## 1. Claim-by-claim audit of PRS29

| # | PRS29 statement | Verdict | Evidence |
|---|---|---|---|
| 1 | "About 60 % of the weight at N = 16 is fragmented" | **Confirmed** (internal) | CP37 E251: P_conn = 0.398 |
| 2 | Normalised threshold "approaches ≈ 10.5–10.6"; limit not established | **Consistent, with the stress on "not established"** | CP37 E252 found saturation to 10.43 at held-out N = 20. Every registered extrapolation failed, so no limit is supported by Claude data |
| 3 | S(N, L) = N(N − 2L + 1)/2 for single-switch macroscopic splits of C_N | **Confirmed** | E263a: exhaustive enumeration over all edge pairs and both reconnections, 6 ≤ N ≤ 40, 3 ≤ L ≤ ⌊N/2⌋, 0 mismatches. All five table rows (12, 72, 156, 420, 1056) match. E263b extends this to any 2-regular graph G (200 random graphs): the count is Σ_i [l_i ≥ 2L] · l_i(l_i − 2L + 1)/2 |
| 4 | P_split(t) = K0² S t²/N² + O(t⁴) | **Confirmed, with scope** | E264a: the t² coefficient matches exact evolution to ≤ 3 × 10⁻⁷ relative (N = 6–9). E264d: the quadratic law is off by 10 % already at t ≈ 0.55–0.6, so it says nothing about finite-time probability |
| 5 | Limit K0²(1 − 2α)/2, which is K0²/4 at α = 1/4 | **Confirmed, with an exact correction** | E264b: for 4 \| N the coefficient equals K0²(1/4 + 1/(2N)) exactly, checked to N = 10⁶ |
| 6 | Remainder uniformity "to be investigated" | **Supported analytically; the registered gate failed** | E264c: ‖A²C_N‖/N² rises monotonically (1.441, 1.490, 1.525, 1.551 at N = 20–32). Its relative scatter exceeds 5 %, so the registered verdict is F. A post-hoc 1/N fit extrapolates to ≈ 1.73, which would make the bound uniform. This is not proven |
| 7 | D_m(s) generating function | **Confirmed** | E265a: 145 brute-force cases, 1 ≤ m, 3m ≤ N ≤ 40 |
| 8 | Exception (m = 1, s = 2), i.e. N = 5, lies outside Claude's tested range | **Confirmed, and recorded as a scope extension, not an error** | E265b: D = 1 iff s ∈ {0, 1} or (m, s) = (1, 2). CP37's rule was stated for N ≥ 6. Recorded as **E-CP38-1** (wording scope) |
| 9 | "Distinguish multisets, labeled configurations and quantum degeneracies" | **Done** | E265c: three distinct counts, all equal to exact diagonalisation for N ≤ 9. Labeled quantum ground degeneracy = N![x^N] C^m/m! · e^C with C = Σ_{l≥3} x^l/(2l) |
| 10 | Intermediate-density hull | **Proved (E265d)** | Vertices (0, 0), (1/3, −2/3), (1/2, −1/√2), (2/3, −2/3), (1, 0). Analytic for ρ ≤ 1/3 and ρ ≥ 2/3 (\|sin kx\| ≤ k sin x), plus an l sin(π/l) monotonicity check for l ≤ 2000 |
| 11 | Wall vibrations and nearby radiation both contribute; the combined-removal calibration failed | **Repaired** | E274a: momentum-preserving removal (Emp) calibrates to 0.055 % (E: 2.44 %, reproduced). With both channels removed, Δf = −0.028 ± 0.012, so all selection disappears. E274b additivity holds: residual −0.031 ± 0.021 (1.4 SE) |
| 12 | All 30 packets favour the light vacuum; not universal | **Confirmed; now shown non-universal** | E275: a three-vacuum potential (tension 19.02, DNUM masses at the outer vacua) gives R = 1 for m_H < ω < m_M. All 12/12 packets above threshold reverse the recoil, and at A = 0.05 the transfer matches linear theory within 2–4 %. The registered control arm failed (8/12 ordinary, E275b F) |
| 13 | Nariai one-sided limits y → ±1/√2, f/F0 → 1/2, f′/(2β_out) → −4 | **Confirmed to 1e-6 at k = 12** | E277a: the sign convention agrees with the PRS29 table (g < 4 gives y > 0). f′(R)/(2β_out) = −g holds identically, max residual 3.8 × 10⁻⁴⁸ |
| 14 | "The wall does not simply sit on a null horizon" | **Confirmed and sharpened** | E277b: the limit is dS₂(ℓ = 1/4) × S²(r₀ = 1/4). The wall is timelike at \|y\| = 1/√2 with proper acceleration 4. Israel jumps [K^θ_θ] = [K^τ_τ] = 4 = κ. CP37's "wall sits on the degenerate horizon" is chart language for the SdS coordinates only (E-CP38-2, clarification) |
| 15 | Thermal integrals: ΔP = 0.08383488288, ρ_H = 12.29720206, ratio 146.683596 | **Confirmed by two implementations** | E279a: radial quadrature and the Bessel series agree to 2 × 10⁻¹⁴. Relative errors against the targets are 7.6 × 10⁻¹¹, 3.7 × 10⁻¹⁰ and 2.2 × 10⁻⁹ |
| 16 | ρ ∝ T⁴ and ΔP ∝ T² at high T | **Consistent** (standard; recalled) | E279c: the classical cutoff slope (T/4π²)(m_H² − m_L²) is reproduced (0.03355 against 0.03357). The one-loop CW ΔV₁ depends on μ and is not a prediction |
| 17 | "Coordinate with QGC154–157 and QGC164" | **Not possible** | QGC18 was not received (MS 81) |

## 2. What the QGC17 handoff contained that changes conclusions

**QGC17 survival fractions are an artefact (E266).**
- The verbatim code reproduces the QGC17 table exactly (E266a).
- The cached energy E_cur is not refreshed after walker hops. With the stale cache, model E keeps only ≈ 3–5 accepted switches per run. With a fresh energy it accepts ≈ 192–240. The cache froze the geometry.
- Corrected strict-continuity survival is **0 in every model** at N = 12 and 16 (200 seeds each, Wilson upper bound 0.019). The stale-cache figures were C 0.055 / 0.18 and E 0.66 / 0.765.
- QGC17's own headline (H0: no model reaches 100 % strict continuity) **survives** the correction. Any reading of the model-E survival as partial protection does not survive.
- QGC150–151's I(ref:env) = 2 bits is invariant under every environment unitary preserving the vacuum branch (E266e). It is a property of the construction, not a dynamical result.

**Status.** This is an audit of a QGC artefact, not a QGC result. The QGC lineage is unchanged; the correction is recorded on Claude's side as **CL-264**.

## 3. New distinction the principal asked for (locality)

- **Intrinsic locality conserves topology exactly (E267a, theorem).** Any Hermitian rule whose amplitude vanishes when the switched edges are in different components of either endpoint graph cannot change the component count.
  - This holds at any order and for any time.
  - It is a consequence of the definition, not an emergent protection.
  - "Min-rule" locality splits locally but merges only at infinite intrinsic distance: 378 000 of 378 000 merges at N = 9 (E267c).
- **Background locality** (a fixed embedding ring) permits collective separation only at an order that grows with the target size (E268).
  - Lower bound: k* ≥ ⌈(2L_min − 2)/(2r − 2)⌉.
  - Exact BFS results are in the CP38 report.
  - The fixed embedding is imposed, not derived.

## 4. Errata and clarifications

- **E-CP38-1.** CP37's degeneracy uniqueness rule (C37 / E253b) was stated for N ≥ 6 and is correct there. The complete rule adds (m = 1, s = 2). Scope extension; CP37 numbers intact.
- **E-CP38-2.** CP37's "the wall sits on the degenerate horizon" at g = 4 describes the SdS chart only. In the Nariai limit the wall is timelike at |y| = 1/√2 (E277).
- **E-CP38-3.** QGC17's model-C and model-E survival fractions are artefacts of the stale energy cache (E266). Claude-side record only; QGC files are unchanged.
- **E-CP38-4.** CP37's report and CL-261 give the E262 matrix as "121 rows". The data hold 111 (14 + 28 + 38 + 8 + 3 + 4 + 16). The total was mis-added; the categories are correct.
- CP25–CP37 files are unchanged.

## 5. Hypothesis status after intake

The final verdicts, including E268–E270, E276 and E280, are in `REPORTS/CLAUDE-DNUM-CP38.md`.

- **H38-1:** supported. The short-time coefficient does not vanish (E264), and the normalised ground state has P_conn ∝ N^(−1/2) (E271).
- **H38-2:** supported in a definitional sense. All connectivity change requires transitions that are non-local in the intrinsic metric.
- **H38-5:** supported for a *designed* three-vacuum potential only.
- **H38-0:** stands.
