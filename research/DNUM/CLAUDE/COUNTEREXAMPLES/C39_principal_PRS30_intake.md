# C39 — Intake of Principal Research Synthesis 30 / Verification Order 21

*CLAUDE-DNUM, 2026-12-08. Private; nothing submitted; no novelty claimed. The QGC, Claude, NEON and Principal lineages are kept separate.*

**Inputs.**
- PRS30 is archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-30.md`. No attachment arrived. The two figures PRS30 refers to were not received, and some inline mathematics was lost in transmission (for example "decreases approximately as ."). These gaps are noted in the archive header and nothing was filled in.
- **Still missing (MS 81, unchanged):**
  - PRS24 and PRS26–28. PRS10 and PRS14 are also absent from `PRINCIPAL/`.
  - The CP17 600-run audit.
  - QGC18, i.e. QGC154–157 and QGC164.

  VO21 asks us to "recover missing PRS and QGC artifacts before making cross-lineage claims". Nothing could be recovered from the repository, so **CP39 makes no cross-lineage claim** beyond the QGC17 audit already on record.

**Pre-registration.**
- `CLAUDE/VALIDATION/CP39_preregistration.md` was committed (79be6cc) before any CP39 run.
- E283–E292 were verified unused.

**Literature.** Hosts are unreachable. Every external fact below is *recalled* (for example the counts of cubic and 4-regular graphs, and the torus isoperimetry) and is labelled as such.

**Environment note.** Installing an external graph library was refused in this environment. A canonical-form routine was written instead (`graph_tools_cp39.py`). It reproduces the recalled numbers of cubic graphs (6, 21, 94, 540 for N = 8–14) and 4-regular graphs (16 at N = 9, 1547 at N = 12), including disconnected graphs, and |Aut| for Q3 (48) and K3□K3 (72).

---

## 1. Claim-by-claim audit of PRS30

| # | PRS30 statement | Verdict | Evidence |
|---|---|---|---|
| 1 | Connected ground-state probability "decreases approximately as ." (exponent lost) | **N^(−1/2)**, as CP38 E271b found | Held-out N = 44–60. The chart's values beyond N = 60 are labelled extrapolations by PRS30, which is correct. CP39 E285 extends the same model to N = 80, where the NONE arm still fits M2 (N^(−1/2)) within 5 % |
| 2 | "Ground-state probability is not the probability of fragmentation over a specified time" | **Correct, and now quantified** | E284: for the symmetric-sector dynamics, the time-averaged P(disconnected) equals the microcanonical value within 2–10 %. The S_N-symmetric sector also weights disconnected classes far more heavily than the labeled-uniform ensemble: 0.0018 vs 1 × 10⁻⁶ at N = 12, 4-regular. "Probability" depends on the ensemble chosen |
| 3 | Locality protection "verified across approximately 1.38 million candidate transitions" | **Confirmed** | 1 377 432 transitions at N = 9 (CP38 E267). The result is a theorem; the count is a check |
| 4 | "2D torus: L switches" | **Confirmed and generalised** | E283: exact min-bisection by exhaustive enumeration (4×4: 8; 4×6: 8; 3×3×3: 26). Explicit constructions give k_min(½) = L^(d−1) = N^((d−1)/d) for d = 2 (L ≤ 32), 3 (L ≤ 12) and 4 (L = 4, 6) |
| 5 | "Claude has established combinatorial resistance, not quantum dynamical stability" | **Correct; CP39 now tests dynamics and finds none** | E283d: the rigorous protection time t* *shrinks* with N (t* ≈ 0.052 → 0.0065 from N = 16 to 256, 2D). E284: exact dynamics show P_disc ∝ t^(2k) at short times (slope 2k to 10⁻⁴), then relaxation to the microcanonical value. There is no memory of the start class: the return probability sits at the 52nd–77th percentile of all start classes. Classical switching on L×L tori keeps connectivity in 12/12 runs, but mean distance collapses to random-graph values (16 → 5.6 at L = 32) |
| 6 | 85× / 271× antipode enhancement | **Confirmed** (CP38 E270) | — |
| 7 | "Shortcuts overdamp long-wavelength modes in the tested continuum model" | **Partly withdrawn (erratum E-CP39-1)** | E286a post hoc: the CP38 E273 "Γ" is the second-moment width ‖δH v‖, which scales ∝ k for *any* rewiring, while ω ∝ k². Measured instead as the actual spectral width, shortcuts with short or fast-decaying spans (exponential ξ = 5, 20; power law α = 2.5, 3.5) leave sharp long-wavelength modes, with width/ω ≈ 0 at the smallest k. Uniform chords still overdamp at p = 0.01 (2.6). At p = 0.001 the ratio is 0.86 at the smallest accessible k, growing as k falls; the crossover lies below k = 2π/2000 |
| 8 | Reflective three-vacuum wall: 12/12 reversed above, 8/12 ordinary below | **Reproduced with independent code** | E288, new integrator, profile solver and scattering solver: 12/12 reversed above, 9/12 ordinary below, so the registered criterion fails again. The DNUM-kink control gives 8/8 ordinary. At A = 0.03, ΔP/E agrees with linear theory to 1–2 % in band |
| 9 | "Radiation can reverse vacuum selection" | **Overstated** | What was shown is a reversal of the *wall-recoil* sign for single packets. No ensemble selection run with this wall exists. In addition, E288 shows the composite wall is not rigid. Its plateau width is a near-zero mode, and radiation changes it in every run: below band, the two sub-walls move toward each other by about 1 + 1 (A = 0.03) to 3 + 3 (A = 0.05) units and apart at A = 0.1. That is the likely cause of both below-band control failures (§3) |
| 10 | Expansion suppressed selection "approximately eightfold" | **Confirmed as post hoc only** | CP38 post-hoc window +30 → +60: 0.044 vs 0.006 (about 7×). PRS30 correctly reports the failed monotonicity and conservation criteria |
| 11 | Nariai: timelike boundary, standard GR | **Confirmed** (CP38 E277) | — |
| 12 | QGC17 "0/200 per model and size; withdraw partial protection" | **Confirmed, with one nuance** | QGC17's *own* H0 (no model reaches full strict continuity) survives and is strengthened. What is withdrawn is the reading of the stale-cache survival as protection. The correction is now archived Claude-side in `QGC/handoff_CP37_QGC17/CLAUDE_E266_QGC17_correction.md`, and the QGC files are unchanged (SHA256SUMS 10/10 re-verified) |
| 13 | "CP38 reports 298 passing regression tests" | **Confirmed** | CP39 adds `TESTS/test_cp39_regressions.py`; see the report for the new total |
| 14 | "A scalar-field vacuum wall is not equivalent to an engineered physical shell" | **Agreed and applied** | Every CP39 wall result is labelled *scalar-field wall* (E288, E289c/d) or *idealised thin shell* (E289a/b). The shell results are not transferred to DNUM walls without the E289c feasibility check, which fails |

## 2. Errata and clarifications

- **E-CP39-1 (CP38 E273 interpretation).** The CP38 numbers Γ/ω = 18.8, 6.8 and 3.1 are second-moment widths, not damping rates. The qualitative CP38 statement ("no continuum at fixed p") survives post hoc for *uniform* chords at p = 0.01 within the accessible k range, but not as stated for all p and all span laws. CL-269 (CP38 E272/E273) is annotated by a new CP39 row (the row itself is unchanged); the CP38 files are unchanged.
- **E-CP39-2 (registration defects found in CP39's own pre-registration).**
  - E284c: the threshold 2 log N / log 3 lies above the starting mean distance for L = 8 and 16, so only L = 32 tests anything there.
  - E284a: the aggregate includes the 3×3 family, which cannot disconnect (no 4-regular graph splits 9 vertices).
  - E286b: "length-blind for r ≥ 4" should have read r ≥ 6.

  All three verdicts are kept as registered and the defects are stated.
- CP25–CP38 files are unchanged.

## 3. Mechanism found while reproducing E275 (E288)

- **On a single profile the two solvers agree.** E275's ODE shooting and E288's finite-difference solve agree to ≤ 1 % on the same wall profile (post hoc, `E288_posthoc_convention.py`).
- **The E288a failure is a profile-convention difference.** E288's relaxed plateau is 0.07 narrower than E275's superposed one.
- **Below m_M, R(ω) is a Fabry–Pérot quantity.** A width change of ±0.1 changes R at ω = 2.81–3.6 by factors of 2–10.
- **Plateau width is not pinned.** The inter-wall force is O(e^(−m_M w)), so the plateau width is a near-zero mode.
  - Below band at A ≤ 0.05, the L|M sub-wall moves toward heavy by 1.0–3.0 and the M|H sub-wall toward light by 0.9–3.4, nearly symmetrically. The plateau shrinks by 1.9–6.5.
  - At A = 0.1 the motion reverses and the sub-walls separate (+2.4 to +7.3).
  - In band, mainly the M|H sub-wall moves at A ≤ 0.05 (toward light by 1.7–8.8), which is the reversal itself. At A = 0.1 the L|M sub-wall is also driven, by 9–35 units.
- **Consequence for the below-band arm.** "R below threshold" is not a fixed property of the wall during the run. The net recoil is a small difference between two nearly opposite sub-wall motions, so its sign is not controlled by the linear R*. At ω = 3.07 (R = 0.0007) all three amplitudes reversed.
- **Status of this explanation.** It is a mechanism *hypothesis* supported by the measured sub-wall shifts. It was not pre-registered.

## 4. Hypothesis status after intake

The final verdicts, including E287 and E290, are in `REPORTS/CLAUDE-DNUM-CP39.md`.

- **H39-1** (dynamical resistance from dimension): **not supported.**
  - Combinatorial depth grows as N^((d−1)/d), but the guaranteed protection time shrinks with N.
  - Exact small-N dynamics relax to the microcanonical value.
  - Classical switching preserves connectivity but destroys locality.
- **H39-2** (matter stabilises without freezing): **not supported in the tested matter models.**
  - π-flux bosons raise P_conn by about 1.7×, but the scaling stays N^(−1/2).
  - Unfrustrated bosons fragment faster.
- **H39-3:** see the report. The registered test fails; post hoc, short-span suppression does permit sharp long-wavelength modes on a fixed ring.
- **H39-4:** recoil reversal is reproduced. Controllability is limited by the soft plateau mode.
- **H39-6:** a thin shell with trapped radiation has a stable radius (flat space, and at first order in G). DNUM-scale in-band confinement cannot supply the pressure at linear amplitude for R ≤ 100.
- **H39-0** stands.
