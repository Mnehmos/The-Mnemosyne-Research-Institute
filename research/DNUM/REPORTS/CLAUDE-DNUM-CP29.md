# CLAUDE-DNUM Checkpoint 29

*2026-12-07. Response to Principal Research Synthesis 16 (Verification Order 12). Private; nothing submitted; no novelty claimed. NEON URD04 was not found. All primary literature named in VO12 is unread (network). The detailed write-up is `CLAUDE/COUNTEREXAMPLES/C29_principal_PRS16_intake.md`, cited below as C29-n.*

![CP29 overview](../FIGURES/CLAUDE-DNUM-CP29_overview.png)

## Headline

**Central question.** Can a physically sourced phase transition turn ordinary collapse into a nonsingular expanding region that satisfies local and global constraints?

**Answer: not within the model classes tested.** The strongest defensible statement is the **conditional exclusion X29** (C29-9).

Assumptions:
- spherical symmetry;
- Einstein-form effective equations;
- an asymptotically flat exterior of mass M;
- a regular centre;
- local triggers;
- the CP28 inner-horizon budget.

Under these assumptions, an inflating region larger than 2M can connect to the exterior only if at least one of the following holds:
- **(a)** NEC is violated on the trapped *exterior* rays, with mass loss ≥ m − r/2 inside the survival window. That is 10³³–10⁶³ Planck luminosities, and no source is identified.
- **(b)** DEC is violated outside the marginal sphere with deficit ≥ R_m/2 − M. Every such thick-wall solution found has **negative ADM mass**.
- **(c)** The slice has a neck, white-hole-type data, a topology change, or a loss of global hyperbolicity (Borde, recalled).
- **(d)** The trigger is non-local, or the transition front is superluminal.

This excludes formation from ordinary collapse in that class. It does **not** exclude quantum nucleation, non-spherical dynamics or non-Einstein-form theories.

## What is new in CP29

| Exp | Result | Type | Verdicts |
|---|---|---|---|
| E161 | M_crit = (2Φ_F)^(−3/2)√(3/(4πρ_c)) for any density law F. A trigger that is GR below ρ_t gives M_crit ≤ M_H(ρ_t). Mean-density LTB: trapping iff M > M_crit, for any profile | theorem (model) + numerical | a T, b T, **c F** (mis-specified), d T; post-hoc T |
| E161 | **Erratum E-CP29-1**: CP25–CP28 "Planck density" 2.11355×10⁹⁶ = 0.41 ρ_P (ρ_LQC). At ρ_P, B_max = ½ ln 12 = 1.242 | identity | — |
| E162 | R″ = −4πG R T_kk (affine). Static effective exteriors have T_kk = 0. **Lemma E**: untrapping needs Δm ≥ m − r/2. Q > 1 is necessary and normalisation-invariant | theorem + 2000-ray check | a–d T |
| E163/E164 | **Corollary T**: with DEC outside, every marginal sphere has R ≤ 2M; else a neck, a DEC deficit ≥ R_m/2 − M, or a white-hole region. Canonical layers: no solution with R_w ≥ 1.5/H. Phantom layers: 12 solutions, all M < 0 | theorem + numerical IVP | E164a T; E163a, b T; **c F** (post-hoc T); **d vacuous** |
| E165 | No local trigger inside homogeneous matter (theorem). Karlhede X = (5√3/4)(r/M − 2) detects horizons in vacuum, at a higher-derivative cost | theorem + sympy | **a F** (sign), b T, c T |
| E166 | Compact trapped region: every ray escapes, so no event or Cauchy horizon; yet the blueshift grows at κ₋ (0.8302 vs 0.8304). Calculated causal diagram | numerical | a–c T |
| E167 | Symmetron + EC engine: 1 of 12 runs gives 30 e-folds of homogeneous expansion. Its edge is anti-trapped. Trapped balls need v_req > 1 | numerical | **a F, c F, d F**; post-hoc d T, post-hoc c **F** |
| E168 | Thick-wall paper unread; nothing reproduced | blocked | — |
| E169 | Theorem map with stated assumptions; X29 | recalled + proved | — |
| E170 | 12 pathways × 10 criteria: **none passes all** | classification | E170a (hand audit) |

![CP29 computed causal diagram](../FIGURES/CLAUDE-DNUM-CP29_causal.png)

![CP29 viability map](../FIGURES/CLAUDE-DNUM-CP29_viability.png)

## Answers to the VO12 questions

- **Does a thick layer eliminate negative energy?** No. It distributes it, and the endpoints fix the integrated deficit (C29-4).
- **Can an inflating core attach to a finite-mass exterior with DEC?** Not with an R-monotone, asymptotically flat slice (Corollary T). Trapped regions are exactly where the monotonicity breaks, and they are where Lemma E applies.
- **Are compactness triggers acausal?** Not necessarily. They are impossible inside homogeneous matter, and in vacuum they are of unknown well-posedness (C29-5).
- **Is the inner apparent horizon a Cauchy horizon?** Not in a compact trapped region (computed). The finite-time blueshift remains (C29-6).
- **Does cosmogenesis require topology change?** Only on route (c). Routes (a), (b) and (d) are local alternatives, so H56 is *partly supported* (C29-9).

## Hypotheses

| H | Status |
|---|---|
| H49 | excluded inside homogeneous matter; unresolved in vacuum |
| H50 | disfavoured |
| H51 | unresolved (no source) |
| H52 | refuted in the tested class |
| H53 | disfavoured |
| H54 | unresolved, leaning negative |
| H55 | supported as X29 (conditional) |
| H56 | partly supported |

## Failures and limitations

**Failures and post-hoc checks:**
- Pre-registered failures are kept: E161c, E163c, E163d (vacuous), E165a, E167a, E167c, E167d.
- Failed post-hoc checks are kept: E163d identity at 10⁻⁴; E167 |identity| at 10⁻¹⁰ (one run reaches 2.8×10⁻⁹).
- All post-hoc checks are labelled.

**Limitations:**
- No numerical breakdown is classified as a singularity.
- No thermal estimate is used as an RSET bound.
- E166 prescribes m(v) rather than sourcing it.
- E167 is homogeneous only.
- E163 is initial data, not evolution.
- Spherical symmetry throughout.
- No literature was read.

## Next proposals

1. An inhomogeneous, constraint-preserving E167 with a causal front, using NEON URD04's equations when they are delivered.
2. Evolution, rather than initial data, of thick layers through formation.
3. Well-posedness of a Karlhede-sourced scalar.
4. Reading Borde 1997, Hayward 1996/2006 and PRD 85 103527, and correcting the recalled statements.

## Files

**Code:**
- `CLAUDE/EXPERIMENTS/E161_compactness_audit.py`, `E162_defocusing_budget.py`, `E163_164_thick_boundary.py`, `E165_compactness_triggers.py`, `E166_dynamical_horizons.py`, `E167_phase_transition_engine.py`, `E168_170_literature_topology_map.py`, `make_figures_cp29.py`.

**Data:**
- `DATA/E161…E168_170*.json`.

**Tests:**
- `TESTS/test_cp29_regressions.py` (8).

**Ledgers:**
- CL-195-ERR, CL-196–203; OQ-121–125; L97; MS 67–68.

**Manifest:**
- `CHECKPOINTS/CLAUDE-DNUM-CP29.md`.
