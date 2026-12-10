# CLAUDE-DNUM Checkpoint 28

*2026-12-07. Response to Principal Research Synthesis 15 (Verification Order 11). Private; nothing submitted; no novelty claimed. PRS14 was not received. Detailed write-ups: `CLAUDE/COUNTEREXAMPLES/C28_principal_PRS15_intake.md`. Proof correction: `MATH/period_series_endpoint_correction.md` (the CP27 proof file is unchanged).*

![CP28 overview](../FIGURES/CLAUDE-DNUM-CP28_overview.png)

## Headline

**Central question.** Can collapse become sustained expansion without a destructive inner-horizon instability?

**Answer: not within any pathway tested.** This is a **conditional exclusion**, not a no-go theorem. It assumes:
- spherical symmetry;
- local bounce triggers;
- positive-energy walls;
- an isolated exterior;
- s-wave semiclassics.

For astrophysical masses, the chain runs as follows:
1. A causally separate sustained expansion needs a trapped region (E156, E157, E158).
2. With a regular centre, that region has an inner apparent horizon (lemma).
3. That horizon survives only if the trapped region ends within Δv ≤ ½ln(12ρ_P/ρ_c)/κ₋, which is about 10⁻⁶⁰ s at Planck density (E154).
4. Degenerate horizons slow the blueshift only polynomially, and they are fine-tuned (E155).

Open escape routes:
- non-local triggers;
- negative-energy walls;
- thick or inhomogeneous layers;
- 4-D semiclassics past breakdown;
- Planck-mass tunnelling.

**Corrections to CP27, all found by the principal and all confirmed:**
- **E-CP28-1 (endpoint).** Each ₃F₂ branch diverges like ±(√6/8) ln N. Only the paired series converges, still to (3√2/4)π. CP27's numerical check passed because two wrong tail corrections cancelled.
- **E-CP28-2 (budget).** CP27's B_max had a dimensionful log (m⁻²). Corrected, B_max = ½ln(12ρ_P/ρ_c), independent of M: **32.0** for ρ_c = 10⁷⁰ kg/m³ and **1.69** at Planck density. CP27's conclusion is **strengthened**.
- **E-CP28-3 and E-CP28-4 (focusing).** κ_eff gains a factor 2^((p−1)/p), and the rays trail the moving horizon.

## 1. E153: endpoint (identity, theorem, numerical)

- **Excess.** The excess is Σb − Σa = 0 for both branches.
- **Tail constants.** Terms behave as c_r/j with c₁ = −c₂ = √6/8 (error 2e-41).
- **Subtracted form.** T(z) = π + z^(5/6)H₁ + z^(7/6)H₂ + c₁z^(5/6)(1 − z^(1/3))(−ln(1 − z))/z, where H_r converge absolutely. The last term → 0.
- **Limit.** The limit is the absolutely convergent paired sum, 3.33216220361877467: Richardson error 1.3e-17. The registered 1e-12 check failed at 3.7e-12 and is preserved.
- **Principal's table.** Reproduced: branch values grow like ±c ln(1/(1−z)), while the combination tends to 3.33216.

## 2. E154: dimensionally consistent budget

| ρ_c | B_max (s-wave) | Δv (10⁹ M☉) | unamplified s-wave / ρ_c | 4-D thermal bracket / ρ_c |
|---|---|---|---|---|
| 10⁷⁰ kg/m³ | 31.996 | 3.2e-41 s | 1.6e-28 | ~1e18 |
| Planck | 1.688 | 4.7e-60 s | 0.034 | ~7e61 |

- **Not conservative.** The s-wave estimate is not conservative. The 4-D bracket, which is not an RSET, shows no controlled window, and with κr₋ ~ 10¹⁷–10³¹ the s-wave reduction is itself suspect.
- **Clock.** Advanced time at r₋. The bound is stronger in the boundary's proper time.
- **Onset.** Near-horizon tracking. Earlier exposure only increases B.

## 3. E155: degenerate focusing

- **Measured κ_eff.** It matches (p/2)A^(1/p)(2|ṙ₋|)^((p−1)/p) to ≤ 0.4 % for p = 1, 3, 5, 7. CP27's form is low by 1.58, 1.74 and 1.81.
- **Budget.** The budget scales as V^(1/p) (slopes 1, 1/3, 1/5, 1/7). The realised ln q for p = 3 follows it (local slope 0.36 at V = 2560).
- **Stability.** Degeneracy has codimension p − 1. Perturbations restore simple roots with κ ∝ ε^((p−1)/p).
- **DNUM exterior.** It allows p ≤ 2 only.
- **OQ-114.** Resolved: the V^3.2 came from a remnant-root artefact of the toy.

## 4. E156: horizon-avoiding collapse

- **Model.** Effective homogeneous collapse with 2m/R = (2M₀/R)(1 − ρ/ρ_c).
- **Result.** max 2m/R = (M₀/M_crit)^(2/3), with M_crit = √(8/(9πρ_c)), equal to the exterior extremal mass. M_crit is 0.83 m_P at Planck density, 2.6e5 kg at 10⁷⁰ kg/m³ and 28 M☉ even at nuclear density.
- **Any local trigger.** Avoidance requires O(1) new physics already at ρ_H = 3/(32πM₀²), which is 18 kg/m³ for 10⁹ M☉.
- **Lemma.** A regular centre implies that every trapped region has an inner apparent horizon.
- **Horizonless bounces.** These (M₀ < M_crit) re-emerge into the same universe. They are **not** child-universe formation.
- **Failure preserved.** The registered E156a check failed because the maximum was taken over solver output steps (3e-5). The event-located maximum agrees to 2e-11.

![CP28 causal schematics](../FIGURES/CLAUDE-DNUM-CP28_causal.png)

*Schematic topology, not computed: (A) horizonless bounce, (B) temporary trapped region (black-to-white), (C) eternal RN-type tower with Cauchy horizon, (D) inflating bubble with the wall beyond the Einstein–Rosen bridge.*

## 5. E157: NEON CI18 ignition witnesses

**Reproduction.** Both witnesses reproduce independently:
- a₀ and Ḣ₀ agree to ≤ 2e-6;
- one torsion bounce, then 55 e-folds;
- Hamiltonian residual ≤ 8e-11.

The homogeneous cosmology is confirmed.

**As an isolated ball** (comoving boundary χ_b):
- **Boundary pressure.** p_b runs from −95 to −0.35 and reaches w = −1 after ignition. Shell-free matching to Schwarzschild needs p_b = 0, and to Schwarzschild–de Sitter needs p_b constant. Neither holds, so both are impossible.
- **Mass growth.** Misner–Sharp gives d(Gm)/dτ = −pR²Ṙ/2 (identity; post-hoc check 5e-12). The mass grows like R³ and needs a source.
- **Anti-trapping.** Every boundary becomes anti-trapped during ignition.
- **Inherits the CP27 obstruction.** For χ_b > 0.81, the boundary is trapped already during contraction.
- **Small balls (χ_b < 0.81).**
  - A same-side thin shell needs σ → −2H, which is negative energy.
  - A far-side shell needs R ≤ 2GM, which is never reached.
- **NEC.** It is violated at the bounce (ρ + p = −59, −51), so singularity theorems do not apply there.

**H45 is supported.** Shell-free, thin-shell, radiating and SdS options were compared. The finite-thickness layer is unfinished.

## 6. E158: walls beyond the conservative thin wall

**Lemma W (identity).** For any wall with σ > 0 and any surface pressure:
- β_out = [2M − (κ² + H²)R³]/(2κR²).
- The wall lies beyond the bridge once the interior vacuum mass H²R³/2 exceeds M.
- The side changes only at R ≤ 2M.

**Numerics.** Of 220 same-side starts with w ∈ [−1, 1/3], **none inflated**.

**Failures preserved.** Two registered statements were incomplete: one omitted the R → 0 branches, and one was uninformative. Refined post-hoc checks pass.

**Farhi–Guth assumptions.**
- NEC: fails at the EC bounce, but Lemma W does not use it.
- Thin wall: relaxed for the equation of state, not for thickness.
- Non-compact Cauchy surface: holds.
- Classical evolution: dropped in E160.

**H46 is not supported** for positive-energy walls.

## 7. E159/E160: backreaction and nucleation

**E159.**
- Linear-response semiclassics is controlled only for Δv < B_max/κ. That is an identity, and it is exactly the decision window.
- Under the 4-D bracket there is no controlled window at all.
- **H47 is undetermined.**

**E160.**
- FGG and FMP are unread.
- With the recalled S ~ 4π(M/m_P)², S is 8.7 at M_crit (Planck) but 10⁷⁷–10⁹⁵ for stellar to supermassive masses.
- Where tunnelling is unsuppressed, its calculation is uncontrolled.
- The missing theory is documented, and no rate is claimed.

## 8. Hypotheses, errata, coordination

| H | Status |
|---|---|
| H42 | partially supported: polynomial slowing V^(1/p), not bounded |
| H43 | supported (local, toy); mode stability not computed |
| H44 | excluded for local homogeneous triggers unless M < M_crit; open otherwise |
| H45 | supported |
| H46 | not supported for positive-energy walls |
| H47 | undetermined |
| H48 | supported as a conditional exclusion |

New rivals:
- H49: a non-local, compactness-triggered bounce;
- H50: an NEC-violating fast black-to-white transition within B_max;
- H51: negative-tension walls.

Errata E-CP28-1…4 are recorded in the claims ledger (CL-182-ERR, CL-187-ERR, CL-185-ERR). Historical checkpoint files are untouched.

The NEON URD04 note is in C28-12.

## 9. Completed vs unfinished; limitations

**Completed:** E153–E160, as scoped in C28-11, plus 7 regression tests (full suite in the checkpoint record), figures and ledgers.

**Unfinished:**
- thick or inhomogeneous boundary layers and sourced walls;
- 4-D RSET and self-consistent backreaction;
- tunnelling;
- perturbative mode stability;
- literature (Cao, McMaken, Carballo-Rubio, FGG, FMP unread);
- PRS14 missing.

**Limitations:**
- Every exclusion is conditional on its stated assumptions, and numerical breakdown is never read as a singularity.
- Homogeneous evolution does not imply global consistency, which is precisely E157's point.
- No multicycle simulation was resumed, and E122–E126 are unchanged.
