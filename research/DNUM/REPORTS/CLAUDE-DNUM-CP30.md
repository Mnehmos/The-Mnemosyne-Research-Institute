# CLAUDE-DNUM Checkpoint 30

*2026-12-07. Response to Principal Research Synthesis 17 (Verification Order 13). Private; nothing submitted; no novelty claimed. NEON URD04 and the CP04 artifacts are unavailable and nothing from them is reconstructed. All primary literature named in VO13 is unread (network). The detailed write-up is `CLAUDE/COUNTEREXAMPLES/C30_principal_PRS17_intake.md`, cited below as C30-n.*

![CP30 overview](../FIGURES/CLAUDE-DNUM-CP30_overview.png)

## Headline

**Central question.** Do physically sourced, causally propagating phase transitions permit cosmogenesis when the collapsing system and its cosmological environment are evolved consistently?

**Answer: not established, and not excluded in general.**

1. **The CP29 causal-front obstruction is withdrawn (E171).** The principal's corrected criterion v_req = χ_b/∫dt/a is reproduced to 0.1%: 0.911, 1.481, 0.848, 1.378. Two of the four trapped boundaries are reachable below c, and the answer depends on the chosen transition window.
2. **Density-triggered transitions need no front (E172).** Each point switches on its own density. The field equation has light-cone characteristics, and the apparent front is a phase velocity.
3. **The decisive evolution could not be run (E173).** The spin-tied fluid that produced the E167/CI18 bounce has c_s² < 0 (Hadamard ill-posed) or c_s² > 1 at **every** density along its path. As VO13 instructs, the inhomogeneous evolution was stopped.
   - **Proposition H:** a well-posed, causal spin-tied bounce requires stiff bare matter.
4. **Cosmological parents do not remove the junction obstruction (E175).** It persists with M → δM and H_in² → H_in² − H_ext² (Lemma W_c). It disappears only if the parent expands at least as fast as the child.
5. **The child's own event horizon cuts off parent accretion (E176)**, within a few e-folds of the bounce or at the bounce itself. This restricts the original DNUM accretion mechanism.
6. **X29 becomes the conditional classification X30 (E178).** It has nine proved propositions and is **not exhaustive**.

## Results

| Exp | Result | Type | Verdicts |
|---|---|---|---|
| E171 | v_req = χ_b/Δχ_light reproduces 0.911/1.481/0.848/1.378. Window 0.99v→0.01v: all < 1. **CP29 claim withdrawn (E-CP30-1)** | identity + numerical | a–c T; d → withdraw |
| E172 | Principal symbol −k_t² + k_x². Local trigger exact as V → ∞; lag within 10% of homogeneous for V ≥ 3, fails near V ≈ 1 | numerical (1+1 Minkowski) | a T; **b F, c F** (post-hoc T); **d not run** |
| E173 | c_s² = −2αn/(A − 2αn): ill-posed on 74%, superluminal on 26% of the E167 path. Hadamard blow-up grows without bound with N. Prop H (0/1561 violations). **Evolution stopped** | identity + theorem + numerical | a–e T (declared output-form deviation in c/d) |
| E174 | Window B_max/κ₋ (memo erratum E-CP30-2). M/2 ↔ C_i = 2; table for C = 1.01–1000. **Lemma E′** (kinematic): Δm/m ≥ 1 − 1/C. Four quantities separated | theorem + sympy + numerical | a, b, d T; **c F** (start untrapped; post-hoc T) |
| E175 | 2m/R = H²R². **Lemma W_c**: R_*³ = 2δM/(H_in² + κ² − H_ext²). LTB-in-EdS control: BH horizons R = 0.015–0.50, cosmological R = 38–47, untrapped band | identity + exact model | a, c T; **b vacuous**, post-hoc 1 **F**, post-hoc 2 T |
| E176 | E166: two-way contact, re-expansion into the parent. E167 child: isolation 3.5 / 1.6 e-folds after the bounce (χ_b = 0.05 / 0.3); from the bounce for χ_b ≥ 0.8 | numerical | a, b T |
| E177 | 12 phantom solutions: Hamiltonian residual ≤ 2.5×10⁻⁷, masses exact (OQ-123 resolved). Ulvestad–Albrecht unread; no tunnelling assumed | numerical | a, b T |
| E178 | X29 → X30: P1–P8 with hypotheses, proofs and out-of-domain counterexamples. Route (d) superluminal withdrawn; six routes open | audit | a T |
| E179 | State and approximation specified; no 4-D RSET. Parent-background change of the influx ≤ 2.9×10⁻³⁸ in ln ρ | estimate | a T |
| E180 | 33-row originality matrix, 7 categories (3/5/8/6/3/1/7), no percentages | audit | a T |

## The corrected causality picture

![E167 conformal diagram](../FIGURES/CLAUDE-DNUM-CP30_conformal.png)

The computed (χ, η) diagram of the sustained E167 run:
- The light cone leaving the centre at the start of the transition reaches χ = 0.8 before the transition ends. It reaches χ = 1.3 only after the bounce.
- After the bounce the child's event horizon shrinks in comoving terms, so later parent rays cannot reach the centre (E176).

## Errata

| ID | Correction |
|---|---|
| E-CP30-1 (CL-201-ERR) | CP29 "v_req = R_b(t_i)/Δt; v_req > 1 iff trapped" withdrawn. Use χ_b/∫dt/a, which is window dependent |
| E-CP30-2 (CL-204) | C29 memo "Δv = 2B_max/κ₋" → B_max/κ₋ (as in the code); no number changes |

CP25–CP29 files are unchanged (hashes valid). The CP29 regression test still checks stored CP29 data and is annotated in `TESTS/test_cp30_regressions.py`.

## Strongest defensible restrictions (X30, conditional)

Assumptions: spherical symmetry and Einstein-form effective dynamics.
1. An anti-trapped region larger than 2M on an AF, R-monotone slice needs DEC violation outside the marginal sphere (Corollary T).
2. Re-expansion of collapsed outgoing rays needs T_kk < 0 on them and an enclosed mass loss Δm ≥ m − R/2 (Raychaudhuri; Lemma E′).
3. Homogeneous local triggers cannot sense trapping. Inhomogeneous local triggers are allowed and need no front.
4. In cosmological parents, thin-shell children with H_in² + κ² > H_ext² are confined to R < R_* (Lemma W_c).
5. A well-posed, causal spin-tied bounce needs stiff bare matter (Prop H).

**Not exhaustive.** Open routes:
- a faster-expanding parent;
- non-spherical dynamics;
- non-Einstein-form theories;
- initial data with necks or anti-trapped regions;
- quantum nucleation;
- independent spin fields.

## Hypotheses

| Hypothesis | CP30 status |
|---|---|
| Trapped transition fronts must be superluminal | **refuted** (E171) |
| Local distributed transitions avoid centre-origin restrictions | supported for density triggers in 1+1 Minkowski; untested with gravity |
| Non-AF parents remove formation restrictions | **partly no**: the obstruction persists unless H_ext² ≥ H_in² + κ² |
| The spin-tied fluid is a well-posed inhomogeneous model | **refuted** (E173) |
| Temporary horizons eliminate blueshift instability | rejected (E166, E179) |
| Thick walls remove negative-energy requirements | rejected for the tested class; constraints rechecked (E177) |
| Quantum tunnelling permits cosmogenesis | unresolved (no action specified) |
| X29 excludes all classical spherical mechanisms | not established → X30 |

## Publication and originality

The full matrix is in `DATA/E178_180_audits.json` (C30-10). Rows by category:

| Category | Rows |
|---|---|
| prior art | 3 |
| reproduction | 5 |
| new application | 8 |
| potential extension | 6 |
| potential theorem | 3 |
| speculative | 1 |
| withdrawn | 7 |

The counting rule is one row per claim; no percentages are given.

Readiness: P02 > P03 > P01. All three need the closest literature read and external review. **No submission without explicit authorisation.** P01 and P02 remain private.

## Completed versus unfinished

**Completed:**
- E171, E174, E176, E177, E178, E179, E180;
- E172 (1+1 Minkowski);
- E173 (gate; evolution stopped by design);
- E175 (analytic + LTB control).

**Failed or vacuous checks kept:** E172b, E172c, E172d (not run), E174c, E175b (vacuous) and its post-hoc 1.

**Unfinished:**

| Item | Tracked as |
|---|---|
| Well-posed matter model and smooth inhomogeneous collapse-to-ignition | OQ-126 |
| E172 with gravity and post-bounce domain walls | OQ-127 |
| McVittie/SdS numerics | OQ-128 |
| Lemma W_c faster-parent branch and thick-wall version | OQ-129 |
| Ulvestad–Albrecht reproduction and Easson comparison | MS 69–70 |
| 4-D RSET | — |
| Literature reading (all sources) | — |
| E122–E126 | unchanged |
| NEON CP04 | unavailable |

No multicycle simulations were run.

**Verification:**
- Tests: `TESTS/test_cp30_regressions.py` (8). The full suite passes (217).
- Code: `CLAUDE/EXPERIMENTS/E171…E180`, `make_figures_cp30.py`.
- Data: `DATA/E171–E180 *.json`.
