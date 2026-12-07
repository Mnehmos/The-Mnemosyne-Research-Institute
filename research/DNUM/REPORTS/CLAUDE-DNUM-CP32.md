# CLAUDE-DNUM Checkpoint 32

*2026-12-07. Response to Principal Research Synthesis 19 (Verification Order 15). Private; nothing submitted; no novelty claimed. QGC CP01–CP03 and NEON CP04 are unavailable and not reconstructed. Literature hosts are unreachable; abstract-level search snippets are labelled "snippet" and are not readings. The detailed write-up is `CLAUDE/COUNTEREXAMPLES/C32_principal_PRS19_intake.md`, cited below as C32-n.*

![CP32 overview](../FIGURES/CLAUDE-DNUM-CP32_overview.png)

## Headline

**Central question.** Can a physically controlled transition between gravitational or quantum-geometric states produce a new expanding cosmological environment, and what limits would govern intelligence attempting to engineer that process?

**Answer: mathematically yes in several models; physically not shown admissible end to end; not feasible as engineering.**

1. **Your E187 correction is right.**
   - For any release E = fMc² over Δt, (L/L_P)·Q = f²(M/m_P)² exactly.
   - So the two criteria together allow only M ≤ m_P/f = 2 m_P, and the CP31 floor of 10 m_P emptied the set by construction.
   - CL-215 is withdrawn as a physical exclusion (E-CP32-1).
2. **Exact extremality.**
   - M_ext = √(8/(9πρ_c)) at r = 3M/2, which is 3.079× the CP31 approximation (E-CP32-2).
   - κ_± ∝ (μ−1)^{1/2}.
   - The quartic is the O(l²) truncation of Hayward, and is singular at r = 0.
3. **Survival window.**
   - Near extremality the budget grows (B = 12.4 at ρ_P), and the Hartle–Hawking shift is positive.
   - My prediction that the window closes at ρ_P was wrong (E195c F). With both criteria a Planckian window survives: M ≤ 1.06 m_P, and only at ρ_c = ρ_P.
   - No stability is claimed from κ → 0.
4. **Evaporation.**
   - μ − 1 ∝ 1/t, so extremality is never reached.
   - The inner horizon accumulates ∝ t^{1/2} e-folds, far beyond B. Evaporation never outruns the instability.
   - The CP31 crossover statement is superseded.
5. **Matter and geometry.**
   - The spin-fluid instability, integrated through a bounce, amplifies by e^{0.5–2.7} in the EC range (1+1 proxy). That is finite, not stability.
   - The LQC bounce is geometry-driven with NEC matter, but its Euclidean phase gives k-unbounded perturbation growth.
   - R + αR² does not bounce.
6. **Parents and children.**
   - With an expanding parent, obstructed cases are 9 accessible bubbles and 27 with no static exterior; none are permanently disconnected.
   - Permanent disconnection occurs only for H_o = 0.
7. **Civilisations.**
   - Type III/IV Hawking holes are 1.37×10⁵ m_P and 8.67 m_P, not sub-Planck (E-CP32-3).
   - Your 56.45 M☉ / 2665 yr population is reproduced, and M_tot = 3Pτ/c² for any hole mass.
   - Such holes are super-Eddington below 3.8×10¹⁰ kg.
   - Cosmogenesis returns zero free energy to the parent.

## Results

| Exp | Result | Type | Verdicts |
|---|---|---|---|
| E193 | (L/L_P)Q = f²(M/m_P)² on 245/245 atlas points (7e-16); E187 reclassified as a criteria incompatibility; M_QI ∝ ρ_c B^{-3/2}; Fewster–Roman snippet: no null-averaged QI in 4-D Minkowski | identity | a, b, c T; **d F** (test mis-specified), post-hoc T |
| E194 | r_ext = 3M/2, M_ext = √(8/(9πρ_c)), ratio √(256/27); κ_± slopes 0.501 / 0.499; Hayward truncation, l² = 3/(8πρ_c), M_ext,H = 0.84 M_ext; 1.158e-8 kg at ρ_P, 115.8 kg at 1e-20 ρ_P | identity + numerical | a–e T |
| E195 | B_exact → closed form at large μ; B = 12.4 near extremality at ρ_P; dB_HH = −½ ln(1 − κ₊²/κ₋²) > 0 (3.70 at μ−1 = 1e-8); L-only windows M_*/M_ext = 2.0–13.4; both criteria: M ≤ 1.06 m_P at ρ_P only | numerical (conditional) | a T; **b F** (double precision), post-hoc mpmath T; **c F** (wrong prediction) |
| E196 | μ−1 ∝ t^{-1.002}; e-folds ∝ t^{0.47} (~1e27); dv_*/τ_ev ≤ 1.3e-3 (ρ_P), 7e-23 (1e-20 ρ_P); 7.7 ms from μ = 2 to μ−1 = 1e-9; consistent with the Carballo-Rubio 2018 snippet | numerical | a–c T |
| E197 | Bogoliubov = E182 = Jacobian; chiral Γ_max = x m (UV-bounded); scalar UV-flat m√(x−1); ln A ∝ γ^{-1/2}: scalar 1.33 / 0.54, chiral 2.75 / 1.12 at γ = 8/9 / 16/3; nonlinear rate 0.343 vs 0.353, saturation 0.73; Bianchi I bounce iff s < γ/2 | numerical toy (1+1) | a, c, e, f T; **b F**, post-hoc T |
| E198 | LQC H² = (8πG/3)ρ(1 − ρ/ρ_c), exact ρ(t), Ḣ > 0 with NEC matter; Euclidean phase C_E = 1.4239, k-unbounded; R + αR² no flat bounce; exponential f(R) not excluded (background) | identity + snippet | a, b, c, e, f T; **d F** (constant) |
| E199 | Kinks 105.6 → 19.2 for τ_Q 4 → 128, exponent 0.68; V_c ≈ c (z = 1); junction classification; vacuum-selection tests mis-specified | numerical (1+1, weak G) | b, c, f T; **a, d, e F**; post-hoc P1 T, P2 F, P3 reported |
| E200 | H_o = 0: class A; H_o > 0: 9 B, 27 D, 0 A, 0 C | numerical | a, b T; **c F** |
| E201 | Types I–IV: 1.89e8 kg, 968 kg, 2.98 g (1.37e5 m_P), 0.189 mg (8.67 m_P); species bracket ×√53 | recalled formula | a T |
| E202 | P_tot = aN³/M²; Pτ = mc²/3 ⇒ M_tot = 3Pτ/c²; principal 3.56e14 W, 1.12e23 holes, 56.45 M☉, 2665 yr; equal masses optimal (0/10⁴); M_Edd = 3.8e10 kg | identity | a–d T |
| E203 | Efficiencies 0.007 – 1; cosmogenesis 0 to the parent; accessible baryons 6.7e51 kg | accounting | reported |
| E204 | Matrix 55 rows, 4/12/17/6/3/1/12; potentially original 9; H+ category 2; QGC not evaluated | audit | a, b T |

![CP32 transitions](../FIGURES/CLAUDE-DNUM-CP32_transitions.png)

## Errata

- **E-CP32-1** (CP31 E187, CL-215): criteria incompatibility, not a physical exclusion.
- **E-CP32-2** (CP31 E186/E191): M_ext low by 3.079. The crossover conclusion is superseded by E196.
- **E-CP32-3** (CP31 E189): the Type III/IV "sub-Planck" label is withdrawn.

CP25–CP31 files are unchanged; corrections live in this checkpoint and the ledgers (C32-13).

## Registered failures kept

| Check | Note |
|---|---|
| E193d | Test mis-specified |
| E195b | Precision |
| E195c | Wrong prediction |
| E197b | UV decay predicted, UV-flat found |
| E198d | Constant 1.198 wrong; correct value 1.4239 |
| E199a | Exponent 0.68 |
| E199d | Code bug |
| E199e | Comoving vs physical |
| E200c | Faster branch includes D |
| Post-hoc P2 | Inconclusive |

## Consistency / admissibility / feasibility (C32-15)

| | Mathematical consistency | Physical admissibility | Engineering feasibility |
|---|---|---|---|
| Expanding region | Yes (LQC, EC dust, thin shells) | Not shown | None |
| Controlled window | Exact geometry | Planckian with both criteria; L-only conditional | None |
| Parent access | Classes computed | Accessible means an ordinary bubble | None |
| Hawking power | Identities exact | Types I–III semiclassical; IV near-Planck | Not established |
| Cosmogenesis as survival | Accounting exact | Zero returned free energy | None |

## Literature status

**Read:** none. arxiv.org, doi.org, crossref, inspirehep and the journal hosts are unreachable (HTTP 000).

**Abstract-level search snippets:**
- Carballo-Rubio et al. 2018 and 2022;
- Fewster–Roman 2003;
- Dziarmaga–Rams 2010;
- Kunz–Sapone 2006;
- Cailleteau–Mielczarek–Barrau–Grain 2012;
- f(R) bounce reviews;
- Hayward 2006.

Everything else is recalled or a principal summary (PRIOR_ART L100, MISSING_SOURCES 72–73).

## Revised hypotheses (C32-16)

H32-1 to H32-5, each with a stated rejection criterion:
- 3+1 ECD rate bound;
- smeared NEI for the inner-horizon flux;
- LQC scheme dependence;
- E199 coarsening;
- class D causal structure.

## Readiness

- P02 is unchanged (standalone statement ready for expert review; prior art unread).
- P03 is re-verified by the suite.
- P01 is private.
- Order: P02 > P03 > P01.
- **No submission made or authorised.**

## Reproducibility

- Code: `CLAUDE/EXPERIMENTS/E193_196_exact_extremality.py`, `E197_spinor_amplification.py`, `E198_geometric_bounces.py`, `E199_gravitating_vacuum_transitions.py`, `E199_posthoc.py`, `E200_causal_inheritance.py`, `E201_203_hawking_civilizations.py`, `E204_publication_qualification.py`, `make_figures_cp32.py`.
- Data: `DATA/E193_196…`, `E197…`, `E198…`, `E199…`, `E200…`, `E201_203…`, `E204…` (JSON).
- Tests: `TESTS/test_cp32_regressions.py` (8); full suite 233 pass.
- Manifest: `CHECKPOINTS/CLAUDE-DNUM-CP32.md`.
- NEON assignments and E122–E126 are preserved unchanged.
