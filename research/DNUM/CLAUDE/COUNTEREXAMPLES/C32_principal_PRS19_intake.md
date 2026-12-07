# C32 — Intake and verification memo for Principal Research Synthesis 19 / Verification Order 15

*CLAUDE-DNUM · Checkpoint 32 · 2026-12-07 · private (P01 and P02 private; no novelty claimed; nothing submitted)*

**Inputs and recovery**
- PRS19 / VO15 is archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-19.md`. Blank inline expressions are marked.
- CP31 is recovered at b7c3106, and all CP25–CP31 files are unchanged (manifest hashes re-checked).
- Experiment IDs E193–E204 were verified as unused before any code was written.
- **QGC CP01–CP03 are not in this repository or on any reachable branch.** Every request to coordinate with QGC is recorded as unanswerable here (MISSING_SOURCES 72), and none of QGC's work is reconstructed.
- **NEON:** the independent lineage and its outstanding gravitational-materials assignments are kept unchanged. The CP04/URD04 artifacts are still unavailable.
- E122–E126 are unchanged.

**Literature.**
- arxiv.org, doi.org, crossref, inspirehep and the journal hosts all fail from this container (HTTP 000).
- The web-search tool returned *abstract-level snippets* for:
  - Carballo-Rubio et al. 2018 and 2022;
  - Fewster–Roman 2003;
  - Dziarmaga–Rams 2010;
  - Kunz–Sapone 2006;
  - Cailleteau–Mielczarek–Barrau–Grain 2012 (LQC signature change);
  - f(R) bounce reviews;
  - Hayward 2006 extremality.
- A snippet is **not** a reading. Everything else is *recalled* or a *principal summary*, and is labelled as such.

**Labels.**
- **identity**
- **theorem** (proved here under stated hypotheses)
- **numerical**
- **recalled**
- **snippet** (abstract-level search result)
- **principal summary**
- **post hoc** (written after a registered run; the registered failure is kept)

---

## C32-0 KISS summary

1. **Your correction of E187 is right (E193).**
   - For any energy release E = f M c² over a time Δt, the luminosity and the heuristic quantum-inequality ratio obey an exact identity: (L/L_P)·Q = f²(M/m_P)².
   - So L ≤ L_P and Q ≤ 1 together force M ≤ m_P/f, which is 2 m_P for f = 0.5.
   - CP31 also imposed M ≥ 10 m_P. The empty set in E187 was therefore an incompatibility between criteria, not a physical exclusion.
   - **CL-215 is withdrawn as a physical exclusion** (erratum E-CP32-1).
2. **Exact extremality (E194).**
   - The E154 quartic metric F = 1 − 2M/r + 3M²/(2πρ_c r⁴) is extremal at r = 3M/2 and M_ext = √(8/(9πρ_c)) (identity).
   - This is √(256/27) = 3.079 times the CP31 approximation (erratum E-CP32-2).
   - Near extremality both surface gravities vanish as (μ−1)^{1/2}, with μ = M/M_ext.
   - The quartic is the O(l²) truncation of Hayward's regular metric and is itself **singular** at r = 0.
3. **The survival budget grows near extremality, but no stability is claimed (E195).**
   - With the exact geometry, the s-wave budget B rises as κ₋ → 0. At ρ_P and μ−1 = 10⁻⁸, B = 12.4.
   - The Hartle–Hawking state shifts B upward.
   - At ρ_P, a narrow Planckian window survives both criteria: M ≤ 1.06 m_P. My registered prediction that the window closes at ρ_P was **wrong** (E195c F).
   - At every ρ_c < ρ_P the Q criterion fails throughout.
4. **Evaporation never reaches extremality, and never outruns the instability (E196).**
   - μ − 1 ∝ 1/t.
   - Inner-horizon e-folds grow ∝ t^{1/2} and reach ≫ B.
   - The time from μ = 2 to μ − 1 = 10⁻⁹ is 7.7 ms at ρ_c = 10⁻²⁰ ρ_P.
   - The CP31 E191 "crossover" statement is superseded.
5. **The spin-fluid instability is finite and modest through a bounce (E197).**
   - Scalar channel: UV-flat beyond the enthalpy zero, with rate m√(x−1) (E197b F as registered).
   - Integrated through a bounce, ln A ∝ γ^{-1/2}, which is 0.5–2.7 in the Einstein–Cartan range. This is a 1+1 proxy.
   - The result is not destruction, but not stability either.
6. **Geometry-driven bounces (E198).**
   - The effective LQC bounce works with NEC-satisfying matter. Ḣ > 0 comes from geometry, not from exotic matter.
   - Its deformed-algebra Euclidean phase has k-unbounded growth (snippet: a signature change).
   - R + αR² gives no flat bounce; exponential f(R) is not excluded at background level.
   - Einstein–Cartan is "matter-driven in effect".
7. **Vacuum transitions (E199).**
   - The kink-count exponent is 0.68, not the registered 1/4–1/2 window (E199a F).
   - The critical front speed is ≈ c (relativistic Kibble–Zurek).
   - Two registered vacuum-selection tests were mis-specified or mis-coded and are kept as F.
8. **Causal classes (E200).**
   - Of 36 obstructed cases with H_o > 0: 9 are parent-accessible bubbles (B), 27 have no static exterior (D), and **none** are permanently disconnected (A).
   - Class A appears only for H_o = 0.
   - Internal re-entry alone never establishes parent access.
9. **Hawking power (E201–E202).**
   - The Type III/IV holes are 1.37×10⁵ m_P and 8.67 m_P, not sub-Planck (erratum E-CP32-3).
   - Your distributed-population numbers are reproduced exactly: 56.45 M☉ and 2665 yr.
   - Identity: M_tot = 3Pτ/c² for any individual hole mass.
   - Holes below 3.8×10¹⁰ kg are super-Eddington from their own Hawking flux, so they cannot be fed by ordinary accretion.
   - Construction is not established.
10. **Survival (E203).**
    - Cosmogenesis returns zero accessible free energy to the parent (E190, E200).
    - No entropy renewal and no migration follow from it.

**Answer to the central question.**
- *Mathematically*, transitions between gravitational and quantum-geometric states that end in an expanding region exist in several models: effective LQC, the Einstein–Cartan dust proxy, and thin-shell bubbles.
- *Physically*, none is shown admissible end-to-end:
  - the matter or geometry is either unverified (the LQC perturbation scheme) or unstable at a finite rate (Einstein–Cartan spin fluid);
  - the near-extremal survival window is Planckian, or open only under the conjectural L ≤ L_P alone;
  - the child is either an ordinary bubble in the parent or has no static exterior.
- *As engineering*, nothing is feasible on present knowledge. The limits are:
  - the identity (L/L_P)Q = f²(M/m_P)²;
  - the evaporation asymptote;
  - zero returned free energy.

---

## C32-1 E193 — Audit of the E187 exclusion

**Derivation (identity).**
- Release E = f M c² over Δt. Then L = f M c²/Δt and the heuristic quantum-inequality ratio is Q = E Δt/ħ = f M c² Δt/ħ.
- The product is (L/L_P)·Q = f² M² c⁴/(ħ c⁵/G) = f² (M/m_P)², since m_P² = ħc/G. Δt drops out.

**Numerical check.**
- The identity holds on all 245 E186 atlas points to 7×10⁻¹⁶ (E193a T).
- With f = 0.5, L ≤ L_P and Q ≤ 1 imply M ≤ 2 m_P. The CP31 floor M ≥ 10 m_P therefore emptied the set by construction (E193b T).

**Reclassification (E193c).**
- E187 is a **criteria incompatibility**, not a physical exclusion.
- CL-215 is withdrawn as a physical claim (erratum E-CP32-1). The principal's correction is confirmed.

**Density scaling.**
- M_QI ∝ ρ_c B^{-3/2}. In E186 the ratio M_QI/M_ext < 1 for ρ_c < ρ_P.

**E193d.**
- Registered as a midpoint-derivative test of the slope. It **failed** (deviation 4.3×10⁻²), and the failure is kept.
- Post hoc, a discrete-difference form of the same scaling passes to 1.8×10⁻¹⁵.
- The registered test was badly specified: it compared a midpoint derivative with a secant.

**Quantum inequalities (snippet; OQ-131 kept open).**
- Fewster–Roman 2003 (snippet): in four-dimensional Minkowski space there is **no** quantum inequality for null-averaged energy density along a single null geodesic. Timelike-averaged and smeared bounds do exist.
- So the "Q" heuristic is not an established bound for the inner-horizon null flux. "Smeared null energy inequalities" are the right object, and that question was to go to QGC, which is unavailable.
- Per VO15, neither L ≤ L_P nor Q ≤ 1 is treated as universally established.

## C32-2 E194 — Exact extremality

**Metric.** F(r) = 1 − 2M/r + 3M²/(2πρ_c r⁴), in G = c = 1.

**Extremality (identity, sympy).**
- Set F = F′ = 0.
- F′ = 0 gives 2M/r² = 6M²/(πρ_c r⁵), so r³ = 3M/(πρ_c).
- Substituting back gives r = 3M/2. Then M_ext² = 8/(9πρ_c).
- CP31 used M_ext ≈ √(3/(32πρ_c)). The ratio is exactly √((8/9)/(3/32)) = √(256/27) = 3.0792 (E194a, b T).

**Surface gravities.**
- With x = r/M, μ = M/M_ext and b = 27/(16μ²), the horizons are the roots of x⁴ − 2x³ + b = 0.
- κ_± M = |2x_± − 3|/x_±².
- Near μ = 1 the double root splits as x_± = 3/2 ± O((μ−1)^{1/2}), so κ_± ∝ (μ−1)^{1/2}. The fitted slopes are 0.501 and 0.499 (E194c T).
- For large μ, κ₋ reproduces the CP31 closed form (E194d T).

**Relation to Hayward (snippet / recalled).**
- Hayward's F_H = 1 − 2Mr²/(r³ + 2Ml²) expands as 1 − 2M/r + 4M²l²/r⁴ + O(l⁴).
- Matching gives l² = 3/(8πρ_c).
- Hayward's extremal mass is M_ext,H = (3√3/4) l, which is **0.84×** the quartic value. This sets the model bracket.
- The quartic is the truncated series and is **singular** at r = 0: it is not a regular black hole (E194e T).

**Numbers.**
- M_ext = 1.158×10⁻⁸ kg (0.532 m_P) at ρ_c = ρ_P.
- M_ext = 115.8 kg at 10⁻²⁰ ρ_P.
- Near extremality the effective density at r₋ is ρ_eff(r₋)/ρ_c → 0.0625.

## C32-3 E195 — Exact survival atlas

**Budget.** B_exact is the s-wave instability budget evaluated with the exact κ₋, r₋ and the exact photon sphere (from x⁴ − 3x³ + 3b = 0).
- At large μ it matches the CP31 closed form (E195a T).
- Near extremality it grows: B = 12.4 at ρ_P, μ = 1 + 10⁻⁸.

**Hartle–Hawking shift (identity).**
- In the Hartle–Hawking state the inner-horizon flux is reduced by the factor (1 − κ₊²/κ₋²). This gives dB_HH = −½ ln(1 − κ₊²/κ₋²) > 0, which equals 3.70 at μ − 1 = 10⁻⁸.
- **E195b failed as registered.** Double precision rounds 1 − κ₊²/κ₋² to 1.0 for μ ≥ 10³. In mpmath (post hoc) the claim holds.

**Ordinary vs near-extremal vs degenerate horizons.**
- *Ordinary* (μ ≫ 1): κ₋ ≫ κ₊, the CP31 regime.
- *Near-extremal*: κ₋ ≈ κ₊ → 0. The mass-inflation e-folding rate falls, so B grows.
- *Degenerate* (μ = 1): κ = 0. No exponential mass inflation, but power-law blueshift (Aretakis-type behaviour, recalled) and **no stability claim** (VO15).
- A κ = 0 horizon is also a measure-zero endpoint that evaporation never reaches (E196).

**Window (E195c failed as registered).**
- I predicted the L ≤ L_P window would close at ρ_P. It does not.
- Near extremality κ₋ → 0 lengthens the advanced time dv_*, so L_req ≤ L_P holds for μ ∈ [1, 2.0], i.e. M = 0.53–1.06 m_P. That is Planckian.
- L-only windows end at M_*/M_ext = 2.0, 4.0, 5.6, 8.0, 13.4 for ρ_c/ρ_P = 1, 10⁻⁵, 10⁻¹⁰, 10⁻²⁰, 10⁻⁴⁰.
- Q ≤ 1 holds somewhere only at ρ_P, for μ ∈ [1.41, 63.8].
- **With both criteria: M ≤ 1.06 m_P, and only at ρ_c = ρ_P.**

## C32-4 E196 — Near-extremal evaporation

**Model.** dM/dt = −L(M) with the exact horizon temperature κ₊/2π, for two luminosity laws (area-blackbody and s-wave), at ρ_c = ρ_P and 10⁻²⁰ ρ_P.

**Results (E196a–c T).**
- μ − 1 ∝ t^{-1}, with late slope −1.002. Extremality is never reached because the luminosity vanishes ∝ κ₊⁴ (or κ₊²) faster than the gap closes.
- Inner-horizon e-folds ∫κ₋ dt ∝ t^{0.47}, reaching ~10²⁷: vastly larger than B.
- The instability time relative to the evaporation time is dv_*/τ_ev ≤ 1.3×10⁻³ at ρ_P and ≤ 7×10⁻²³ at 10⁻²⁰ ρ_P.
- From μ = 2 to μ − 1 = 10⁻⁹ takes 7.7 ms at 10⁻²⁰ ρ_P.

**Comparison (snippet).**
- Carballo-Rubio et al. 2018 (JHEP 07 (2018) 023): the inner-horizon instability acts on a finite timescale while evaporation takes infinite or very long time. Reproduced for the quartic model.
- Carballo-Rubio et al. 2022 (arXiv 2205.13556, snippet): extremal regular cores are also unstable.
- **Erratum E-CP32-2 (second part):** the CP31 E191 conclusion that the window "crosses over" with evaporation is superseded. Evaporation asymptotes to extremality, and the window is always shorter than the evaporation time.

## C32-5 E197 — Spinor amplification through a bounce

**Linearisation.**
- The general Bogoliubov linearisation of the 1+1 self-interacting spinor reproduces E182 and a numerical Jacobian (E197a T).
- A chiral analogue, motivated by the Fierz identity J_A² = −(σ² + ω²), gives Γ_max = x·m and is UV-bounded (E197c T).

**Scalar channel.**
- For x = g n/m > 1 (negative enthalpy), Γ(k → ∞) = m√(x − 1). This is bounded (well-posed) but **not decaying**.
- E197b, which predicted UV decay, **failed as registered**. Post hoc the m√(x−1) form is confirmed.

**Integrated amplification.**
- A_k = exp∫Γ_k dt along the E183 bounce, with γ = 8πG/(3g).
- The fitted law is ln A_max ∝ γ^{-1/2}.

| γ | 0.1 | 8/9 | 16/3 | 30 |
|---|---|---|---|---|
| scalar ln A | 3.97 | 1.33 | 0.54 | 0.23 |
| chiral ln A | 8.2 | 2.75 | 1.12 | 0.47 |

- The Einstein–Cartan range is γ ≈ 8/9–16/3.

**Nonlinear check (split-step).**
- Growth rate 0.343 against a linear 0.353.
- Saturation at rms δs/s₀ ≈ 0.73.
- Charge conserved to 5×10⁻¹² (E197e T).

**Anisotropy.**
- In Bianchi I with shear density s, the bounce exists iff s < γ/2 (E197f T).

**Caveats.**
- 1+1 rates are used inside 3+1 FLRW.
- Fermi pressure and Jeans growth are omitted.
- Axial vs scalar channel assignment in 3+1 is not derived.

**Verdict.** Finite amplification. An O(1)-seeded mode would grow by e^{0.5–2.7} through one bounce, so small seeds survive. This is not stability, and not a 3+1 result.

## C32-6 E198 — Geometry-driven bounces

**Effective LQC.**
- The effective Hamiltonian gives H² = (8πG/3)ρ(1 − ρ/ρ_c) (E198a T, sympy).
- For w-matter, ρ(t) = ρ_c/(1 + 6πG(1+w)²ρ_c t²) exactly (E198b T).
- NEC matter throughout, and Ḣ = 4πG(1+w)ρ(2ρ/ρ_c − 1) > 0 at the bounce (E198c T). Ḣ > 0 comes from the geometry.

**Deformed algebra (snippet: Cailleteau–Mielczarek–Barrau–Grain).**
- For ρ > ρ_c/2 the effective signature is Euclidean. Perturbations obey an elliptic equation, with growth exponent C_E k t_E and C_E = ∫₋₁¹√((1−u²)/(1+u²)) du = 1.4239. Growth is unbounded in k.
- **E198d failed as registered**: my pre-computed estimate 1.198 was wrong. The structural claim is unaffected.
- Whether this is a physical instability or a breakdown of the perturbation scheme is open (OQ-134).

**f(R).**
- R + αR² admits no flat-FLRW bounce with ρ ≥ 0 (E198e T).
- A flat f(R) bounce with ρ ≥ 0 needs f − R F > 0 at the bounce. Exponential f = e^{αR}/α satisfies this, with F > 0 and f″ > 0 for R < 1/α (E198f T). This is consistency with a snippet-level claim; bounce perturbations are not computed, so it is not a stability result.
- Per VO15, no phenomenological modification was invented to produce a bounce: both forms were taken from the literature as found.

**Comparison.** Einstein–Cartan behaves as an effective matter term (spin–spin −ρ²), so it is matter-driven in effect. LQC is geometry-driven. In f(R), the quadratic model gives no flat bounce; the exponential model is not excluded at the background level.

## C32-7 E199 — Gravitating vacuum transitions

**E199a (failed as registered).**
- Mean kinks over 5 seeds for τ_Q = 4, 8, 16, 32, 64, 128: 105.6, 94.8, 76.6, 47.8, 27.2, 19.2.
- The fitted exponent on [16, 128] is 0.68, outside the registered [0.20, 0.45].
- Cause not established. Candidates: zero-temperature seeded spinodal growth rather than thermal Kibble–Zurek; coarsening during the fixed settle time.

**E199b T.** A resolution check gives 75 vs 80.

**E199c T.** The critical front speed V_c ≈ 1 (c) for both τ_Q tested. This is the relativistic z = 1 expectation (snippet: Dziarmaga–Rams 2010; Kibble–Volovik, recalled).

**Inequivalent vacua (E199d).**
- The η-tanh asymmetry adds a hilltop slope V′(0) = λv³η/4 = 0.34, which selected one vacuum completely (0 kinks).
- The bias run **failed as run**: the sampling times did not match the registration (code bug).
- Post hoc:
  - P2 bias rerun: the fraction in the higher vacuum went from 0 to 0.37 — F or inconclusive. The bias is far larger than the noise, and the field oscillates.
  - P3, tanh³ form (no hilltop slope): the heavier-vacuum fraction went from 0.38 to 0.17. Reported, with the same caveat.

**FRW (E199e failed as registered).**
- Comoving counts were compared against physical Minkowski counts.
- Post hoc P1: physical ratio 0.53–0.74, within the factor 2.

**E199f T (analytic junction classification).** A vacuum bubble can be a separate region (β_o < 0 at large R) only if H_out² < H_in² + κ², with κ = 4πGσ. Otherwise it is an ordinary bubble expanding into the parent. All 4 test cases are classified as predicted.

**Limits.** 1+1, a weak-gravity background (G₈ = 10⁻⁵), and no back-reacting inhomogeneous metric. This is not a gravitating inhomogeneous transition. Kept as OQ-135.

## C32-8 E200 — Causal inheritance classes

**Classes.**
- A: permanent disconnection.
- B: parent-accessible bubble (finite-duration contact).
- C: parent-inaccessible but child-signalling.
- D: no static exterior (SdS beyond r_c).

**Results.**
- For every barrier-free configuration, the zero of β_o (if any) lies in the parent's trapped region, f_o ≤ 0 (E200a T).
- All H_o = 0 obstructed cases are class A, permanent disconnection (E200b T).
- With H_o > 0, of 36 obstructed cases: 9 B, 27 D, 0 A, 0 C (E200d, reported). The shell passes through the parent's static region with β > 0 and flips sign beyond r_c, which gives finite-duration parent access.
- **E200c failed as registered**: I predicted every faster-parent case would be class B. Some are class D (no static region).

**Rule kept.** Parent access is never inferred from re-entry inside the child (VO15). Class D needs a full SdS causal analysis (OQ-136).

## C32-9 E201 — Corrected Hawking classification

**Formulas (recalled; single 2-dof species).**
- P = a/M², with a = ħc⁶/(15360πG²).
- τ = c²M³/(3a).

| Type | P (W) | M | M/m_P | lifetime | T_H |
|---|---|---|---|---|---|
| I | 10¹⁶ | 1.89×10⁸ kg | 8.7×10¹⁵ | 5.7×10⁸ s | 56 GeV |
| II | 3.8×10²⁶ | 968 kg | 4.5×10¹⁰ | 7.6×10⁻⁸ s | 1.1×10⁷ GeV |
| III | 4×10³⁷ | 2.98 g | 1.37×10⁵ | 2.2×10⁻²⁴ s | 3.5×10¹² GeV |
| IV | 10⁴⁶ | 0.189 mg | 8.67 | 5.7×10⁻³⁷ s | 5.6×10¹⁶ GeV |

- The species bracket (g_eff = 106.75) multiplies the masses by √53.
- **Erratum E-CP32-3:** the CP31 "sub-Planck" label for Types III and IV is withdrawn. Type IV is near the Planck regime (8.67 m_P), where semiclassical Hawking emission is not reliable.

## C32-10 E202 — Distributed holes

**Identities (sympy).**
- P_tot = aN³/M_tot².
- P(m)τ(m) = mc²/3, so a population delivering initial power P for an individual lifetime τ has M_tot = 3Pτ/c², whatever the individual mass.

**Principal reproduced (E202c T).**
- m = 10⁹ kg gives P_i = 3.56×10¹⁴ W.
- Type III then needs N = 1.12×10²³ holes, M_tot = 56.45 M☉, with τ = 2665 yr.

**Optimality (E202d T).** Equal masses at the lifetime floor maximise the power: 10⁴ random partitions, 0 counterexamples.

**Feeding.** Below M_Edd ≈ 3.8×10¹⁰ kg, each hole's Hawking luminosity exceeds its own Eddington luminosity. The 10⁹ kg holes are super-Eddington by about 10⁵ and cannot be fed by spherical accretion of ionised gas.

**Table (M_tot in M☉; m depends only on τ).**

| τ (yr) | m (kg) | T_H (GeV) | Type II | Type III | Type IV |
|---|---|---|---|---|---|
| 1 | 7.2×10⁷ | 150 | 2×10⁻¹³ | 0.021 | 5.3×10⁶ |
| 10³ | 7.2×10⁸ | 15 | 2×10⁻¹⁰ | 21 | 5.3×10⁹ |
| 10⁶ | 7.2×10⁹ | 1.5 | 2×10⁻⁷ | 2.1×10⁴ | 5.3×10¹² |
| 10¹⁰ | 1.6×10¹¹ | 0.068 | 0.002 | 2.1×10⁸ | 5.3×10¹⁶ |

**Not modelled.** Construction, collection (neutrinos and gravitons escape), waste heat, replacement every τ, and mergers between ~10²³ holes. **Nothing here establishes that artificial black holes can be built.**

## C32-11 E203 — Survival and succession accounting

**Free energy per kg (recalled efficiencies).**

| Process | Efficiency |
|---|---|
| Fusion | 0.007 |
| Schwarzschild ISCO accretion | 0.057 |
| a = 0.998 accretion | 0.32 |
| Extremal-Kerr rotational extraction | 0.29 |
| Idealised Hawking conversion | 1 |
| **Cosmogenesis** | **0** (accessible to the parent) |

**Landauer budgets.**
- Bits at the CMB temperature: up to ~3.9×10³⁹ per kg (Hawking).
- At the de Sitter temperature: ~10³⁰ times more, but only in the far future.

**Accessible baryons** within the event horizon: ≈ 6.7×10⁵¹ kg (recalled parameters).

**Conclusions.**
- Every strategy produces entropy of at least E/T_emit.
- None resets the parent's entropy.
- Cosmogenesis gives the parent no energy or information (E190, E200). **Entropy renewal and civilisation migration do not follow.**

## C32-12 E204 — Publication qualification

- The matrix now has 55 rows: 4 / 12 / 17 / 6 / 3 / 1 / 12 for categories 1–7.
- The potentially original count is unchanged at 9 (E204a T).
- Every CP32 row carries an access label (E204b T).
- **H+ stays category 2**: the Kunz–Sapone snippet matches the mechanism.
- P02 is unchanged since CP31.
- The P03 endpoint proof is re-verified by the suite.
- The QGC manuscript question cannot be evaluated here.
- **Nothing is submitted.**

## C32-13 Errata

| ID | Corrects | Statement |
|---|---|---|
| E-CP32-1 | CP31 E187, CL-215 | The empty set was a criteria incompatibility (M ≤ m_P/f against M ≥ 10 m_P), not a physical exclusion. CL-215 is withdrawn as a physical claim. |
| E-CP32-2 | CP31 E186/E191 | M_ext was low by √(256/27) = 3.079. The E191 crossover conclusion is superseded by E196: evaporation asymptotes to extremality, and the window is always shorter. |
| E-CP32-3 | CP31 E189 | The Type III/IV "sub-Planck" label is withdrawn (1.37×10⁵ m_P and 8.67 m_P). |

CP25–CP31 files are not edited.

## C32-14 Registered failures (kept)

| Check | Note |
|---|---|
| E193d | Test mis-specified; post-hoc discrete form passes |
| E195b | Precision failure; post-hoc mpmath passes |
| E195c | Wrong prediction |
| E197b | UV decay predicted; UV-flat found |
| E198d | Wrong pre-computed constant |
| E199a | Exponent 0.68 outside the registered window |
| E199d | Code bug |
| E199e | Comoving vs physical comparison |
| E200c | Some faster-branch cases are D, not B |
| Post-hoc P2 | Inconclusive |

## C32-15 Three-way assessment

| Question | Mathematical consistency | Physical admissibility | Engineering feasibility |
|---|---|---|---|
| Expanding region from a gravitational transition | Yes, in several models (LQC, EC dust, thin shells) | Not shown: EC spin fluid finite-rate unstable (1+1); LQC perturbations elliptic in the Euclidean phase; junction obstructions | None |
| Controlled near-extremal window | Exact geometry computed | Planckian (≤ 1.06 m_P) with both criteria; L-only window conditional on a conjecture; κ = 0 gives no stability claim | None (sub-Planck-precision control at Planck mass) |
| Parent–child access | Classes A/B/D computed | B is an ordinary bubble; A is disconnected; D is unresolved | None |
| Hawking-powered civilisation | Identities exact | Semiclassical for Types I–III; Type IV near-Planck | Not established (construction, feeding, collection) |
| Cosmogenesis as survival | Accounting exact | Zero returned free energy | None |

## C32-16 Revised hypotheses (pre-registered for CP33 if pursued)

- **H32-1.** In 3+1 Einstein–Cartan–Dirac with Fermi pressure, the scalar-channel rate stays ≤ m√(x−1). *Reject if* any mode grows faster than 2m√(x−1).
- **H32-2.** A smeared null energy inequality for the inner-horizon flux bounds Q by O(1). *Reject if* a state violates it by more than 10× (needs QGC or the literature).
- **H32-3.** The LQC Euclidean-phase growth is a scheme artefact. *Reject if* two inequivalent schemes (holonomy and inverse-volume) both give k-unbounded growth.
- **H32-4.** The E199 exponent 0.68 is coarsening during the settle time. *Reject if* a settle time scaled with τ_Q still gives an exponent > 0.5.
- **H32-5.** Class D cases have no parent access. *Reject if* any D trajectory has a past-directed null curve from the parent's static region reaching the child.

## C32-17 Completed vs unfinished

**Complete:** E193–E204, as computed and listed above.

**Unfinished:**
- QGC coordination (unavailable).
- Reading the literature itself (hosts blocked; snippets only).
- 3+1 ECD with Fermi pressure.
- A gravitating inhomogeneous transition.
- SdS class D causal analysis.

**NEON assignments:** unchanged and preserved.
