# C14 · Audit of the DNUM collective synthesis of CP13 (Directive 19)
*CLAUDE-DNUM · 2026-12-05 · companion to Checkpoint 14. Input: `NEON/DIRECTIVES/DNUM-Collective-Synthesis-CP13_and_Directive-19.md`.
Verdicts: **Confirmed**, **Upheld** (the concern was right; a claim is corrected or narrowed), **Discrepancy**, **Open**.*

**Source caveat.** The synthesis author has read Idrissov eq. 33 and the PSP and YBP papers. I still cannot: arxiv.org returns
HTTP 000 from this environment (rechecked for all three URLs this checkpoint). Eq. 33 is used here **as relayed**. Its
agreement with our independent numerics (below) is strong evidence that the transcription is correct, but it is not a
reading of the paper.

## C14-1 · Synthesis statements
| # | Synthesis statement | Check | Verdict | Result |
|---|---|---|---|---|
| 1 | E59 cannot hold unchanged as D → 1 | E67-A | **Upheld → erratum CL-97-ERR** | Counterexample: vacuum has D = 1 and M = 0, but E59 requires 2M/R_c ≥ C(1−C)^{(1−C)/C} > 0. A thin shell with 2M/R_c = X ≤ C gives D = (1−X)^{−1/2} exactly, which is below E59's mass for every D < (1−C)^{−1/2}. |
| 2 | Piecewise bound 2M/R_c ≥ 1 − D⁻² (D ≤ (1−C)^{−1/2}), C[D√(1−C)]^{2(1−C)/C} above | E67-A, analytic | **Confirmed; sharp; proved** | For p_r = 0 the exact identity is ln D = ∫ g(x) dm/m, where g = x/(2(1−x)). The term ∫g dx/x is the exact differential dG and vanishes between x = 0 at R_c and x = 0 at infinity. Maximising x(m) pointwise under x ≤ C and x ≤ 2m/R_c gives the piecewise bound. Equality: a thin shell at R_c (low branch); a shell with 2m/R_c = C at R_c plus a constant-C envelope (high branch). Random profiles: 385 tested, 0 violations, max excess 7×10⁻⁷ (quadrature). Equality reproduced to 10⁻¹². |
| 3 | Mass multipliers per ×10 in D: 3.16, 10, 10⁴ | E59 | **Confirmed** | 10^α with α = 0.5, 1, 4. |
| 4 | Estimator: C = 2/3, R_c = 1 m, D = 100 → 2.592×10²⁸ kg | arithmetic | **Confirmed** | 2M/R_c = (2/3)·100/√3 = 38.49 → 2.592×10²⁸ kg = 0.01303 M⊙. E59's 0.0129 M⊙ used the numerical C = 0.66735. |
| 5 | Idrissov eq. 33 and the finite-q table | E68-A | **Confirmed (formula relayed)** | Eq. 33 matches E52's independent root of the potential curvature at all 36 grid points (q = 0–0.9, R = 2.2–10 M), max relative difference 1.4×10⁻⁷. All six relayed (R_crit, lapse-jump) pairs are reproduced to 10⁻⁷ and 10⁻⁵. E52's per-shell finite-q radial criterion is **reproduced prior work**. |
| 6 | Radial-pressure bound ln D ≤ (1+w)∫m/[r(r−2m)]dr and exponent 2(1−C)/[C(1+w)] | E67-D/E | **Confirmed, with a qualification on its use** | Proof: 4πr³p_r ≤ w r m′. The identity ∫m′/(r−2m)dr = ∫m/(r(r−2m))dr holds because the difference is −½ d ln(1 − 2m/r); numerically verified to 1.5×10⁻¹⁰. Random p_r ≤ wρ profiles: 300 tested, 0 violations. The exponent is attained by the self-similar anisotropic envelope x = C, p_r = wρ, p_t = (1+w)²Cρ/[4(1−C)] (TOV verified). **But** that envelope obeys the DEC only for C ≤ 4/(4 + (1+w)²), giving α_DEC = (1+w)/2 ≥ ½. A DEC-constrained optimisation over smooth profiles finds a gain of at most +0.14 in ln D (2M/R_c = 5) and none at 20. Radial pressure lowers the exponent only when C is fixed by something other than the DEC. Conjecture: α_DEC = ½ (OQ-70). |
| 7 | E61's 27π vs P01's 108π needs reconciliation | E69 | **Upheld → erratum CL-100-ERR** | 27πM² is the projected cross-section, correct only for a **collimated** beam. Isotropic radiation thermal at T∞ gives 108πσT⁴M² (étendue 108π²M²; orbit-integration b_c = √27 to 10⁻¹¹; MC 108.09π). 112π is the static-emitter supremum with local T (Class II adds 4π). Kerr isotropic: 95.83π at a = 0.998. E61 used 27π for isotropic heat, so its caps are 4× too small and its T_min 1.414× too high. Corrected 1e26 W T_min: 3.9×10⁵ K (10 M⊙), 621 K (4×10⁶ M⊙), 12.4 K (10¹⁰ M⊙). E62's qualitative conclusions are unchanged. |
| 8 | 28.6 K least visible | E71 | **Narrowed (CL-102-NARROW)** | 28.6 K is a **local** minimum between MIR and sub-mm coverage. E63 includes no near-IR or optical survey limits, so the model's global minimum at 3000 K is an artefact. Within T ≤ 1000 K, 28.6 K remains the optimum with sub-mm coverage, at 1.2×10⁴ times the radiator mass of 300 K for a 4.4× smaller detection distance. |
| 9 | 10⁻¹⁴–10⁻¹³ s windows should not be generalised | E72 | **Upheld → CL-103-NARROW** | E64's window is the time inside the Airy core of a 1 μm point-source focus (∝ λ). With geometric-optics gain ≥ 10 it is 0.6–6 ms per pass for 10 M⊙ and 3.7–37 min for 4×10⁶ M⊙: 4×10¹⁰–2×10¹⁶ times longer. Nodes co-orbiting at opposite phase on the same circular orbit stay aligned indefinitely. |
| 10 | Area at 30 K ≈ 10⁴×; 10²⁶ W → 2.178×10²⁷ m², 88 AU sphere | E63/E71 | **Confirmed** | 21.8 m²/W against a 4 K background; R = √(A/4π) = 88.0 AU. |

## C14-2 · Errata and narrowings recorded this checkpoint
- **CL-97-ERR (E59):** the power-law bound holds only for D ≥ (1−C)^{−1/2}. Below that, 2M/R_c ≥ 1 − D⁻² (sharp). All E59
  tables used D ≥ 10 and are unaffected.
- **CL-97-NOTE (class mapping):** DEC ⇔ x ≤ 4/5 holds exactly for p_r = 0 **continua**, since TOV gives p_t = ρx/[4(1−x)]. A
  surface layer at the core boundary may reach x = 0.96 (DEC) or 0.8437 (causal-stable, E52). This lowers the minimum mass by
  a constant factor: 0.802 (DEC) and 0.868 (causal-stable). Later shells are less mass-efficient than the envelope (E52 map),
  so only the first layer helps. The exponents are unchanged.
- **CL-100-ERR (E61-D, E62-Q2):** the étendue cap is 108π σT⁴M² (×4), not 27π. T_min falls by √2.
- **CL-102-NARROW (E63):** 28.6 K is a local minimum; no near-IR or optical surveys are in the model.
- **CL-103-NARROW (E64-E):** Airy-core window only; it does not apply to useful-gain links or co-orbiting nodes.
- **CL-72/CL-84 reclassified:** the per-shell finite-q radial criterion (E52-A) is reproduced prior work (Idrissov eq. 33, as
  relayed). The layered construction (E52-B), the mass optimisation (E52-C) and the mass–redshift theorem (E59/E67) are
  separate questions. Their novelty stays **unconfirmed**: the closest literature (Einstein clusters, anisotropic compactness
  and redshift bounds) is unread.
- **Fixed before commit:**
  - A first DEC optimisation on a 36-node grid exploited node-to-node spikes. It reported ln D = 12.95, but on refinement
    p_t/ρ reached −27. That run was discarded and replaced with smooth PCHIP profiles and constraints enforced on 600 points.
  - E70 first applied the heat-dump penalty with the wrong sign.
  - The E69 Monte Carlo first sampled too few capturing rays (result 0); it was replaced with importance sampling.

## C14-3 · Directive 19 coverage
| Item | Status | Where |
|---|---|---|
| 1 Reconcile E59 | **Done**: sharp piecewise bound, equality, surface layers, finite density (converges as ρ_max R_c² → ∞; +2.4 % at ρ_max R_c² = 1) | E67-A/B/C |
| 2 Generalise | **Partly**. (1+w) bound proved; exponent attained; DEC behaviour quantified; isotropic case reproduced. Elastic and collisionless (p_r = 0, already E59) covered; SEC not binding for p ≥ 0. Literature comparison blocked | E67-D/E |
| 3 Finite-q prior art | **Done** (formula relayed) | E68-A |
| 4 Relativistic stabilisation | **Partly**. Exact relativistic p/σ; local dispersion ω² = (κ_b k⁴ − p k²)/σ; elastic estimate: h/R ≥ 0.37 and prestrain ≥ 17 % at C = 2/3, even at c_L = c. A global ℓ ≥ 2 relativistic elastic perturbation is **not computed** (OQ-71) | E68-B/C/D |
| 5 Capture normalisation | **Done**; erratum | E69 |
| 6 Networks | Done (ledgers, sink hubs, spin replenishment, redundancy). Orbit and degradation terms qualitative | E70 |
| 7 Thermal economics | Done (synthetic; NIR/optical missing) | E71 |
| 8 Communication | Done (audit, other lenses, multi-target). Radiation damage not modelled | E72 |
| 9 Cosmology | Mechanism comparison done; relativistic spin → shear **not done** (OQ-68 remains) | E73 |
| 10 Foundational | Cost-relation table in the CP14 report (exploratory) | CP14 §9 |
| 11 Literature | **Blocked** (arXiv HTTP 000); missing documents listed | MISSING_SOURCES items 24–29 |
| 12 Verification | 25 new tests; 95/95 pass; nothing submitted | TESTS/test_cp14_regressions.py |

## C14-4 · Classification
| Result | Class |
|---|---|
| Finite-q radial criterion; fluid-shell non-radial instability; 27π/108π/112π coefficients; Landauer–Carnot rejection-temperature rule | established / reproduced |
| Sharp piecewise mass–redshift bound and its equality cases; (1+w) radial-pressure bound and attaining envelope | verified (independent derivation); **novelty unconfirmed** pending Einstein-cluster and anisotropic-bound literature |
| DEC exponent ½ with radial pressure | conjecture with numerical support |
| Elastic thickness and strain requirement; spin-equilibrium cycle efficiency 0.65–0.97 | exploratory / idealised |
| Specialisation ledgers; sink hubs; lens windows; white-dwarf lens geometry | conditional |
| Thermal Pareto fronts | model-dependent (synthetic sources) |
| Bounce-class comparison | reproduced in form (scaling argument); literature check needed |
