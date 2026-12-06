# C18 — Audit of DNUM Principal Research Checkpoint 03 (2026-12-06)

Input: `PRINCIPAL/DNUM-Principal-Research-Checkpoint-03.md`. Experiments: E83 (`DATA/E83_CL127_proof_attempt.json`), E84 (`DATA/E84_matched_throughput_audit.json`), E85 (`DATA/E85_industrial_network_optimizer.json`). Geometrized units, s = ln(r/R_c).

## C18-1 CL-127 — proved (Verification Order item 1)

| Step | Result | Evidence |
|---|---|---|
| Structure equations x′ = u − x, z′ = 2v − (u+z)(x+z)/[2(1−x)] | **Confirmed** | sympy from m′ and anisotropic TOV: residuals 0 (E83 A) |
| PR03 pointwise obstruction (x = 0.99, w = 0 gives 10) | **Confirmed** | (1+w)/√(1−x) is unbounded under the radial DEC; a proof must use v and the boundary conditions (E83 B) |
| Constrained-integral form ∫L ds ≤ 0, L = (u+z)/(1−x) − 2√2u/√(1−x) | **Confirmed** | from ln D = ½∫(u+z)/(1−x) ds and ∫dM_p/r = ½∫u/√(1−x) ds |
| Steady states | **L ≤ 0; equality only at x = ½, z = u = v = ½** | analytic (E83 C) |
| Calibration (auxiliary function) | **Found:** Φ(x,z) = −(√2/4) z/√(1−x) + b(x), b′(x) = 1 + 1/(1−x) − (3√2/2)/√(1−x) − (√2/8) x/(1−x)^{3/2} | dΦ/ds − L is linear in v (worst v = u) and in u ≥ \|z\|; u-slope = 1; at u = \|z\| the quadratics have 4AC − B² = s²(1−s²)(√2s−1)²/(2s⁶) (z > 0) and, where B < 0 (s < 0.2964), s²(1−7s²−2s⁴)/(2s⁶) ≥ 0 (valid for s ≤ 0.3708); vacuum needs b′ ≤ 0 (max b′ = −0.1213). Rederived independently in `TESTS/test_cp18_regressions.py` |
| Uniqueness of the coefficient | Affine-in-z calibrations exist only for k = √2/4; at x = ½ the admissible b′ band pinches to −¼ | E83 D (scan of k, finer grid); figure (a) |
| Boundary terms | Φ = 0 at the cavity wall/regular centre (x = z = 0) and at infinity | so ∫L ds ≤ ΔΦ = 0 |
| **Theorem** | Static, spherically symmetric, horizonless, asymptotically flat, piecewise-C¹ DEC matter (ρ ≥ \|p_r\|, \|p_t\|) outside a flat cavity or a regular centre: **ln D ≤ 2√2 (G/c²) ∫dM_p/r**, hence **M_p ≥ c²R_c ln D/(2√2 G)** | E83 D2 |
| Thin shells | Vacuum-bounded DEC shells: certificate jump J − Δb ≤ −2.1×10⁻⁷ (numerical over the shell family). Shells embedded in matter: covered only as limits of continuous DEC layers — not proved separately | E83 H |
| Targeted families (transition layers, tension, fastest exit, nonmonotonic x, vacuum gaps) | No violation; tension layers + fastest exit give ratios 0.42–0.59, excess more negative as the layer thins | E83 E, F |
| Random sampling | 2×10⁶ states, 0 violations (min relative margin 9.4×10⁻⁹). **Not used as proof**; consistency check only | E83 H |

**Failed method (reported):** the HJB value-function computation (E83 G) gave V(0,0) > 0 growing with the state cutoff (0 → 7.59 as Y_max 3 → 12) and with grid refinement. Its own extracted policy realises ≤ 0 from every reachable start (−0.37, −3.55, −6.21); the one positive value (0.69) starts from an unreachable state. It is an interpolation/cutoff artifact, superseded by the certificate.

## C18-2 Sharpness (item 2)

| Question | Verdict |
|---|---|
| Is 2√2 optimal for the weighted-radius inequality? | **Yes, asymptotically**: the stiff x = ½ plateau approaches ratio 1; the certificate has equality only at that state |
| Cavity-radius consequence M_p ≥ c²R_c ln D/(2√2G) | **Proved, not shown sharp**: r ≥ R_c loses the radial weighting; observed minimum M_p/(R_c ln D) = 1.13 vs 1/(2√2) = 0.354 (geometrized). Optimal cavity-radius constant open (OQ-89) |
| Stability, causal response, formation resources | Not used; they can only strengthen bounds. Not advanced |
| Asymptotic atmospheres | Covered by the theorem (asymptotically flat, x, z → 0) |

## C18-3 Access costs (item 3)
Cavity: established (CL-129). Distributed interior nodes in the flat cavity: externally measured node-to-node latency = D × local light time (constant lapse). Envelope transit lower bound ∝ D R_c/c: **not proved**. Single DEC shells give D ≤ 5 with negligible transit, so any universal bound must be asymptotic in D; separated-shell towers suggest transit ≳ D R_c/c. Carried as OQ-88.

## C18-4 Matched-throughput computing (item 4, E84)

| PR03.3 statement | Verdict |
|---|---|
| F_∞ = nF/D, P_∞ = nP/D², n ∝ D ⇒ P_∞ ∝ 1/D | **Confirmed** (kinematics); widget D = 10³ reproduced |
| Escaping-power reduction is an advantage | **Rejected under full accounting**: (i) supply from infinity is blueshifted symmetrically; (ii) entropy per operation is Tolman-invariant — the deep facility is a computer at T_loc/D; (iii) the ambient radiation is blueshifted to D T_amb locally, so D ≤ T_loc/T_amb (110 for 300 K hardware in the CMB) and the minimum cost per bit at infinity is k T_amb ln 2, as for any computer; (iv) the escaping luminosity must cross the exterior capture cross-section 27π(GM/c²)²: for 10²⁶ W, D = 3–100 needs 1.8×10⁸–6.1×10¹⁰ M☉, i.e. 6×10¹³–1.8×10¹¹ times a 1 kg/m² cold sheet radiator at infinity |
| Concealment implication | Reduced escaping power = colder output at the same entropy; detectability moves to the gravitational signature of the required mass |

## C18-5 Integrated industrial optimizer (item 5, E85 — mandatory)
5184 integrated designs (source × placement × conversion × radiator temperatures × node count × depth), 2720 feasible at matched useful output 10²⁶ W, compute 10²⁵ W-equivalent at 300 K, 1 Gyr, redundancy 1.5; 78 on the 7-objective ε-Pareto set (fuel, infrastructure, replacement, transport, entropy, observability, latency).
- Fuel: spin/distributed 1.51×10¹⁷ kg/yr < accretion 2.6×10¹⁷ < stellar 1.74×10¹⁹ < fusion 2.47×10¹⁹ (primary efficiency dominates).
- Infrastructure: distributed black-hole networks ≈ 1.8×10²² kg; central black hole 3.2×10²³ kg (shielding).
- Latency: central 6.7 ns; distributed ≥ 998 s; stellar multi-star 1.46×10⁸ s.
- Observable power ≈ 1.3–2.8×10²⁶ W for every architecture: matched useful output fixes the waste heat; only its spectrum changes.
- Deep computing (D > 1): on the front only through the replacement objective; fuel saving ≤ 10⁻⁷, aperture mass ≥ 7.8×10³⁹ kg, infrastructure ×1.7×10¹⁷. **No architecture gains from deep computing.**
- Caveats: parameterised model (efficiencies, areal densities, lifetimes are assumptions in the JSON); not a design. Hybrid = mixed source/placement grid, not a dynamic scheduler.

## C18-6 Not advanced (reported)
- Item 6 environmental concealment: no real-survey validation this checkpoint (blocked sources; carried).
- Item 7 cosmological inheritance: no perturbation-transfer experiment this checkpoint (carried).
- Prior art: Visser 2003 (gr-qc/0306038) central-redshift bounds; Ivanov 2002; Andréasson 2006; Buchdahl. No 2√2 proper-mass bound found at snippet level — **novelty not established**.

## C18-7 Errata
None new. E84's verdict text uses the CMB as ambient; E85 generalises to the local ambient (stellar 278.6/√d K, black-hole environment 600 K).
