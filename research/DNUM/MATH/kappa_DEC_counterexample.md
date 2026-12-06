# A DEC configuration with κ < 4/(5 ln 5): numerical counterexample to the PR06.1 conjecture

*CLAUDE-DNUM, 2026-12-06 (Verification Order 07, E112 part 2).*

*Status: numerical counterexample. Three independent computations agree, and a strict-interior version survives with every energy-condition margin at least 4×10⁻⁴. It is not a proof by validated (interval) numerics, and no human has checked it. No novelty is claimed, and nothing has been submitted.*

## Statement

The conjecture κ_DEC = 4/(5 ln 5) ≈ 0.4970679 (PR06.1) is **false**.

There is a static, spherically symmetric configuration in general relativity that satisfies the dominant energy condition everywhere. It consists of:

- a flat cavity of radius R_c = 1;
- a thin shell at the cavity wall;
- a thin anisotropic-fluid envelope;
- a second thin shell;
- Schwarzschild vacuum outside.

Its proper mass and cavity redshift give

  **κ = M_p / (R_c ln D) = 0.494524** (strict-interior certificate, D = 5.4837),

which is 0.00254 below 4/(5 ln 5). At the optimiser's saturated point, κ = 0.4942016–0.4942023 (two independent seeds), 0.00287 below.

The established bracket therefore narrows to

  1/(2√2) ≈ 0.35355 ≤ κ_DEC ≤ 0.494202 (numerical).

The global value of κ_DEC remains open.

## The certificate configuration

Geometrized units. The variables are s = ln r, x = 2m/r, z = 8πr²p_r, u = 8πr²ρ, v = 8πr²p_t.

| Component | Values | Proper mass |
|---|---|---|
| Inner shell (r = 1) | flat inside; outside x₁ = 0.888617, z₁ = 0.443751 (radial pressure of the envelope at its inner face); 𝒫/σ = 0.99799 | 0.666259 |
| Envelope (1 ≤ r ≤ e^0.091911 = 1.09627) | u = \|z\| + e^{W(s)}, v = u·tanh V(s); W, V are 6-knot cubic splines (knots below); at the outer face x = 0.900322, z = 0.044346 | 0.149186 |
| Outer shell (r = 1.09627) | outside x₊ = 0.914805 (vacuum); 𝒫/σ = 0.98951 | 0.026130 |
| Total | M_p = 0.841575, ln D = 1.701787 | κ = 0.494524 |

The full parameter vector, in E104's encoding, is in `DATA/E112c_einstein_tensor_check.json` (row "3-certificate"):

(0.888617, 0.999, 0.091911; W knots −6.758896, −2.816648, 0.540101, −0.294214, 0.271009, −1.549739; V knots 2.858135, 3.378834, 3.5, 3.5, 3.5, 3.117573; t_out 0.99).

**Qualitative structure.**
- The inner shell is pressure-dominated (𝒫 ≈ σ).
- It is held from outside by a thin layer, about 0.096 R_c thick, whose tangential pressure nearly equals its energy density.
- The outer shell is again nearly pressure-saturated.

The total redshift D ≈ 5.48 exceeds the single-shell maximum D = 5. Of ln D, 1.231 comes from the outer vacuum factor −ln q₊ and 0.471 is accumulated across the envelope.

This is exactly the case not covered by the shell-tower theorem (`kappa_DEC_shell_towers_proof.md`), which requires vacuum between the shells.

## Verification

Rejection criteria were fixed in C22-3 **before** the result was read.

1. **E104, run 3.** Differential evolution, then a bounded Nelder–Mead polish, then re-integration at rtol 10⁻¹².
   - The free seed 3 job found κ = 0.4942023 and the free seed 2 job found κ = 0.4942016.
   - The two seeds converged independently to the same structure (x₁ = 0.889 / 0.883, S = 0.092 / 0.088).
2. **E112b, independent re-check.** This uses its own decoding, the LSODA integrator, and a DEC grid 4× finer, with both shells checked from the Israel formulas.
   - Both candidates are reproduced to ≤ 2×10⁻¹².
   - All parameters lie strictly inside the bounds.
   - The DEC holds pointwise and on both shells.
   - Verdict: COUNTEREXAMPLE.
   - One amendment was made after the first candidates were seen; it is documented (C22-6). E112b now verifies E104's *reported* outer value q₊. Before, it re-derived q₊ from E104's grid index, which is discontinuous in the end state and had re-encoded a neighbouring configuration. The criteria themselves are unchanged.
3. **E112c, formalism-independent check.**
   - The metric −N²dt² + dr²/(1 − 2m/r) + r²dΩ² is rebuilt from the solved m(r), N(r).
   - ρ, p_r, p_t are recovered from the Einstein tensor by finite differences, not from the TOV variables used in E104. They match the model to ≤ 6×10⁻⁷ of the peak density.
   - The DEC holds on the Einstein-tensor values: min(ρ − |p_r|) and min(ρ − |p_t|) are ≥ 3×10⁻⁴ of the peak density.
   - The shell stresses are recomputed from the jump of the extrinsic curvature of r = const, using the metric on each side. Both shells satisfy the DEC.
   - Proper mass and redshift are recomputed from the metric. κ agrees with E104 to 10⁻¹¹.
4. **Strict interior.** Every saturated constraint was backed off: z-fraction ≤ 0.999, tangential-pressure knots ≤ 3.5, outer-shell fraction ≤ 0.99. The resulting DEC margins are:
   - inner shell 2.7×10⁻³ (relative 2×10⁻³);
   - outer shell relative 1.0×10⁻²;
   - envelope ≥ 4×10⁻⁴.

   κ = 0.494524 still lies 2.5×10⁻³ below 4/(5 ln 5). The integration error, about 10⁻¹², is nine orders of magnitude smaller than that gap. So the conclusion does not rest on round-off at a saturated constraint.

## What is not claimed

- That 0.4942 is the value of κ_DEC. The search family is restricted: 6-knot splines, one envelope, two shells. VO07 E112 part 3 (higher resolution, more layers, a variational analysis) is queued.
- Any stability of this configuration. The single-shell analogue is collectively unstable for collisionless matter (E105), and this configuration has not been tested.
- Physical realisability of a fluid with p_t ≈ ρ.
- Novelty. No literature search on optimal redshift-per-mass bounds for DEC matter has been possible here (MISSING_SOURCES).
- A proof by validated numerics. An interval-arithmetic integration of this ODE would turn the counterexample into a theorem, and it is listed as a follow-up.

## History

- The conjecture was proposed by the principal in PR06.1 (2026-12-06).
- E104 run 1 produced spurious "counterexamples" (κ 0.29–0.42) from out-of-bounds parameters. They were discarded.
- E104 run 2 stalled on chattering in the tension family. It was stopped and its results were lost.
- Run 3 produced this counterexample.
- The failures are kept in the E104 docstring, C21 and C22-5. This note records that the conjecture is refuted, not merely left open.
