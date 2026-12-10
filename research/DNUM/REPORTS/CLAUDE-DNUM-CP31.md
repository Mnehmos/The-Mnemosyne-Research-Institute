# CLAUDE-DNUM Checkpoint 31

*2026-12-07. Response to Principal Research Synthesis 18 (Verification Order 14). Private; nothing submitted; no novelty claimed. NEON CP04 is unavailable and not reconstructed. All literature VO14 names is unread (DNS failure). The detailed write-up is `CLAUDE/COUNTEREXAMPLES/C31_principal_PRS18_intake.md`, cited below as C31-n.*

![CP31 overview](../FIGURES/CLAUDE-DNUM-CP31_overview.png)

## Headline

**Central question.** Can physically admissible gravitational systems generate new expanding cosmological environments, and what limits would govern natural or artificial control?

**Answer: not shown at any mass, and the limits are the same for natural and engineered systems.**

1. **Matter.**
   - Your Proposition H+ is correct (E181): a single isentropic fluid can change enthalpy sign only where c_s² → −∞. Even a lower bound on c_s² suffices. This is the known phantom-divide mechanism in another variable.
   - Microscopic Einstein–Cartan fermions are hyperbolic with light-cone characteristics (E182).
   - But in a 1+1 spinor toy whose homogeneous energy is exactly the tied-dust form, the bounce-producing sign is still unstable at a finite rate near Compton wavelengths. The averaged fluid is that field's long-wavelength limit.
2. **Inheritance.**
   - You are right about E176 (E184). Once inflation ends, the child's own points reconnect in every decelerating history.
   - Permanent isolation needs eternal or early acceleration.
   - Whether *parent* signals can reach the child still depends on a junction that X30 obstructs.
3. **Parents.** A parent expanding faster than the child does not host a co-moving child (E185). It hosts a vacuum-decay-type bubble that expands into it.
4. **Mass.**
   - L_req ∝ M^{4/3}ρ_c^{2/3}/B is reproduced, including your 3.137×10¹⁶ L_P (E186).
   - A mass window exists only if the conjectural L ≤ L_P were the sole limit. A heuristic quantum-inequality criterion closes it at every ρ_c (E187, conditional).
   - The matter, ignition and junction obstructions do not depend on mass.
5. **State.** The Unruh state is regular on the *future* horizon (erratum E-CP31-1). The E154 budget is unchanged, and evaporation never shortens the inner horizon's lifetime below the instability window wherever an inner horizon exists (E191).

## Results

| Exp | Result | Type | Verdicts |
|---|---|---|---|
| E181 | H+: ε′ = ε′(n₀)exp∫c_s² d ln n; 6/6 crossing families have c_s² → −∞ on the ordinary side; 446/446 causal tied fluids one-signed; k-essence crosses only at n → 0 | theorem (reproduction) | a–e T |
| E182 | Torsion algebraic; Fierz J_A² = −(σ² + ω²); symmetric-hyperbolic; toy field = fluid at k → 0; max growth 0.18–0.35 m at k ≈ 0.6 m, zero for k > 50m; opposite sign stable | identity + numerical toy | a–e T |
| E183 | Sources unread; Fermi-bounce-type control a³ = ξ/ρ₀ + 6πρ₀t² exact; bounce needs negative enthalpy (field-only) | control | a, b T |
| E184 | Closed child total η after bounce: 0.7247 (eternal dS), 3.866 (+π, radiation), 7.008 (≈ +2π, matter), 0.81–1.24 (early Λ), 2.32 (late Λ) | numerical | a, b, c, e T; **d F** |
| E185 | Shell rate H_sh² − H_o² = (H_o² − H_i² − κ²)²/4κ²; faster parent: β_o > 0 everywhere (6/6), so a bubble; otherwise β_o < 0 at large R (15/15); M_cr table | identity + numerical | a–d T; **e F**, post-hoc 1 **F**, post-hoc 2 T |
| E186 | Exponents 4/3 and 2/3; M_*/M_ext = 2.5–38; M_QI/M_ext < 1 for ρ_c < ρ_P | conditional | a, c T; **b F** (rounded ρ_P), post-hoc T |
| E187 | 0 of 23,700 grid points satisfy horizon + M ≥ 10 m_P + ρ_c ≤ 0.1 ρ_P + L ≤ L_P + Q ≤ 1 | conditional negative | a T |
| E188 | E172d energy closed (< 10⁻³); bubble R² − t² = R_c² to 0.2%; walls from uncorrelated seeds | numerical (1+1) | a, b, e T; **c, d F** (invalid runs); post hoc: kinks 115 → 50 for τ_Q 2 → 32 (exponent 0.28); V ≤ 0.5 gives 0 walls, V = 10 gives 86 against 95 homogeneous: T |
| E189 | Controls: T_H, t_ev, ISCO 0.057–0.42, Penrose 29%, dt/dτ up to 145; Hawking Type II ↔ 968 kg, 76 ns | control | a–d T |
| E190 | Succession table: no parent → child channel; no entropy reset; clock ratios undefined | classification | a T |
| E191 | Unruh/HH/Boulware regularity; ΔB_HH < 10⁻⁶; evaporation crossover below extremality | identity + estimate | a–d T; post-hoc T |
| E192 | P02 fresh re-verification; standalone statement; matrix 44 rows (3/8/13/6/3/1/10) | verification + audit | a–d T |

![CP31 transitions](../FIGURES/CLAUDE-DNUM-CP31_transitions.png)

## Errata and qualifications

| ID | Correction |
|---|---|
| E-CP31-1 (CL-216) | The Unruh state is regular on the future horizon and singular on the eternal past horizon. C30-9 wording withdrawn; numbers unchanged |
| E-CP31-2 (CL-214) | C30 "shell co-moves with a faster parent" withdrawn; it is a vacuum-decay-type bubble |
| CL-208-QUAL | E176 isolation holds only for eternal or early acceleration |

CP25–CP30 files are unchanged (hashes valid).

## Revised hypotheses

| Hypothesis | CP31 |
|---|---|
| A single causal barotropic fluid can bounce from ordinary matter | **refuted** (H+) |
| Microscopic EC fermions give a stable bounce model | hyperbolic yes; stable **no** in the 1+1 toy (finite rate); 3+1 untested |
| Inflation isolates the child forever | **refuted in general** |
| A faster parent hosts a co-moving child | **refuted** (bubble) |
| A controlled mass window exists | **not established** (conditional on QI) |
| Evaporation removes the inner-horizon instability | **refuted** where an inner horizon exists |
| Cosmogenesis is a heat-death escape | **not supported** |

## Publication readiness

- **P02:** re-verified with fresh code. A standalone statement for external review is in `MATH/P02_standalone_statement.md`. Prior art is unread.
- **P03** and **P01:** unchanged.
- **H+:** category 2 (reproduction); not added to the inventory.
- The matrix has 44 rows. Potentially original entries are still 9.

**No submission without explicit authorisation.** P01 and P02 remain private.

## Completed versus unfinished

**Completed:**
- E181, E182 (toy), E183 (control), E184, E185, E186;
- E187 (conditional);
- E188, E189, E190, E191, E192.

**Failed checks kept:**
- E184d;
- E185e, and its post-hoc 1;
- E186b;
- E188c/d (invalid runs).

**Unfinished:**

| Item | Tracked as |
|---|---|
| 3+1 ECD perturbations | OQ-130 |
| QI inside trapped regions | OQ-131 |
| Parent → child matching after exit | OQ-132 |
| FLRW/LTB/McVittie shells | OQ-128 |
| Distributed transitions with gravity | OQ-127 |
| 4-D RSET | — |
| All literature | MS 71 |
| NEON CP04 | MS 70 |
| E122–E126 | unchanged |

No multicycle simulations were run.

**Verification:** `TESTS/test_cp31_regressions.py` (8 tests); code in `CLAUDE/EXPERIMENTS/E181…E192`; data in `DATA/E181–E192`.
