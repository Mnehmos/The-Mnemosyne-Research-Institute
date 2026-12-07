# C27 — Intake and verification of Principal Research Synthesis 13 / Verification Order 10

*CLAUDE-DNUM, 2026-12-07. Private. Nothing submitted; no novelty claimed. PRS13 is archived as `PRINCIPAL/DNUM-Principal-Research-Checkpoint-13.md`. Summary report: `REPORTS/CLAUDE-DNUM-CP27.md`.*

## C27-0 Recovery and registry

- **Recovered.** CP26 (commit 9dfe58d), its manifest, the registry and the ledgers.
- **CP26 files untouched.** No CP26 report, memo or data file is edited; their sha256 hashes in `CHECKPOINTS/CLAUDE-DNUM-CP26.md` remain valid. Revisions below are recorded as errata and qualifications in new files and ledger rows.
- **Experiment IDs.** E139–E152 were unused in `SHARED/EXPERIMENT_REGISTRY.md` and are adopted as proposed.
  - E139–E143 do not exist. PRS13 skips them; this is recorded so that nobody searches for them.
- **PRS10.** Still never received.
- **Literature.** Cao et al. 2024, Carballo-Rubio et al. 2026 and McMaken 2023 could not be fetched: springer, arxiv, aps and doi.org all return 403 from this environment's network policy.
  - Wherever a comparison with these papers appears below, it rests on the principal's summary and is labelled as such.
  - The literature reproductions in E147 and E149 are therefore **INCOMPLETE** in the sense of VO10 item 5.

## C27-1 E145: the qOS contradiction is resolved, and CP26 was wrong about variant A

**KISS.**
- In CP26, the inner horizon of variant A moved outward and swept past the outgoing test shell. We treated that moment as the end of the story.
- It is not the end. The shell simply finds itself on the other side of the moving horizon, in the static-core region, where the shell still approaches the same Cauchy horizon.
- Mass inflation then proceeds there, at the same rate κ₋. The approach to the inner horizon is shifted to the core side, not removed.

**Exact reformulation (derived here).**
- CP26 integrated the generalised DTR relation d ln|f₂|/dv = ∂_v f₁/f₁ at the shell.
- That relation is singular where f₁ = 0, which is exactly the overtaking event. E128b stopped there by design: its "f1 ≥ 0" guard wrote an event row.
- Put q = f₂/f₁. Along the shell, df₁/dv = ∂_v f₁ + (∂_r f₁) f₁/2, so

  d ln q / dv = −(∂_r f)(r_s(v), m₁(v)) / 2.

  This is regular everywhere. q is precisely the blueshift factor of the ingoing flux crossing the shell, i.e. the inverse separation factor of neighbouring outgoing rays.
- Near r₋, ∂_r f = −2κ₋, so q ∝ e^(κ₋v) **whatever the sign of ṙ₋**.
- A shell tracks the moving horizon on the side towards which r₋ moves, at |δ| → |ṙ₋|/κ₋. There f₁ → 2ṙ₋, so |f₂| = |q f₁| ∝ |ṙ₋| e^(κ₋v).

**Pre-registered results (12 runs: RN, A, B × start side × Price tail p = 12 or steady influx p = 0).**

| Hypothesis | Result |
|---|---|
| H145a: after overtaking, A inflates (\|f₂\| > 10³) | **holds**. A inflates from both starting sides; \|f₂\| = 3.4×10⁹ (p = 12) and 3.1×10¹² (p = 0) at κ₋Δv = 40. The CP26-placed shell is overtaken at κ₋Δv = 12.1 (p = 12) and 9.7 (p = 0), then continues on the f > 0 side |
| H145b: identical to E128b before overtaking, to 10⁻⁸ | **failed as registered.** E128b stored f₂ to 6 significant digits, so 10⁻⁸ was unattainable. Agreement is ≤ 2.2×10⁻⁶ on all 7 stored rows, i.e. at storage precision (post-hoc check) |
| H145c: core-side start inflates, rate → κ₋ within 2 % | inflation holds in all variants. **Rate criterion failed as registered for p = 12** (0.86 κ₋ for A/B, 0.72 κ₋ for RN). Post hoc, the predicted rate κ₋ + d ln\|ṙ₋\|/dv = κ₋ − p/v matches all 12 runs within 1.3 %. For p = 0 the rate is 1.000–1.002 κ₋ |
| H145d: principal's linearised equation | **holds.** For steady influx, the numerical δ(v) agrees with δ(v) = (δ₀ ± ṙ₋/κ₋)e^(−κ₋v) ∓ ṙ₋/κ₋ within 3.3 % on both sides (A and B; rows near the predicted zero crossing excluded) |

The principal's widget value checks: ln(1.12/0.12) = 2.2336 crossing time for ṙ₋/(κ₋δ₀) = 0.12.

**Source of the discrepancy (VO10 item 3 checklist).**
- **The cause** is a stopping rule combined with an interpretation:
  - CP26 equated "overtaken by the moving apparent horizon" with "no approach to the Cauchy horizon".
  - The numbers CP26 reported are correct up to the stopping point.
- **Stationary vs dynamical horizon assumptions.** Yes, in this specific sense:
  - Overtaking is a real finite-time event, which confirms H37's kinematics.
  - But it does not remove the v = ∞ approach. It changes the side of approach to the static-core side, which is the same branch the bouncing star exits through (CP26 E128).
- **Not a cause:**
  - different signs of the energy flux (see E146: the sign is real but irrelevant to inflation);
  - mass-parameter vs quasi-local mass definitions (m₂ and f₂ give the same verdict);
  - a numerical error.
- **Cao et al.** Per the principal's summary, they vary M in both terms and find mass inflation. E145 agrees.
  - **Cao et al. are not refuted.** CP26's apparent contradiction is resolved in their favour.
  - Their eqs 3.19–3.24 themselves remain unread here (MS 60).

**Erratum E-CP27-1 (CL-178 → CL-178-ERR).**
- The CP26 criterion "DTR mass inflation iff the influx lowers f(r₋)" is withdrawn.
- It holds only for shells that are never overtaken.
- H128e's variant-A half is refuted. Its variant-B and RN halves stand.

**Consequential qualification E-CP27-2 (CL-179-QUAL).**
- CP26 E137 reported "T1 (mass function > 10 M) not crossed in variant A". That reflected the same stopping rule. With E145, T1 is crossed in variant A as well.
- N_survive = 0 is unchanged; it was fixed by T3 in every variant, and is now fixed by T1 and T3.
- CP26's numerical results and pre-registered verdicts as computed are preserved; this changes their interpretation only.

## C27-2 E146: the dynamical effective exterior

**KISS.** In variant A, adding mass to the black hole puts *negative* effective energy into the region near the inner horizon. That is why the inner horizon moves outward. It does not stop mass inflation (C27-1).

**Results.**
- **(H146a, sympy, holds.)** For ds² = −f(v,r)dv² + 2dvdr + r²dΩ², the ingoing flux along the outgoing null direction l = ∂_v + (f/2)∂_r is G(l,l) = −∂_v f/r = 2∂_v m_eff/r², with m_eff = r(1 − f)/2 (Misner–Sharp). No assumption on f was needed.
- **(H146b, holds to 10⁻⁸⁹.)** Variant A has m_eff = M − 3M²/(4πρ_c r³). Exactly,

  ∂_v m_eff(r₋) = −Ṁ (1 − r₋/M),

  because ρ̄(r₋)/ρ_c = 1 − r₋/(2M).
  - So an increase of the asymptotic mass is **negative** effective ingoing null energy at r₋.
  - The sign flips at ρ̄ = ρ_c/2, i.e. at r_flip = 2^(1/3) × (the ρ̄ = ρ_c radius) = 1.2599 r₋ to leading order.
  - Checked for M = 10, 4.3×10⁶ and 10⁹ M☉ with ρ_c = 10⁷⁰ kg/m³ and the Planck density.
  - Variant B has ∂_v m_eff = Ṁ > 0 everywhere.
- **(H146c, holds.)** ṙ₋/κ₋ = r₋³Ṁ/(9M²) to relative O(r₋/M).
  - In geometric units, |ṙ₋|/κ₋ per unit Ṁ is 10⁻⁴⁹ to 10⁻⁸³ m.
  - The shell hugs r₋ extremely closely.
- **Answer to VO10 item 4:** "Does increasing the asymptotic mass necessarily mean positive local ingoing energy near r₋?" **No.**
  - **Overtaking.** It does not eliminate the asymptotic crossing and does not merely postpone it. It moves the crossing to the static-core side with an unchanged instability rate.
  - **Apparent horizons, null rays and the matter boundary.** These are tracked in E145 (rays, r₋(v)).
  - The timelike star boundary behaves like an outgoing null ray near r₋: dR/dv = Ṙf/(E + Ṙ) → f/2 as f → 0. It also hugs r₋ from the core side.

## C27-3 E144: the period-series proof is complete

The full proof is in `MATH/period_series_mellin_proof.md`, with each step checked numerically in `E144_mellin_proof.py` (M1–M6 all hold).

- **Mellin transform.** The principal's formula is verified, both by an independent 2-D quadrature (≤ 8×10⁻¹⁸) and term-wise from the series (≤ 2×10⁻³¹).
- **Factorisation.** Gauss's multiplication formula gives M(s) = (3√2/4)π (27/256)^s R(s), with R a ratio of three Gammas over three Gammas. This makes the cancellation of integer powers, and of every third fractional power, a one-line observation.
- **Contour shift.**
  - The lines Re s = −N − 1/4 avoid all poles. The bound |M| ≤ K(256/27)^(N+1/4)/|1 − s| is uniform in N, by reflection plus Stirling; numerically the constant lies between 3.32 and 4.30.
  - Because M decays only like 1/|t|, which reflects the jump of T̂ at b_c, the shift is done for the primitive H = ∫F, whose transform −M(s+1)/s is absolutely integrable. The result is then differentiated term by term.
- **Radius, boundary and remainder.**
  - The radius is exactly b_c = 27/256 on each of the two ₃F₂ branches. The every-third gaps are handled by using the ratio a_{n+3}/a_n.
  - Both branches converge at b_c, to T̂(b_c−) = (3√2/4)π.
  - Remainder: the tail is at most |t_K| z/(1 − z) per branch. The term ratio is below z for every j, proved by parameter pairing.
- **Failed method on record.** mpmath's Richardson `nsum` at z = 1 was off by 8.5×10⁻⁵ and was replaced.

## C27-4 E147–E149: temporary trapped regions (independent toys; literature reproduction INCOMPLETE)

**KISS.**
- If the trapped region exists only for a finite time, the blueshift is finite.
- For an ordinary inner horizon it is about e^B, with B = ∫κ₋dv. That is finite but astronomically large for any realistic lifetime.
- For a degenerate inner horizon held still, it is only a power of the lifetime. If that horizon moves, it is worse than a power.

**Model.**
- Two families of compact trapped regions: f = (x² − s²)(r² + L²)/(r⁴ + L⁴) (ordinary) and f = (x + s)³(x − s)/(r⁴ + L⁴) (inner-extremal, triple root, κ₋ ≡ 0), with x = r − 1 and L = 1.
- The horizons merge at both ends (s(v) = 0.8 sin(πv/V)).
- For each lifetime V, 160–200 rays are launched, with refinement; we record the maximum over rays of ln q, where ln q = −½∫∂_r f dv.

**Results.**

| Hypothesis | Result |
|---|---|
| H147a: finite after the region disappears | holds, all rays, both families |
| H148a: ordinary max ln q = B ± (0.25B + 3) | holds. max ln q − B = 1.9 … 7.3 for V = 5 … 160 (offset grows like ln V; it is the end-point factor f_start/f_end). Slope 0.584 vs dB/dV = 0.561. Post-hoc static-plateau schedule: 0.855 vs 0.831 |
| H149a: 2-D Polyakov observer energy ∝ e^(2B) | holds. d ln E_max/dV = 1.135 vs 2 dB/dV = 1.122 |
| H147b: inner-extremal growth like a power with d ln q/d ln V ≤ 2 | **failed as registered.** With the sine schedule (moving horizon), ln q ≈ 1.05 √V (best fit among powers 0.25–0.6: 0.5–0.6), i.e. **stretched-exponential** growth |
| post hoc: static-plateau extremal is polynomial with exponent < 2 | power law **confirmed**: constant increments per doubling, giving q ∝ V^(3.1–3.4). **Exponent < 2 failed**. Static triple-root analysis predicts V^(3/2) for the approach phase; the excess (probably the merger ramp) is unexplained (OQ-114) |

**Mechanism for the moving degenerate case (derived).**
- Near a triple root, f ≈ −aδ³. A horizon moving at ṙ₋ is tracked at δ ~ (|ṙ₋|/a)^(1/3), giving an effective focusing rate κ_eff = (3/2) a^(1/3) |ṙ₋|^(2/3) > 0 even though κ₋ = 0.
- ∫κ_eff dv matches max ln q at small V (2.92 vs 2.61, 3.67 vs 3.50, 4.63 vs 4.62) but underestimates it at large V (9.26 vs 13.49 at V = 160). That shortfall is unexplained (OQ-114).

**Semiclassical (E149).**
- **Approximation.** 2-D Polyakov, conformal scalar, Unruh-type in-state (t_v = 0 at past null infinity), evaluated quasi-statically: T_vv = (2ff″ − f′²)/(192π) (ħ = 1). At a static horizon this gives T_vv = −κ²/(48π). The observer-frame factor is q².
- **Results.** For ordinary horizons the observer-frame energy grows like e^(2B). For a static degenerate horizon (plateau schedule) it grows polynomially, roughly as V^4.3–V^5.2 over V = 20–160. For a moving degenerate horizon the log-log slope is 5.4 over V = 10–160 and still increasing.
- **Comparison with McMaken and Carballo-Rubio et al.** This is consistent, at abstract level only, with the principal's summary: eternal degenerate horizons still diverge; transient regions are finite, and milder near inner-extremality. Their states, metrics and 4-D RSET results are **not** reproduced.

## C27-5 E148, E151: the amplification budget and the timescale criterion

**Physical numbers (DNUM exterior f = 1 − 2M/r + 3M²/(2πρ_c r⁴); κ₋ ≈ 3M/r₋², E146).**

| M (M☉) | ρ_c | κ₋ (1/m) | B_max | allowed Δv (s) | bounce width (s) | B if region lasts GM/c³ | log₁₀ B (Hawking removal) |
|---|---|---|---|---|---|---|---|
| 10 | 10⁷⁰ | 7.3×10³⁰ | 60.9 | 2.8×10⁻³⁸ | 4.2×10⁻³¹ | 1.1×10³⁵ | 117 |
| 10 | Planck | 2.6×10⁴⁸ | 50.8 | 6.6×10⁻⁵⁶ | 2.9×10⁻⁴⁴ | 3.8×10⁵² | 135 |
| 4.3×10⁶ | 10⁷⁰ | 5.5×10³² | 56.6 | 3.4×10⁻⁴⁰ | 4.2×10⁻³¹ | 3.5×10⁴² | 136 |
| 4.3×10⁶ | Planck | 1.9×10⁵⁰ | 46.5 | 8.0×10⁻⁵⁸ | 2.9×10⁻⁴⁴ | 1.2×10⁶⁰ | 153 |
| 10⁹ | 10⁷⁰ | 3.4×10³³ | 54.8 | 5.4×10⁻⁴¹ | 4.2×10⁻³¹ | 5.0×10⁴⁵ | 144 |
| 10⁹ | Planck | 1.2×10⁵¹ | 44.7 | 1.2×10⁻⁵⁸ | 2.9×10⁻⁴⁴ | 1.8×10⁶³ | 161 |

**How the columns are defined.**
- **B_max** is the stated (not pre-registered) survival threshold: the 2-D Polyakov observer-frame energy ħκ₋²e^(2B)/(48π) must stay below ρ_c. B_max depends only logarithmically on that choice.
- **Allowed Δv** = B_max/(cκ₋).
- **Bounce width** = (3/(8πGρ_c))^(1/2), the proper time spent near ρ_c.
- **Clock consistency.** Along the outgoing star boundary in the core region, dv/dτ = (E + Ṙ)/f ≥ 1/E ≥ 1 (E ≤ 1 for a star released from rest). So a v-interval is at least the corresponding proper-time interval. The allowed Δv, already shorter than the bounce width in every case, is therefore also too short in the star's own clock.

**What would be required.**
- **Mass change.** For the trapped region to disappear (r₊ and r₋ merge), the exterior mass must drop to m_crit ~ ρ_c^(−1/2), i.e. by ≈ M.
- **Hawking evaporation** needs B ≈ 10¹¹⁷–10¹⁶¹.
- **Light-crossing removal.** Even a removal within one light-crossing time GM/c³ (heuristic assumption A-LT; a negative-energy null influx could in principle be faster in the classical theory) needs B ≈ 10³⁵–10⁶³.
- **Quantum inequalities.** A negative-energy pulse of total energy M must satisfy |E|Δv ≲ ħ, which limits Δv to ≲ ħ/(Mc²). This bound is recalled, not computed.

**Verdict (E151).** No configuration of the DNUM effective exterior meets the timescale criterion. The trapped region would have to vanish in less proper time than the bounce itself takes, by 7 to 15 orders of magnitude.

## C27-6 E150: single-cycle ignition with a thin-wall false vacuum

**KISS.**
- A bubble of false vacuum inside the star could, in principle, keep expanding.
- But in the classical equations, any wall that expands forever either started at zero size (a singularity) or came in from infinity in the past. It never starts from a regular state.
- This stays true even though the effective geometry violates the energy condition near r₋.

**Results.**
- Israel thin wall: dS interior, effective exterior, Ṙ² + V(R) = 0.
- Grid: H, k ∈ [10⁻³, 10²], β = 0.02 and 10⁻⁶. In total 447 allowed components were classified:

| Component type | Count |
|---|---|
| from R = 0, bounded | 174 |
| from R = 0 to ∞ | 68 |
| bounce from past infinity at R₂ > 0 | 174 |
| bounded oscillations | 31 |

- Among the bounces from past infinity, 66 have R₂ inside the core (r < r₋) with β_out > 0, i.e. they bounce in the core and expand through the tower.
- **H150a holds.** No trajectory of a third type exists, by 1-D mechanics and time reversal.
- **Classical conclusion.** Ignition needs an initial singularity at R = 0 (where the effective exterior's curvature grows like β/r⁶) or an eternal wall, as in Farhi–Guth. The effective NEC violation near r₋ (E146) does not evade this. The obstruction is the time-reversal structure of a 1-D potential, not an energy condition.
- **Homogeneous conversion route.** Converting dust into vacuum energy at the bounce, in a homogeneous interior, makes the boundary mass grow like R³ unless a wall carries compensating energy. That route therefore reduces to the thin-wall analysis above. Taking the homogeneous route without a wall would be the "unexplained energy creation" VO10 forbids.
- **Quantum nucleation** (Farhi–Guth–Guven; Fischler–Morgan–Polchinski) is **not computed**.
- **Where any expansion would go.** Any expanding branch here emerges in a later exterior sheet (the E128 tower), not in the parent.

## C27-7 E152: NEON coordination

- **Not verifiable.** NEON's CP02-onward engine results (11.2× hysteresis growth, kination destroying the torsion bounce by cycle 3, Floquet limits, a reduced anisotropic basin) are not in this repository. The NEON files here are the earlier black-hole-computing checkpoints CP01–CP06, which contain none of these terms.
- **Status.** The results remain awaiting cross-agent verification (MS 63).
- **Structural compatibility statement (derived).**
  - Any interior engine whose bounce happens at r_b ≪ M inside an ordinary inner horizon inherits the same exterior obstruction.
  - For f = 1 − 2m(r)/r, κ₋ = |1 − 2m′(r₋)|/(2r₋). This is generically ~1/r₋ or larger: for DNUM, m′(r₋) ≈ 3M/r₋, giving κ₋ ≈ 3M/r₋².
  - Only a tuned inner-extremal exterior, with m′(r₋) = 1/2, escapes the e^B scaling.
  - NEON's mechanisms change the interior. Through the junction they would also change the exterior, so the compatibility question reduces to whether they yield m′(r₋) ≈ 1/2. This was not computed.

## C27-8 Hypotheses H35–H41

| ID | Status after CP27 |
|---|---|
| H35 eternal ordinary inner horizons prevent viable cyclic engines | **strengthened.** E145 removes the variant-A exception |
| H36 degenerate stationary horizons alone rescue the engine | not tested in 4-D. 2-D toy: polynomial growth (finite only if transient). McMaken unread |
| H37 moving inner horizons invalidate stationary approximations in some regimes | **kinematics confirmed** (finite-time overtaking; principal's equation verified). **Consequence refuted:** the instability rate is still κ₋ (E145) |
| H38 temporary degenerate trapped regions permit a finite engine lifetime | **conditional.** Polynomial growth only if the degenerate horizon is held static; a moving one gives stretched-exponential growth. Unavailable in the DNUM exterior, where κ₋ ≈ 3M/r₋² is fixed by the junction |
| H39 one cycle can initiate sustained expansion | **classical thin wall: no** (FG analogue, E150). Quantum nucleation untested |
| H40 horizon evolution can regulate accumulated blueshift | horizon *motion* does not (E145). Only κ₋ → 0 or removal within Δv ≲ 10⁻³⁸ s would (E151) |
| H41 bounce and geometry must coevolve | consistent with the evidence. E151 quantifies the required coevolution as physically unattainable by mass loss |

## C27-9 Strongest defensible impossibility statement (CL-187)

**Assumptions.**
- A spherically symmetric generalised-Vaidya exterior with an ordinary inner horizon (κ₋ > 0), fixed by the effective interior through the shell-free junction.
- A test outgoing shell or star boundary.
- 2-D Polyakov semiclassics.
- The survival threshold: observer energy ≤ ρ_c.

**Statement.**
1. **Classical.** Any outgoing boundary that approaches the inner horizon, from either side and for either sign of ṙ₋, has DTR mass function |f₂| ∝ |ṙ₋| e^(∫κ₋dv). This follows from the exact identity d ln q/dv = −∂_r f/2.
2. **Semiclassical.** Survival requires B = ∫κ₋dv ≲ 45–61.
3. **Lifetime.** Hence the trapped region must cease to exist within Δv ≲ 10⁻⁵⁸–10⁻³⁸ s after the bounce. That is shorter than the bounce itself and requires an O(M) mass change in that interval.

**Conclusion.** Under these assumptions, the DNUM effective interior **cannot function as an engine for even one cycle**. This holds for parent-visible re-emergence and for passage into the next sheet alike.

**Escape routes (each a stated, falsifiable condition).**
- (i) An inner-extremal exterior (m′(r₋) = 1/2) that stays quasi-static.
- (ii) A non-perturbative removal of the trapped region within Δv ≲ B_max/κ₋.
- (iii) A failure of the test-shell, quasi-static or 2-D approximations: full 4-D RSET with backreaction.

## C27-10 Completed vs unfinished

- **Completed:**
  - E144 (proof);
  - E145;
  - E146;
  - E147–E149 (toy level; literature reproduction INCOMPLETE);
  - E150 (classical thin wall);
  - E151 (timescale table and verdict);
  - E152 (status recorded).
- **Unfinished:**
  - reading Cao/McMaken/Carballo-Rubio (blocked);
  - 4-D RSET;
  - backreaction beyond test shells;
  - quantum nucleation;
  - the V^3.2 and large-V extremal discrepancies (OQ-114);
  - NEON verification;
  - carried items E131, E133 p2, E135 and E138.
  - Per VO10, no multicycle simulations were resumed, since no survival mechanism was found.
