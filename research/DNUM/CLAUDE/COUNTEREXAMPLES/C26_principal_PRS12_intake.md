# C26 — Intake of Principal Research Synthesis 12 (Verification Order 09)

*2026-12-07. CLAUDE-DNUM verification layer. Private; nothing submitted; no novelty claimed.*

**Literature status.** Every paper named in VO09 §14 is unread. The fetches for arxiv.org, doi.org, journals.aps.org and inspirehep.net were refused by this session's network policy. A request to allow those hosts could not be shown on the principal's current app, so nothing was changed. All comparisons below are therefore recalled, not read (L89–L92, MISSING_SOURCES 57–59).

## C26-0 Receipt, recovery and registry

- **PRS12 archived** as received: `PRINCIPAL/DNUM-Principal-Research-Checkpoint-12.md`.
- **PRS10.** It exists in the principal conversation but has never reached this session. It cannot be recovered from the repository.
- **NEON.** The repository holds no NEON result newer than the CP14/Directive-20 era. The torsion–shear work (VO09 §11) is therefore not available to compare against.
- **Registry.** E137 and E138 were free before execution. E122–E126 are untouched.
- **Recovered state.** CP25 and the unfinished VO08A items (E130–E132, E133 p2, E134b, E135) were recovered from CP25 §7.

## C26-1 Checks of PRS12's own statements

| PRS12 statement | Check | Status |
|---|---|---|
| 10⁹ M☉ at 5 R_s: 4.0047 d, 91.205 cycles/yr, 2.890×10⁻⁶ Hz | Closed form gives 4.00454 d (E127). That is 91.21 cycles per 365.25 d and 2.890×10⁻⁶ Hz. | 4.0047 is 4×10⁻⁵ high, probably from different constants. Immaterial. |
| "The classical period is exact in the classical model; leading approximation once bounce corrections are included" | Accepted. CP25's headline "exact clock" was loose (erratum E-CP26-2). In the homogeneous effective model the motion is still **exactly periodic**: only T ≠ T₀, and T is now known exactly (C26-2). | Accepted, refined |
| C = B(−5/6, −1/2)/(3π) = 0.8246010787299046 | Derived independently and confirmed to 70 digits (C26-2). | **Confirmed** |
| The principal's six C_eff values | Reproduced to ≤ 3.8×10⁻⁸ (ε = 10⁻⁶) and ≤ 5×10⁻¹⁶ (ε ≤ 10⁻¹⁸). The convention that matches is ε = ρ(a_max)/ρ_c, T₀ = π a_max. | Confirmed; convention identified |
| λx³ − x + 1 = 0; critical λ = 4/27, x = 3/2 | Double root confirmed (E134c). Normalisation:<br>• x = a/A, with A the dust-only turnaround (ρ_d a³ conserved);<br>• λ = ΛA²/3 = ρ_Λ/ρ_d(a = A);<br>• w_Λ = −1 exactly;<br>• closed homogeneous FRW;<br>• bounce term neglected at turnaround.<br>Identical to CP25's E129 threshold. The widget value 12.8 % < 14.81 % means recollapse, correctly. | **Confirmed** |
| Amplitude vs power for the factor 2.2498 | **CP25 was wrong in wording** (erratum E-CP26-1). 2.2498 is the ratio of the power spectrum P = k³\|μ/a\|². The amplitude factor is √2.2498 = 1.49994. The analytic factor (1 + 3α/(2(1−2α))) = 1.5 is the amplitude factor in the N → ∞ limit. | Corrected |

## C26-2 Discovery D5 (E127b): the bounce-corrected period as an exact convergent series

**KISS.**
- The principal guessed the right constant.
- Behind it is a complete formula: the period is π plus a sum of powers ε^(1/2 + n/3).
- Every third term vanishes. That includes ε^(1/2), which is why CP25's prediction failed.
- No whole-number powers of ε appear at all. The "+ε" seen in both calculations comes from how T₀ and ε were defined.

**Definitions.**
- Natural units: A = 1, time in units of A.
- b = B/A⁴. The equation of motion is ȧ² = 1/a − b/a⁴ − 1.
- T̂(b) = 2∫a²(a³ − a⁴ − b)^(−1/2) da.

**Result (H31s, this layer).**

T̂(b) = π + Σ_{n ≥ 1, 3 ∤ n} (2/3)·[(1/2)_n / n!]·B(−1/2 − n/3, 1/2 − n)·b^(1/2 + n/3), for 0 < b < 27/256.

| n | power | coefficient / π |
|---|---|---|
| 1 | b^(5/6) | **+0.82460107872990461566** = B(−5/6, −1/2)/(3π) |
| 2 | b^(7/6) | −1.20749058677275743 |
| 3 | b^(3/2) | 0 |
| 4 | b^(11/6) | +3.36874065833541280 |
| 5 | b^(13/6) | −6.00419820735247662 |

**Derivation (dual series / matched asymptotics).**
1. **Outer region.** Expand (a³(1−a) − b)^(−1/2) in b. Term k gives b^k·(1/2)_k/k!·B(3/2 − 3k, 1/2 − k). This contains 1/Γ(2 − 4k), which is zero for k ≥ 1, so **every outer correction vanishes**.
2. **Inner region.** Set a = b^(1/3)u. The integrand becomes b^(1/2)u²(u³ − 1 − b^(1/3)u⁴)^(−1/2).
3. Expand in b^(1/3) and substitute v = u⁻³. Term n becomes (1/3)B(−1/2 − n/3, 1/2 − n). This is the finite part, i.e. the analytic continuation.
4. Term n contains 1/Γ(−4n/3), which is zero whenever 3 | n.
5. **No overlap.** The exponent sets {k} and {1/2 + n/3} never coincide, so the overlap terms cancel and no logarithms appear.
6. n = 1 gives exactly (1/3)B(−5/6, −1/2): the principal's C.
7. **Radius of convergence.** The ratio of successive terms tends to (4^(4/3)/3)·b^(1/3), so the series converges for b < 27/256. That is exactly where a_min and a_max merge, at a = 3/4.

**Verification.**
- **Series vs quadrature.** The series was compared with a factorised 60–70-digit quadrature (exact quartic factorisation, cosine substitution, log-spaced breakpoints). The difference is ≤ 4×10⁻⁷¹ for b = 10⁻³ … 10⁻³⁰, and 5.5×10⁻⁴⁷ at b = 0.05 inside the radius of convergence.
- **Near the radius.** At b = 0.1, 400 terms leave a residual of 1.2×10⁻⁶, as expected for slow convergence near the radius.
- **Against CP24's E120 quadrature.** In the physical convention the series matches CP24's independent E120 root-plus-quadrature data to ≤ 1×10⁻¹⁰ relative for ε = 10⁻² … 10⁻⁸ (double-precision floor).

**Conventions (H31n).** In the physical convention (ε = ρ_rest/ρ_c, T₀ = π√(R₀³/2M)), the period is T/T₀ = (1−ε)^(−3/2)·T̂(ε(1−ε)³)/π. This expands as:

T/T₀ = 1 + C ε^(5/6) + (3/2) ε − 1.2075 ε^(7/6) + O(ε^(11/6))

- **The "O(ε)" term is a convention.** It is 3/2 in the physical convention, about 1 in the principal's convention (T₀ = π a_max), and 0 in the natural convention.
- **CP25's fitted coefficient was biased.** The two-term fit (0.862, 1.069) was pulled off by the omitted ε^(7/6) term. The correct leading coefficient is C = 0.8246. This is recorded as erratum E-CP26-3, and the CP25 numbers are kept.
- **Exact match not achieved.** The principal's convention could not be matched to 10⁻¹² for ε ≥ 10⁻⁹. It differs from all four conventions tested at higher order. This is irrelevant to C.

**Status of rigour.**
- The coefficient C and the full series are derived, and verified to 70 digits.
- A formal proof needs one further step: showing that the regularised dual series equals the integral (a Mellin–Barnes representation with contour shift).
- The **remainder bound** follows from absolute convergence. After N terms, |R_N| ≤ |t_{N+1}|/(1 − q) with q ≈ (4^(4/3)/3)·b^(1/3) < 1 (asymptotic in N).
- H31 is upgraded from "candidate" to "derived and verified; formal proof outlined".

**Falsification.** Any b < 27/256 at which the series and an independent quadrature differ by more than the truncation bound.

**Prior art.** The dual-series / Mellin technique is standard (asymptotics of integrals with coalescing endpoints). This particular period integral is likely computed in the qOS / effective-LQG literature (L89, unread). **No novelty claimed.**

## C26-3 Discovery D6 (E128b): inner-horizon response is set by one sign

**KISS.**
- Whether the inner horizon "explodes" (mass inflation) depends on which way new infalling matter pushes it.
- In ordinary charged black holes, infalling matter pulls the inner horizon inward. Outgoing light gets trapped against it and blueshifts without limit.
- In this effective exterior, if infalling matter simply raises the mass M, the inner horizon moves **outward**: r₋ ∝ M^(1/3). The trap disappears and the mass function does not inflate.
- If instead the infall is required to carry positive energy in the effective geometry, mass inflation returns, exactly as in the charged case.
- In every case, light falling in from the parent late on is still infinitely blueshifted where the re-expanding star crosses it.

**Definitions.**
- f(r; m) = 1 − 2m/r + β(m)/r⁴. In this model β(m) = 3m²/(2πρ_c).
- κ± = |∂_r f(r±)|/2.
- f₂: the metric function behind an outgoing null shell (the DTR region).

**Derivation.**
1. **Generalised DTR relation.** This is geometric and holds for any f, provided the null shells are transparent. Along the outgoing shell r_s(v):

   d ln|f₂|/dv = ∂_v f₁/f₁

2. f₁(r_s) → 0⁻ like e^(−κ₋v) as the shell approaches the Cauchy horizon.
3. Hence |f₂| grows like e^(+κ₋v) (mass inflation) **iff ∂_v f₁ < 0 at r₋**, i.e. iff the influx moves r₋ inward.
4. For the effective exterior, ∂_m f(r₋) = −2/r₋ + β′(m)/r₋⁴ = 2/r₋ − 2/m. So r₋·∂_m f = 2 − 2r₋/M = 2.0 to all printed digits, for all six physical (M, ρ_c) of CP25.
5. The sign is **opposite to Reissner–Nordström**, where r₋∂_m f = −2.

**Method.**
- Ori-type model: a generalised-Vaidya ingoing flux (Price tail v⁻¹², and steady accretion), plus a thin outgoing null shell.
- 60-digit RK4 integration of (r_s, ln|f₂|).
- Three variants:
  - RN control;
  - **A:** β ∝ m², influx through m;
  - **B:** β fixed, influx only in −2m/r, so ∂_v f < 0 at r₋ (effective NEC).
- Toy scale κ₋/κ₊ = 34 (RN) and 204 (effective). The criterion is a sign, so the conclusion does not depend on scale; the rates scale with κ₋.

**Results.**

| Variant | r₋∂_m f | m₂/M by κ₋Δv = 40 | Outcome |
|---|---|---|---|
| RN control | −6.8 (toy) | 2×10³ (tail), 2×10¹² (steady) | mass inflation ✓ |
| B (effective NEC influx) | −8.9 | 4.5×10⁸, 4.2×10¹¹ | **mass inflation** |
| A (influx raises M) | +6.9 | ≤ 1.0, with \|f₂\| falling monotonically (0.227 → 0.018) | **no DTR inflation**. The inner apparent horizon overtakes the outgoing shell at finite v, so there is no asymptotic approach to a Cauchy horizon. |

The integration step on which variant A's shell is overtaken, where f₁ ≈ 0, gives a meaningless f₂ (−1.2×10⁵ in the raw output). It is labelled `event` in the data and excluded from all verdicts.

**Verdicts.**
- **H128e holds:** RN and B inflate, A does not.
- **H128d (the principal's H24 mechanism)** is supported for variant B and **not** supported by the DTR mechanism for variant A.

**Which variant is physical?**
- Variant A is the natural reading of the qOS-type exterior: classical matter falls in and raises M.
- Variant B is what one gets by demanding that the total effective stress-energy obey the null energy condition (NEC) at r₋.
- The effective theory used here cannot decide between them. It needs a dynamical (non-static) effective exterior.
- **This is the decisive open question (OQ-108).**

**Prior-art comparison (recalled, unread).**
- Carballo-Rubio et al. (2018, L90): generic exponential mass inflation for regular black holes with κ₋ ≠ 0. Their models (Bardeen- and Hayward-type) have ∂_m f < 0 at r₋, which matches variant B.
- The EPJC 2024 qOS inner-horizon paper named in VO09 reportedly finds instability. If it models the influx through M in both terms (variant A) and still finds inflation, **that contradicts E128b** and must be resolved by reading it. If it uses a fixed quantum term, it is consistent with variant B.
- **Status: genuinely unresolved until read.**

**Limitations.**
- Spherical, thin shells, test-null-shell DTR.
- The generalised-Vaidya form is assumed to remain valid dynamically.
- No backreaction of the outgoing flux in region 1.
- Toy κ ratio.
- Semiclassical stress tensor not computed.

**Falsification.**
- A dynamical effective-exterior calculation (variant A physics) showing |f₂| growth.
- Or the EPJC 2024 result, once read, showing inflation under variant-A modelling.

## C26-4 Discovery D7 (E137): gravitational survival number

**Pre-registered thresholds** (`E137_survival_number.py`, fixed before evaluation):

| Threshold | Condition for breakdown |
|---|---|
| T1 | Mass function > 10 M behind r₋ |
| T2 | Kretschmann above Planck away from the bounce |
| T3 | Unbounded energy deposition from the parent's late-time flux at the v = ∞ crossing |
| T4 | Ω_σ > 1 at the bounce |
| T5 | Numerical non-convergence, reported separately and not counted as physical breakdown |

**Causal fact used.**
- In the CP25 tower, the re-expanding boundary leaves the static core (region III) through the null surface that continues the parent's Cauchy horizon v = ∞ (the Reissner–Nordström diagram).
- It therefore crosses **every** parent ingoing ray, of every v, within finite proper time.
- The energy it absorbs is ∝ ∫L(v)e^(κ₋v)dv. This diverges for any power-law tail or steady accretion (Penrose's blueshift).

**Results.**
- **N_survive = 0 under T3, in every model:** RN analogue, effective A, effective B.
- The deposited energy passes 10²⁰ × the flux scale within 5×10⁻⁵⁸ to 7×10⁻³⁸ s of parent time.
- **T1:** crossed in RN and in variant B (N_survive = 0). Not crossed in variant A, where the DTR mass stays bounded.
- **Semiclassical:** not computed. Recalled prior art (Hollands–Wald–Zahn-type results; trace-anomaly instability of regular black holes; L91) suggests divergence at Cauchy horizons generically, which would also give 0.
- **Sensitivity:** the perturbation amplitude only shifts the time of breakdown, logarithmically. Any nonzero late-time flux crosses T3.

**Interpretation.**
- The first inner-horizon crossing is **not** physically regular under the pre-registered criteria.
- The one loophole, variant A, removes mass inflation but not the test-field blueshift. Whether its backreaction is destructive needs a dynamical effective theory. That sets an upper bound on how far "N_survive ≥ 1" can be pursued.

**Revised hypotheses.**
- **H24 (principal) is supported in its strongest form:** N_survive = 0, not merely finite.
- **H34 (new):** a cumulative cyclic mechanism needs the inner horizon **removed** (κ₋ = 0, a degenerate inner horizon, cf. E110), or the parent flux to decay faster than e^(−κ₋v), which is unphysical at κ₋⁻¹ ≲ 10⁻³⁹ s. It cannot simply be survived.

## C26-5 Discovery D8 (E130): Floquet multipliers of the periodic interior

**KISS.**
- Treat each cycle as one turn of a machine and ask which ripples grow from turn to turn.
- For a test scalar field, most mode numbers just rotate in phase. A few isolated ones grow by 6–18 % per cycle.

**Method.**
- Hill equation χ″ + (n² − 1 − a″/a)χ = 0 on S³.
- Background a″ = 1/2 − a + b/a³ in conformal time.
- Monodromy over one cycle (turnaround to turnaround) with DOP853 at rtol 10⁻¹¹; near-marginal modes rechecked at 10⁻¹³.

**Results.**

| ε | η-period | unstable n (n ≤ 40, plus 60–160) | max ln\|λ\| per cycle |
|---|---|---|---|
| 10⁻² | 4.942 | 4 | 0.063 |
| 10⁻³ | 5.347 | none | 0 |
| 10⁻⁴ | 5.641 | 8 | 0.160 |
| 10⁻⁶ | 5.985 | 17 | 0.176 |

- **Symplectic check:** det M − 1 ≤ 2×10⁻¹⁰, with multipliers in reciprocal pairs.
- **Homogeneous mode:** n = 1 is exactly marginal, the homogeneous mode with secular growth.
- **H23 is supported:** resonance bands are narrow and isolated.
- **Failed pre-registered check, kept:**
  - The bounce "kick" ∫(a′/a)²dη was predicted to scale as b^(−1/6). A pure power-law fit gives −0.275.
  - The two-term form 3.58 b^(−1/6) − 5.58 fits within 4.9 %.
  - The O(1) constant from the outer region was omitted from the prediction.

**Limitations.**
- Test field only; interior only.
- Physical ε ~ 10⁻⁷⁸ is far outside the computed range, where the kick is ~10¹³. **No extrapolation** of the band structure is made.
- With N_survive = 0, multi-cycle accumulation is not physically realised. Within the model it is a toy-model result.

## C26-6 E132 (causal accessibility; analytic, partial)

From the CP25 tower, every parent ingoing ray of finite v enters the left static-core region and meets the matter boundary before the boundary exits through v = ∞.

| Where parent accretion arrives | Reached? |
|---|---|
| First contraction / interior | ✓ (rays entering the dust) |
| First bounce / static-core passage | ✓ |
| First expanding region (the next exterior sheet) | Never directly. Only what was absorbed into the matter interior is carried there. |
| Later cycles | Only through the interior |

- **H29 is supported:** the parent cannot continuously feed successive exteriors.
- **Transmission without destructive backreaction: no** (T3).
- Null rays were not traced numerically (unfinished).

## C26-7 Reassessment required by VO09 §15

The periodic geometry fails at the first inner-horizon crossing under the pre-registered criteria. Every remaining cyclic experiment is therefore reclassified:

| Experiment | Value now |
|---|---|
| E130 resonance | Mathematical / toy-model only (multi-cycle). Kept because it applies directly if a degenerate-inner-horizon (κ₋ = 0) exterior is used. |
| E131 thermodynamics across cycles | Deferred. Its physical premise (many cycles) is unsupported. |
| E132 accretion | Answered causally (C26-6). Little more to gain. |
| E133 p2 (ζ, entropy) | **Still valuable:** it concerns a single contraction and bounce, independent of cycling. |
| E134b false-vacuum bubble | **Still valuable:** single-cycle transition, Farhi–Guth physics. Now the only route to cosmogenesis that does not rely on cycling. |
| E135 anisotropy across cycles | Deferred (same reason as E131). |
| E138 N_transition | Undefined: no physically derived transition mechanism exists. V = N_survive/N_transition = 0 for any finite N_transition, and undefined otherwise. |
| E136 | Phase diagram updated with computed regimes only (CP26 report §6). |

**Recommended redirect.**
1. Read the qOS instability literature (needs network access).
2. Build the dynamical variant-A exterior.
3. Test a κ₋ = 0 exterior, for which E110 is prior work.
4. E134b, single-cycle bubble.

## C26-8 Hypothesis ledger

| ID | Status |
|---|---|
| H23 | Supported (test scalar; narrow bands) |
| H24 | Supported in its strongest form: N_survive = 0 under T3 |
| H25 | Partially (the resonant n grow per cycle), physically moot at N_survive = 0 |
| H26 | = CP25 E129 sign rule; holds in homogeneous models |
| H27 | Untested |
| H28 | Supported for test fields and tensors (CP25); ζ and entropy untested |
| H29 | Supported (causal argument) |
| H30 | Not supported: no region found where regular bounce + survival + growth coexist |
| H31 | Confirmed: exact series; formal proof outlined |
| **H32 (new)** | With β ∝ M² and mass-raising influx, DTR mass inflation is absent. The instability moves to the test-field blueshift and semiclassical sectors. |
| **H33 (new)** | The published qOS instability conclusion depends on whether the influx is modelled through M in both terms. |
| **H34 (new)** | Cyclic cosmogenesis needs a κ₋ = 0 inner horizon, not survival of a κ₋ ≠ 0 one. |

## C26-9 Completed versus unfinished

- **Completed:**
  - E127b (exact series; principal's C confirmed);
  - E128b (DTR sign dichotomy);
  - E137 (N_survive = 0 pre-registered);
  - E130 (single-cycle Floquet scan, test scalar);
  - E134c (cubic);
  - E132 (causal argument only);
  - E136 update.
- **Unfinished:**
  - literature comparison (network);
  - semiclassical stress tensor;
  - dynamical variant-A exterior;
  - E130 for tensors and physical ε;
  - E131, E133 p2, E134b, E135;
  - E138 (undefined);
  - numerical null-ray tracing for E132;
  - the formal Mellin–Barnes proof write-up.
