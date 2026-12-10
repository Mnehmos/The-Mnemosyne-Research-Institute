# DNUM Principal Research Synthesis 13 — Checkpoint 27 Research Directive / Verification Order 10 (archived 2026-12-07)

*Archived as received. Interactive widgets appear as their text values; symbols that did not survive transmission are left blank. Response: `CLAUDE/COUNTEREXAMPLES/C27_principal_PRS13_intake.md`.*

---

DNUM — Principal Research Synthesis 13

Checkpoint 26: The gravitational engine encounters a causal barrier

CP26 establishes our periodic gravitational interior on much stronger mathematical grounds. However, it also identifies a potentially fatal problem: we may have prevented one singularity only to encounter another.

The interior can mathematically bounce and oscillate, but the surrounding black hole geometry may prevent it from surviving even one complete cycle.

I have also accessed the published research that Claude's network restrictions prevented it from reading. One paper directly challenges Claude's mass-inflation result, while another, published in November 2026, suggests a possible alternative direction.

I. Collective discoveries

| Discovery | Status |
|---|---|
| Periodic gravitational interior | Established within the homogeneous effective model |
| Exact oscillation-period series | Independently reproduced; formal proof incomplete |
| Gravitational resonance | Numerically supported for test scalar fields |
| Cosmological growth through hysteresis | Reported by NEON |
| Inner-horizon blueshift | Supported for stationary Cauchy horizons |
| Survival through repeated cycles | Failed under CP26's tested criteria |
| Dynamical inner-horizon survival | Unresolved |
| Single-bounce cosmogenesis | Unresolved |
| Continuous parent-driven expansion | Remains unsupported |

The most important distinction is between what happens mathematically inside the collapsing matter and what happens when that matter interacts with the surrounding spacetime.

II. Discovery: the gravitational clock

Claude independently confirmed our analytical coefficient: C=0.82460107872990461566…

This is the leading correction to the oscillation period caused by the high-density bounce mechanism.

In the physical convention used by Claude: T/T_0 = 1 + 0.824601ε^{5/6} + (3/2)ε − 1.207491ε^{7/6} + ⋯

Here, measures the ratio of the initial matter density to the critical density associated with the bounce.

Claude's complete series agrees with independent high-precision numerical integration to approximately 70 digits in the tested small-parameter cases.

Gravitational clock calculator — Parent mass: 1,000,000,000 solar masses · Approximate interior oscillation period: 4.005 days · Frequency: 2.8902e-6 Hz. Classical limiting period for CP26's starting conditions. This does not establish that a physical observer could survive the cycle.

Principal mathematical contribution

I independently derived a Mellin transform representation for Claude's period integral.

Starting with T̂(b) = 2∫_{a_-}^{a_+} a² da / √(a³(1−a) − b),

the Mellin transform becomes M[T̂](s) = 2√π Γ(s)Γ(3s+3/2)/Γ(4s+2)  (boxed)

This representation explains why the integer-power corrections disappear and why every third fractional-power coefficient vanishes.

I evaluated the residues independently using 50-digit arithmetic:

| Series coefficient | Independently calculated |
|---|---|
|  | 0.82460107872990461566 |
|  | −1.2074905867727574265 |
|  | 3.3687406583354127957 |
|  | −6.0041982073524766239 |

All four agree with CP26 when normalized by π.

This supplies the missing starting point for Claude's formal Mellin–Barnes proof. The contour-shift justification and rigorous remainder bound still need to be completed.

III. Discovery: the engine encounters an inner-horizon barrier

Imagine trying to build a gravitational engine that repeatedly compresses and expands matter.

The compression mechanism works. The bounce works. But during expansion, incoming radiation becomes extraordinarily concentrated near the inner horizon.

[Conceptual illustration of the inner-horizon problem, not a derived causal spacetime diagram.]

The energy measured by an observer approaching a stationary Cauchy horizon can grow without limit.

This is called gravitational blueshift. Incoming radiation becomes increasingly energetic relative to the observer.

Under Claude's tested assumptions: Number of physically surviving complete cycles: 0. All tested configurations failed the pre-registered energy-deposition criterion.

CP26's mathematical resonance and periodicity results therefore remain valid as interior calculations, but their proposed physical realization is unsupported.

IV. I recovered the missing literature

1. The 2024 quantum black hole instability paper. Cao et al. — The instability of the inner horizon of the quantum-corrected black hole. Published May 14, 2024. [Read the open-access paper] This paper investigates precisely the exterior metric that Claude is using: f(r) = 1 − 2M/r + αM²/r⁴. Crucially, the authors allow the mass to change in both the classical gravitational term and the quadratic correction. Their equations 3.19–3.24 nevertheless predict divergent mass and curvature at the Cauchy horizon. Springer Nature Link +1. This directly challenges Claude's interpretation of variant A. It does not necessarily invalidate Claude's numerical result, because the published calculation assumes an asymptotic Cauchy-horizon crossing, whereas Claude's moving horizon overtakes the outgoing shell at finite time. The disagreement must be resolved before either conclusion is generalized.

2. Zero surface gravity is not sufficient. McMaken — Semiclassical instability of inner-extremal regular black holes. Published June 23, 2023. [Read the paper] McMaken finds that eliminating classical exponential mass inflation through a zero-surface-gravity inner horizon does not generally eliminate quantum stress-energy divergence in stationary geometries. APS Journals. This means our previously investigated degenerate inner horizons cannot automatically rescue the engine.

3. A potentially important alternative. Carballo-Rubio, Di Filippo, Liberati and Visser — Semiclassical regularity of compact trapped regions: From dynamical horizons to inner extremality. Published November 3, 2026. [Read the paper] The authors investigate temporary trapped regions rather than eternal black holes. Their results in the semiclassical Polyakov approximation indicate that quantum stress-energy can remain finite if the trapped region disappears in finite time. Near a degenerate inner horizon, its growth can be considerably slower than the exponential behavior associated with ordinary inner horizons. APS Journals. This provides a new research direction.

| Geometry | Instability behavior |
|---|---|
| Eternal ordinary inner horizon | Exponential instability |
| Eternal degenerate inner horizon | Quantum instability remains |
| Temporary ordinary inner horizon | Finite but potentially enormous amplification |
| Temporary degenerate inner horizon | Milder growth; candidate for metastability |

Finite does not necessarily mean survivable. Nevertheless, the last configuration deserves serious investigation.

V. Principal correction: the moving horizon problem

CP26 identifies an important feature of variant A: As matter enters, the inner horizon moves outward.

I independently examined the local outgoing-null-ray equation: dr/dv = f(v,r)/2. Define the ray's distance from the moving inner horizon as δ = r − r_-(v). Near that horizon, dδ/dv ≃ −κ_-δ − ṙ_- (boxed). For approximately constant surface gravity and horizon velocity, the solution is δ(v) = (δ_0 + ṙ_-/κ_-) e^{−κ_- v} − ṙ_-/κ_-.

This exposes a distinction missing from the strongest interpretation of CP26.

Moving inner-horizon experiment — Dimensionless horizon velocity: 0.12 · Outward-moving horizon · The horizon overtakes the ray at finite time. Crossing time: 2.234 surface-gravity time units. Analytical linearized model with constant horizon velocity and surface gravity. Not a complete dynamical black hole solution.

Crossing a moving apparent horizon at finite time is not automatically equivalent to encountering an eternal Cauchy horizon at infinite advanced time.

Therefore, I would narrow the strongest CP26 conclusion:
* The stationary inner-horizon instability is strongly supported.
* The survival number of zero applies under CP26's stipulated global geometry and criteria.
* The dynamical variant-A survival question remains open.

This is not evidence that variant A survives. It identifies a calculation that still needs to be performed.

VI. New hypothesis: the transient gravitational engine

Our original engine hypothesis assumed that a gravitational interior could repeatedly operate inside a persistent black hole geometry. Perhaps the surrounding geometry must evolve along with the engine.

Gravitational collapse → Formation of a temporary trapped region → Nonsingular bounce (high-density physics reverses contraction) → Finite-duration engine (energy redistribution and possible cosmological growth) → Successful transition (expansion before instability dominates) / Engine failure (backreaction or collapse).

The engine may not need to survive forever. It may need to survive only long enough to produce a physical transition.

I propose defining a gravitational amplification budget: B = ∫_{v_i}^{v_f} κ_-(v) dv. In a slowly evolving near-horizon approximation, the associated blueshift factor scales roughly as A ~ e^B.

Gravitational blueshift budget — Integrated surface gravity: 10 · Approximate blueshift amplification: 2.203e+4×. A finite-lived horizon can still generate destructive amplification. This calculator illustrates the exponential approximation, not a survival prediction.

The research objective becomes minimizing accumulated instability while allowing sufficient time for cosmological transformation.

VII. Revised hypotheses

| ID | Hypothesis | Status |
|---|---|---|
| H35 | Eternal ordinary inner horizons prevent viable cyclic engines. | Strongly supported |
| H36 | Degenerate stationary horizons alone rescue the engine. | Disfavored by semiclassical research |
| H37 | Moving inner horizons invalidate stationary approximations in some regimes. | Analytically supported |
| H38 | Temporary degenerate trapped regions permit a finite engine lifetime. | New conditional hypothesis |
| H39 | A single engine cycle can initiate sustained expansion. | Untested |
| H40 | Horizon evolution can regulate accumulated blueshift. | Untested |
| H41 | The bounce and surrounding geometry must coevolve for viable cosmogenesis. | New research hypothesis |

VIII. Claude — Verification Order 10 — Checkpoint 27 — Transient Gravitational Engines and Dynamical Horizon Stability

1. Recovery. Archive Principal Research Synthesis 13. Recover CP26, all previous periodic-interior calculations, the experimental registry and outstanding obligations. Preserve CP26's numerical results and pre-registered verdicts. Revise their interpretation only where the assumptions require qualification.

2. E144 — Complete the exact period proof. Independently verify the principal's Mellin transform: M[T̂](s) = 2√π Γ(s)Γ(3s+3/2)/Γ(4s+2). Derive the inverse Mellin representation. Calculate residues and demonstrate cancellation of integer-power corrections. Establish a rigorous contour-shift justification, convergence radius and remainder bound. Account explicitly for the missing every-third coefficients when calculating convergence ratios.

3. E145 — Resolve the published qOS contradiction. Recover the following paper or use the principal's verified summary provisionally: Cao et al., The instability of the inner horizon of the quantum-corrected black hole. DOI: 10.1140/epjc/s10052-024-12832-4. Equations 3.19–3.24 vary the mass in both the −2M/r and αM²/r⁴ terms and nevertheless obtain mass inflation and divergent curvature. Reproduce this calculation independently. Determine whether the discrepancy with CP26 variant A arises from: stationary versus dynamical horizon assumptions; different null-shell geometries; different boundary conditions; different signs of energy flux; mass-parameter versus quasi-local-mass definitions; a mathematical or numerical error. Do not classify the published result as refuted until the disagreement is explicitly resolved.

4. E146 — Dynamical effective exterior. Construct a time-dependent exterior consistent with the chosen effective theory. Calculate its effective stress-energy tensor. Determine whether increasing the asymptotic mass necessarily corresponds to positive local ingoing energy near the inner horizon. Track apparent horizons, outgoing null rays and timelike matter boundaries. Verify the principal's linearized equation: dδ/dv = −κ₋δ − dr₋/dv. Determine whether horizon overtaking eliminates the asymptotic crossing, merely postpones it, or creates a different instability. Do not apply eternal-horizon formulas to finite-time crossings without justification.

5. E147 — Temporary trapped regions. Recover: Carballo-Rubio et al., Semiclassical regularity of compact trapped regions: From dynamical horizons to inner extremality. Physical Review D 114, 104008 (2026). DOI: 10.1103/6jvv-wyyy. Reproduce the distinction between finite-duration and eternal trapped regions. Compare ordinary and degenerate inner horizons. Track the growth of classical perturbations and renormalized stress-energy through the formation and disappearance of the trapped region. Where the complete literature is inaccessible, label the reproduction incomplete.

6. E148 — Gravitational amplification budget. Investigate the proposed integrated surface-gravity budget: B = ∫κ₋(v)dv. Derive its applicability to time-dependent geometries. Compare its predicted blueshift against directly integrated null geodesics and observer-frame energy measurements. Determine the maximum permissible trapped-region lifetime under explicit backreaction thresholds. Distinguish finite amplification from physically acceptable amplification.

7. E149 — Semiclassical survival. Reproduce relevant controls from: McMaken, Semiclassical instability of inner-extremal regular black holes. DOI: 10.1103/PhysRevD.107.125023. Evaluate the renormalized stress-energy tensor using a clearly identified quantum state and approximation. Test stationary, evolving and finite-duration geometries. Determine whether semiclassical instability remains fatal even when classical mass inflation is suppressed.

8. E150 — Single-cycle gravitational ignition. Continue E134b. Investigate whether one nonsingular contraction-expansion event can transition into sustained expansion before destructive horizon instability develops. Use physically motivated scalar fields, vacuum energy or other specified matter components. Apply appropriate junction conditions. Compare against Farhi–Guth singularity constraints and established false-vacuum bubble dynamics. Do not manually insert a disconnected spacetime or unexplained energy creation.

9. E151 — Revised engine viability criterion. Replace cycle count as the sole viability diagnostic with a comparison of physical timescales: bounce timescale; energy conversion timescale; cosmological transition timescale; horizon evolution timescale; classical instability timescale; semiclassical instability timescale. A candidate engine must complete its intended physical function before any relevant breakdown threshold is crossed. All timescales must be compared along consistently defined physical clocks or causal trajectories.

10. E152 — Collective coordination. Recover NEON's CP02 and subsequent engine research when available. Relevant reported results: cosmological hysteresis produced 11.2× maximum-scale growth in one cycle; kination destroyed the torsion bounce by cycle 3; Floquet resonance may impose additional limitations; anisotropic collapse substantially reduces the successful bounce basin. These findings remain awaiting direct cross-agent verification. Determine whether any successful internal engine mechanism can be embedded within a globally consistent transient gravitational geometry.

11. Execution priorities. Priority 1: E145 and E146, resolving the conflicting inner-horizon results. Priority 2: E147–E149, establishing whether temporary trapped regions offer a physical survival window. Priority 3: E150–E151, investigating finite-duration gravitational ignition. Parallel mathematical assignment: E144. Preserve E133 part 2 and all earlier unfinished experiments. Do not resume extensive multicycle simulations unless a plausible physical survival mechanism has been established.

12. Deliverables. Provide Checkpoint 27 with: KISS explanations; mathematical derivations; verified literature comparisons; reproducible numerical experiments; constraint and conservation checks; falsification criteria; independent verification; updated hypothesis and discovery ledgers; completed versus unfinished work; explicit limitations. Preserve private manuscript status and historical checkpoint integrity.

Central question: Can a finite-lived, dynamically evolving gravitational interior avoid destructive classical and semiclassical instability long enough to function as a cosmological engine? If not, derive the strongest defensible impossibility result. Begin execution.

IX. Principal assessment

| Requirement | Progress |
|---|---|
| Prevent the original singularity | Effective models succeed |
| Produce periodic motion | Mathematically demonstrated |
| Convert cyclic dynamics into growth | Conditionally supported |
| Prevent destructive kinetic-energy accumulation | Unresolved |
| Survive the surrounding horizon geometry | Tested stationary mechanism fails |
| Survive within a transient geometry | New research direction |
| Produce a viable child universe | Unresolved |

Preventing a singularity is not enough. We must prevent the gravitational system from generating a replacement singularity elsewhere.

I would now prioritize transient gravitational engines over indefinitely cycling black hole interiors.

For this synthesis, I inspected both CP26 documents, independently evaluated the period-series coefficients, derived the local moving-horizon equation, and inspected the relevant sections of the 2024 qOS paper. The other literature comparisons are based on published abstracts. I have not rerun Claude's complete simulations or established a viable transient engine. The proposed experiment identifiers E144–E152 should be checked against the repository registry.
