# DNUM Principal Research Synthesis 12 — Checkpoint 26 Research Directive / Verification Order 09 (archived 2026-12-07)

*Archived as received. Interactive widgets in the original appear here as their text values. Symbols that did not survive transmission are left blank, as received. Principal Research Synthesis 10 exists in the principal conversation but was not transmitted to this session (recorded in C26-0). Response: `CLAUDE/COUNTEREXAMPLES/C26_principal_PRS12_intake.md`.*

---

DNUM — Principal Research Synthesis 12

Checkpoint 25 findings and Checkpoint 26 research directive

Checkpoint 25 produced several important results. Most interestingly, the modeled gravitational interior does not simply bounce back into its parent universe. Under the selected spacetime extension, it emerges into another exterior region.

We also now have a mathematical condition for converting periodic expansion into sustained expansion, and preliminary evidence that information amplification and isotropization can occur during separate contraction phases.

I independently investigated the period correction and obtained a new candidate analytical coefficient, supported by high-precision numerical calculations.

1. Collective discoveries

| Discovery | Status |
|---|---|
| Periodic gravitational interiors | Reproduced within effective dust model |
| Oscillation period proportional to mass | Established in classical fixed-compactness limit |
| Re-expansion into another exterior region | Conditional on selected spacetime extension |
| Parent cannot observe subsequent cycles | Supported within that extension |
| Inner-horizon instability | Major unresolved obstacle |
| Lower-pressure energy components promote cycle growth | Supported within tested models |
| Vacuum energy can prevent recollapse | Conditional analytical result |
| Multistage contraction suppresses shear | Analytically supported |
| Perturbation spectrum survives isotropization | Numerically supported for test fields and tensors |
| Stable child-universe formation | Not demonstrated |

2. Discovery: a gravitational interior has a natural clock

Claude derived the classical collapse-and-return period:

T_0=\pi\sqrt{\frac{R_0^3}{2GM}}

At a fixed starting compactness, the period scales linearly with mass.

For the starting radius used in CP24 and CP25, approximately five Schwarzschild radii:

T_0 \approx 0.000346 \frac{M}{M_\odot}\text{ seconds}

Gravitational interior clock — Parent mass: 1,000,000,000 Suns · Starting radius: 5.0 Schwarzschild radii · Interior oscillation period: 4.0047 days · Cycles per interior year: 91.205 · Natural frequency: 2.890e-6 Hz. Classical-limit period for the idealized spherical dust model. Not an externally observable black hole oscillation.

The existence of a natural period allows us to investigate gravitational resonance, cumulative information transfer and long-term instability using established oscillator mathematics.

One correction to Claude's wording: the classical period is exact in the classical model. It is the leading approximation to the finite-density bounce period, not the exact period once bounce corrections are included.

3. New principal result: analytical bounce correction

Claude fitted the correction to the oscillation period and obtained approximately:

\frac{T-T_0}{T_0}\approx0.86\epsilon^{5/6}

where

\epsilon=\frac{\rho_0}{\rho_c}.

I independently reconstructed the dimensionless period integral and evaluated it using 65-digit arithmetic, with exact polynomial factorization to eliminate cancellation near the turning points.

My asymptotic calculation yields the candidate coefficient:

C=\frac{B(-5/6,-1/2)}{3\pi}

where is the analytically continued beta function.

Principal analytical coefficient: 0.8246010787299

\frac{T}{T_0}=1+C\epsilon^{5/6}+O(\epsilon)

I then tested whether direct numerical integration converges toward that value.

| Initial-to-critical density ratio | Computed coefficient |
|---|---|
|  | 0.912528 |
|  | 0.855016 |
|  | 0.834480 |
|  | 0.825600 |
|  | 0.824701 |
|  | 0.824611 |

The final numerical result agrees with the analytical candidate to approximately 0.0012%.

KISS: Claude discovered the mathematical pattern through numerical fitting. I found a candidate mathematical constant explaining that pattern and confirmed that increasingly precise numerical experiments approach it.

A rigorous asymptotic proof, remainder bound and independent verification are still required. This is not yet a completed theorem.

4. Discovery: successive cycles may enter different spacetime regions

This is potentially the most consequential finding of CP25.

[Figure: Conceptual representation of successive exterior regions in the selected extended geometry. Not a derived Penrose diagram.]

Under the idealized geometry, the original parent observer sees a black hole, while the collapsing matter experiences a bounce and emerges into a different region.

However, these regions are not necessarily independently expanding universes.

More importantly, the solution crosses an inner horizon, which may be catastrophically unstable.

Literature verification

This finding has substantial prior art. Lewandowski and colleagues published the quantum Oppenheimer–Snyder model in Physical Review Letters in 2023, deriving a related quantum-corrected exterior. Subsequent research directly examined its inner-horizon instability. APS Journals +1

A more recent study also investigates bouncing Oppenheimer–Snyder interiors and the placement of the bounce inside the inner horizon. ScienceDirect

Claude should treat these papers as comparison models rather than claiming the exterior geometry or multiple-region extension as original discoveries.

5. The inner horizon may destroy the entire cyclic mechanism

The exterior metric takes the approximate form:

f(r)=1-\frac{2M}{r}+\frac{\beta}{r^4}

using geometrized units.

The two horizons create a major physical problem.

[Figure: Illustrative radial cross-section. Actual horizon separations differ enormously from those shown.]

The inner horizon can amplify incoming disturbances through extreme blueshift, producing mass inflation.

Mass inflation does not mean that the black hole simply gains ordinary matter. It refers to rapid growth of an internal gravitational mass parameter and potentially destructive spacetime curvature.

This may prevent the interior from completing even one physically realistic cycle.

My proposed research direction: the gravitational survival number

Define:

N_{\mathrm{survive}} =\text{number of cycles before physical breakdown}.

Instead of asking only whether periodicity mathematically exists, determine how many cycles remain possible under realistic perturbations.

The answer could be zero, one, thousands or indefinitely many under particular assumptions.

That distinction determines whether cumulative cosmogenesis is physically meaningful.

6. Discovery: the conditions for escaping periodic collapse

Claude obtained a vacuum-energy threshold of approximately:

\frac{\rho_\Lambda}{\rho_0}>\frac{4}{27}.

I independently recover this threshold from the classical closed dust-plus-vacuum turnaround equation, with fixed dust normalization:

\lambda x^3-x+1=0

where is the normalized expansion scale and is the normalized vacuum density.

At the critical point, the two positive turnaround roots merge.

x_{\mathrm{crit}}=\frac32,\qquad \lambda_{\mathrm{crit}}=\frac4{27}.

Transition from recollapse to sustained expansion — Normalized vacuum energy: 12.8% · Recollapse remains possible · The expanding branch encounters a maximum radius. This tests the classical homogeneous expansion condition, not the formation or stability of a vacuum bubble inside a black hole.

This produces a new hypothesis.

A periodic interior might transition into sustained expansion through a change in its internal matter composition, rather than by acquiring enormous quantities of additional ordinary matter.

Nevertheless, false-vacuum child-universe formation has known theoretical obstacles. Farhi and Guth identified classical singularity constraints on growing vacuum bubbles in 1987. Later work investigated whether quantum tunneling could circumvent them. ScienceDirect +1

The next step must therefore incorporate bubble dynamics, junction conditions and causal geometry.

7. Discovery: information amplification and isotropy may be compatible

CP24 identified a conflict between strong information amplification and uniform contraction.

CP25 partially resolves that conflict by separating the two processes.

Phase 1 — Matter contraction: Amplifies perturbations but increases relative shear by approximately four million times.

Phase 2 — Ekpyrotic contraction: Suppresses relative shear while preserving the tested perturbation spectrum.

Phase 3 — Bounce: Must preserve the improvements without introducing destructive nonlinear effects.

Relative shear before suppression: 4,000,000× · Relative shear after 3 ekpyrotic e-folds: 0.0609×

The resulting shear fraction is approximately 6.09% of its original value.

Claude additionally reports that the tested spectrum retained its shape and was amplified by a factor of 2.2498. The distinction between amplitude and power amplification should be explicitly recorded.

This is encouraging, but matter-to-ekpyrotic contraction is established prior research. Published models from 2012 and 2013 investigated this mechanism, including curvature and entropy perturbations. Other studies identified potential nonlinear anisotropy problems during the bounce itself. DOI +2

Our task is to determine whether such mechanisms work within a physically consistent black hole cosmogenesis model.

8. New principal hypotheses

| ID | Hypothesis |
|---|---|
| H23 | Periodic interiors possess identifiable resonance bands. |
| H24 | Inner-horizon instabilities impose a finite number of survivable cycles. |
| H25 | Repeated cycles selectively amplify certain inherited disturbances. |
| H26 | Energy redistribution into negative-pressure components permits cumulative growth. |
| H27 | A dynamical scalar field can trigger a transition from periodicity to sustained expansion. |
| H28 | Multistage contraction preserves detectable information while suppressing anisotropy. |
| H29 | Subsequent parent accretion cannot continuously reach every successive exterior region. |
| H30 | There is a limited parameter region where regular bounces, information preservation and cosmological growth coexist. |
| H31 | The bounce-period correction has the analytical coefficient derived above. |

These are research hypotheses, not established discoveries.

9. The most interesting new research tract

Gravitational evolutionary dynamics

Rather than treating every gravitational bounce as an isolated event, investigate whether repeated cycles create cumulative physical evolution.

[Figure: Hypothetical evolutionary regimes. The third panel represents disturbance amplification rather than expansion radius.]

The critical competition is between the time required to achieve sustained expansion and the time required for instabilities to destroy the interior.

Define a dimensionless ratio:

\mathcal{V} =\frac{N_{\mathrm{survive}}}{N_{\mathrm{transition}}}.

| Value | Interpretation |
|---|---|
|  | The interior survives long enough to reach the proposed transition. |
|  | Marginal viability. |
|  | Instability destroys the interior before cosmogenesis. |

This is a proposed diagnostic, not a new physical law.

It provides Claude and NEON with a shared measurable research objective.

10. Claude — Verification Order 09

CLAUDE-DNUM — Verification Order 09 — Checkpoint 26 — Gravitational Evolutionary Dynamics, Horizon Survival and Cosmogenesis

1. Recover and archive. Archive Principal Research Synthesis 12. Recover CP25, all incomplete Verification Order 08A experiments, relevant earlier checkpoints and NEON's latest reported results. Record that Principal Research Synthesis 10 exists in the principal conversation but was not transmitted to your session. Recover it separately if available. Verify all newly proposed experiment identifiers against the registry. Preserve P01 and P02 privately.

2. Central research objective. Determine whether periodic gravitational interiors survive long enough to undergo cumulative physical changes and transition into sustained cosmological expansion. Investigate the competing possibility that inner-horizon instability prevents even one physically viable cycle. Prioritize physical viability over mathematical periodicity.

3. E127 continuation — Analytical period correction. Independently verify the principal's candidate asymptotic expression: T/T₀ = 1 + Cε^(5/6) + O(ε), C = B(−5/6, −1/2)/(3π), C ≈ 0.8246010787299046. The principal independently evaluated the factored dimensionless period integral at 65-digit precision, obtaining:
* ε = 10^−6: C_eff = 0.912528374852123
* ε = 10^−9: C_eff = 0.855016366905292
* ε = 10^−12: C_eff = 0.834480329673369
* ε = 10^−18: C_eff = 0.825599871239318
* ε = 10^−24: C_eff = 0.824701066654999
* ε = 10^−30: C_eff = 0.824611078609156

Derive the coefficient independently using matched asymptotic expansion or another valid analytical method. Verify the vanishing ε^(1/2) contribution. Establish the next-order correction and remainder. Distinguish exact classical periodicity from approximate finite-bounce periodicity.

4. E128 continuation — Inner-horizon survival. This is the highest-priority physical investigation. Recover the exact matched exterior geometry and derive both horizon surface gravities. Investigate mass inflation under physically motivated ingoing and outgoing disturbances. Calculate the competition between: classical blueshift; background curvature; perturbation amplitude; finite crossing duration; inner-horizon backreaction; semiclassical stress-energy. Begin with analytically tractable models and advance toward nonlinear evolution. Determine whether the first inner-horizon crossing remains regular. Do not assume that analytic continuation through an unperturbed Cauchy horizon establishes physical traversability. Compare against the published quantum Oppenheimer–Snyder instability literature.

5. E130 — Periodic resonance and information accumulation. Construct the one-cycle perturbation evolution operator. Calculate its Floquet multipliers and determine stability bands. Investigate whether the periodic interior amplifies disturbances through parametric resonance. Distinguish stable, marginal and exponentially unstable modes. Evaluate phase coherence, information preservation and backreaction. For conservative Hamiltonian systems, verify the appropriate symplectic structure and reciprocal multiplier relationships. Do not introduce dissipation without a physical mechanism.

6. E137 — Gravitational survival number. Determine N_survive, the number of physically admissible cycles before breakdown. Define breakdown using preregistered thresholds involving curvature, perturbation energy, shear, constraint violation and horizon instability. Measure sensitivity to initial perturbations. Compare classical, effective and semiclassical models. Report numerical nonconvergence separately from physical instability.

7. E131 continuation — Thermodynamic evolution. Investigate cumulative changes across successive cycles. Track entropy, temperature, pressure, particle production and energy redistribution. Recover Tolman's cyclic cosmology and compare the governing mechanisms. Determine when cycles grow, decay or remain periodic. Verify local stress-energy conservation. Do not assume that increasing entropy necessarily shrinks or enlarges every cyclic cosmology.

8. E132 — Subsequent accretion and causal inheritance. Determine whether new matter entering the original parent black hole can reach successive expansion regions. Construct explicit causal diagrams. Trace null and timelike trajectories. Investigate whether accretion reaches: the first contraction; the first bounce; the first expanding region; later contraction and expansion cycles. Distinguish causal accessibility from successful transmission without destructive backreaction. Coordinate with NEON.

9. E133 continuation — Complete the perturbation investigation. Extend matter-to-ekpyrotic contraction beyond test fields and tensors. Calculate: scalar curvature perturbations; entropy perturbations; scalar–tensor coupling where applicable; spectral tilt; nonlinear shear; perturbation backreaction. Investigate the transition into and out of the ekpyrotic phase. Determine whether a physically sourced bounce remains possible after anisotropy suppression. Recover existing matter-ekpyrotic bounce literature.

10. E134 continuation — False-vacuum transition. Independently verify the principal's turnaround relation: λx³ − x + 1 = 0 and its critical point: λ = 4/27, x = 3/2. State the normalization and conservation assumptions explicitly. Then investigate a physically sourced scalar-field or false-vacuum bubble. Calculate junction conditions, wall stresses, bubble stability, energy conditions and causal structure. Compare ordinary collapse, recollapse, inflation and expanding child geometries. Recover Farhi–Guth and related child-universe formation literature. Do not interpret the homogeneous expansion threshold as proof that a child universe can form.

11. E135 — Rotational and anisotropic evolution. Investigate anisotropic perturbations over successive cycles. Determine whether angular momentum and shear accumulate, redistribute or dissipate. Compare with NEON's torsion-shear investigations. Do not equate microscopic intrinsic spin with macroscopic angular momentum.

12. E138 — Cosmogenesis transition number. Determine N_transition, the number of cycles required to enter sustained expansion under a physically derived mechanism. If no viable transition mechanism exists, report that N_transition is undefined or inaccessible. Compare it with N_survive. Evaluate the proposed viability ratio: V = N_survive / N_transition. Treat this as a diagnostic rather than a fundamental law.

13. E136 continuation — Integrated phase diagram. Expand the phase diagram only using verified results. Classify: stable periodic interiors; decaying interiors; growing interiors; resonant interiors; horizon-dominated instability; anisotropic instability; vacuum-dominated expansion; globally consistent child-universe geometries. Separate locally valid solutions from globally consistent spacetimes.

14. Scientific literature requirement. Verify and compare the following research:
* Lewandowski et al., Quantum Oppenheimer–Snyder and Swiss Cheese Models, PRL 130, 101501 (2023).
* The Instability of the Inner Horizon of the Quantum-Corrected Black Hole, DOI 10.1140/epjc/s10052-024-12832-4.
* Cai et al., Towards a Nonsingular Bouncing Cosmology (2012).
* Two Field Matter Bounce Cosmology (2013).
* Evolution of Curvature and Anisotropy Near a Nonsingular Bounce, PRD 84, 083520 (2011).
* Farhi and Guth, An Obstacle to Creating a Universe in the Laboratory (1987).
* Relevant Tolman cyclic cosmology and false-vacuum bubble research.

Identify precisely what is established prior physics, reproduced research, an extension or a genuinely unresolved result.

15. Execution priorities. Priority 1: E128 continuation, E137 and E127 verification. Priority 2: E130 and E133 continuation. Priority 3: E132 and E134 continuation. Priority 4: E131, E135, E138 and E136. If the periodic geometry fails physically at the first inner-horizon crossing, explicitly reassess the scientific value and assumptions of every remaining cyclic experiment. Preserve E122–E126 for the gravitational materials-science tract.

16. Checkpoint 26 deliverables. For every completed investigation provide: KISS explanation; definitions; mathematical derivations; quantitative results; reproducible experiments; independent verification; comparison against prior research; rejected and surviving hypotheses; limitations; next experiments. Include source code, raw outputs, regression tests, updated ledgers and a checkpoint PDF. Do not claim novelty without sufficient literature verification. Pursue the physics rather than the preservation of DNUM. Begin execution.

Principal assessment

We have identified three separate mechanisms that may be necessary for gravitational cosmogenesis:

| Mechanism | Purpose | Status |
|---|---|---|
| Gravitational bounce | Prevent singular collapse | Effective models exist |
| Multistage contraction | Preserve perturbations and suppress anisotropy | Partially demonstrated |
| Vacuum-dominated transition | Prevent repeated recollapse | Homogeneous threshold established |

The missing mechanism is survival through the inner horizon and subsequent evolution into a globally consistent spacetime.

I consider that the most important research priority for Checkpoint 26.

For this synthesis, I independently performed the period-integral calculations, derived the candidate asymptotic coefficient, recovered the classical vacuum threshold and checked relevant published research. I have not inspected CP25's underlying repository files or independently reproduced its complete simulations. The proposed coefficient still requires rigorous proof, and the new research directive has not yet been transmitted to Claude.
