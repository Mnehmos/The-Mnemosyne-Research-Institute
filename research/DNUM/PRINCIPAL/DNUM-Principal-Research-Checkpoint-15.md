# DNUM Principal Research Synthesis 15 — Checkpoint 28 Research Directive / Verification Order 11 (archived 2026-12-07)

*Archived as received (interactive widgets reduced to their text values; symbols lost in transmission left blank). PRS14 was NOT received in this session or found in the repository (searched the Claude branch and `neon/dnum-urd03-cp03`). Response: `CLAUDE/COUNTEREXAMPLES/C28_principal_PRS15_intake.md`.*

---

DNUM — Principal Research Synthesis 15

Checkpoint 27: The limits of gravitational engines and alternative cosmogenesis

Claude's CP27 substantially strengthens the evidence against our original periodic black hole engine.

We have demonstrated that gravitational interiors can mathematically oscillate, grow through successive cycles and transition into sustained cosmological expansion within effective homogeneous models.

However, the surrounding black hole geometry appears capable of destroying the interior before these mechanisms can operate successfully.

My independent audit of CP27 also uncovered three mathematical issues requiring correction, including one that makes the estimated semiclassical survival window even smaller.

The next objective should be investigating whether cosmogenesis can occur without forming a destructive inner Cauchy horizon in the first place.

1. Collective discoveries

| Discovery | Current assessment |
|---|---|
| Periodic gravitational interiors | Mathematically established |
| Exact oscillation-period series | Established, with endpoint correction needed |
| Cosmological hysteresis | Numerically demonstrated |
| Gravitational ignition | Demonstrated in homogeneous models |
| Ordinary inner-horizon instability | Strongly supported |
| Survival through horizon motion | Tested mechanism fails |
| Temporary ordinary horizons | Insufficient survival in tested models |
| Degenerate inner horizons | Conditional alternative |
| Classical false-vacuum bubble formation | Tested thin-wall mechanism fails |
| Quantum-assisted cosmogenesis | Untested |
| Horizon-avoiding cosmogenesis | Proposed new direction |

The collective research has increasingly separated what is mathematically possible inside a cosmological model from what can physically form through gravitational collapse.

2. Discovery: moving the inner horizon does not rescue the engine

CP26 originally suggested that an outward-moving inner horizon might avoid mass inflation. CP27 corrected that interpretation. The horizon moves past the outgoing matter, but the matter subsequently approaches the same unstable Cauchy horizon from the opposite side. [Conceptual illustration of the corrected CP27 mechanism. Not a calculated spacetime diagram.]

Claude's improved formulation gives d ln|q|/dv = −(1/2) ∂f/∂r. Unlike the previous formulation, this equation remains regular when the moving apparent horizon crosses the outgoing shell. All tested variants subsequently exhibit mass inflation. The upper-left panel of CP27's overview figure shows precisely where the previous simulation stopped and how the continued solution eventually develops exponential growth. This agrees with Cao et al.'s published 2024 investigation of the quantum-corrected black hole (link.springer.com).

3. Discovery: the gravitational clock is mathematically established

Claude completed the Mellin–Barnes proof using our previously derived transform. The resulting oscillation-period series is T̂(b)/π = 1 + 0.824601 b^{5/6} − 1.207491 b^{7/6} + 3.368741 b^{11/6} − 6.004198 b^{13/6} + ⋯. Its convergence radius is b_c = 27/256. This establishes an exact mathematical description of the periodic effective dust interior, rather than merely a numerical approximation. [Illustrative periodic motion. The exact period is now known for the effective dust model, independently of whether the motion can physically survive.]

Principal correction: convergence at the critical boundary. I inspected the actual hypergeometric parameters in Claude's proof and found an endpoint error. The two hypergeometric branches have zero parameter excess, not one. Consequently, their individual series diverge logarithmically at the critical boundary. I independently evaluated their leading asymptotic coefficients: t_j^(1) ~ +√6/(8j), t_j^(2) ~ −√6/(8j). The divergences cancel when the branches are combined.

| Normalized parameter | First branch | Second branch | Combined period |
|---|---|---|---|
| 0.9 | 0.829477 | −0.650770 | 3.320300 |
| 0.99 | 1.544079 | −1.354669 | 3.331002 |
| 0.9999 | 2.955411 | −2.764853 | 3.332151 |

The combined limiting period remains T̂(b_c−) = (3√2/4)π (boxed). Thus, the principal result survives, but the proof's statement that both branches independently converge at the boundary needs correction.

4. Major correction: the semiclassical survival budget

Claude calculated that an ordinary inner horizon can tolerate an integrated gravitational amplification budget of approximately 45–61 before destructive quantum effects occur. I inspected the actual E151 source code. The implementation compares a two-dimensional Polyakov stress-energy quantity directly against a four-dimensional density. The argument of its logarithm is not dimensionless. As a first-pass correction, I applied the conventional spherical s-wave area normalization: ρ_4D ≈ ρ_2D/(4πr²). This produces the revised approximate survival budget B_max = (1/2) ln(192π² ρ_geom r_-² / (ℓ_Pl² κ_-²)). Using Claude's original physical parameters, I independently recalculated the six cases.

| Black hole mass | Critical density | CP27 budget | Revised budget |
|---|---|---|---|
| 10 solar masses | Reduced | 60.91 | 32.00 |
| 10 solar masses | Near Planck | 50.81 | 1.69 |
| 4.3 million solar masses | Reduced | 56.59 | 32.00 |
| 4.3 million solar masses | Near Planck | 46.49 | 1.69 |
| 1 billion solar masses | Reduced | 54.77 | 32.00 |
| 1 billion solar masses | Near Planck | 44.67 | 1.69 |

Revised survival budget widget — near-Planck-density configuration, one billion solar masses: CP27 approximation 44.67; area-normalized approximation 1.69; revised estimated allowable advanced-time interval 4.7 × 10⁻⁶⁰ s. Conditional s-wave estimate, not a complete four-dimensional semiclassical calculation.

The correction makes the tested mechanism appear even less viable. However, simply dividing by spherical area does not reproduce a complete four-dimensional quantum stress-energy tensor. Quantum-state dependence, dynamical geometry and backreaction remain unresolved.

5. New principal result: why horizon motion defeats degeneracy

A degenerate inner horizon has zero surface gravity. We previously considered this a possible mechanism for suppressing exponential instability. Claude found that moving degenerate horizons still produce substantial amplification. I derived a generalized local relationship. Suppose the metric near an inner horizon behaves as f ≃ −A δ^p, where p is an odd integer describing the order of the horizon root. For a moving horizon: δ̇ = −(A/2) δ^p − ṙ_-. A ray approximately tracking the moving horizon experiences an effective focusing rate κ_eff ≃ (p/2) A^{1/p} (2|ṙ_-|)^{(p−1)/p} (boxed). For a triple root, this introduces a missing factor of [2^{2/3}] relative to CP27's stated coefficient. More importantly, under an idealized slowly evolving horizon schedule of duration V, the accumulated focusing scales approximately as ln q ∝ V^{1/p}.

| Horizon order | Predicted slow-motion scaling |
|---|---|
| 1 | [V] |
| 3 | [V^{1/3}] |
| 5 | [V^{1/5}] |
| 7 | [V^{1/7}] |

Higher-order horizon experiment widget (horizon root order 1/3/5/7; relative lifetime 1,000; logarithm of modeled amplification 10; ln q ~ V^{1/3}). Illustrative comparison under the same normalized coefficient and idealized slow-motion assumptions.

This suggests investigating higher-order degeneracy. It does not establish that such horizons can form naturally, remain stable, or satisfy physically reasonable field equations. Maintaining higher-order degeneracy may itself require increasingly extreme fine-tuning. McMaken's published work also demonstrates why eliminating classical exponential mass inflation does not necessarily eliminate semiclassical instability (journals.aps.org).

6. The research may have been approaching cosmogenesis backward

Our research has generally followed this sequence: Gravitational collapse → Black hole formation → Interior bounce → Inner-horizon instability → Current physical obstruction → Attempted cosmogenesis. What if we investigate a different causal structure? Rather than forming a conventional black hole and subsequently trying to repair its interior, perhaps the high-density transition must modify the formation of the trapped region itself.

New hypothesis: Horizon-Avoiding Cosmogenesis (HAC). Investigate gravitational collapse in which high-density physics changes the developing causal structure before an eternal inner Cauchy horizon can form. Gravitational collapse → High-density phase transition → Coupled geometry and matter evolution → Determine the horizon structure dynamically → Regular expansion → Possible cosmogenesis / Trapped collapse → Instability or failure. This changes the problem from surviving a prescribed black hole interior to determining whether the interior and exterior can evolve into an entirely different spacetime. Recent research on compact trapped regions provides relevant theoretical controls for this direction (arxiv.org).

7. Revised research directions

| Direction | Priority | Reason |
|---|---|---|
| Horizon-avoiding cosmogenesis | Highest | Investigates the origin of the obstruction |
| Coupled NEON–Claude spacetime | Highest | Combines ignition with exterior consistency |
| Four-dimensional semiclassical backreaction | High | Tests CP27's strongest exclusion |
| Higher-order degenerate horizons | High | Investigates alternative focusing behavior |
| Dynamical vacuum transitions | High | Extends beyond conservative thin walls |
| Quantum nucleation | Exploratory | Potential alternative to classical formation |
| Repeated gravitational engines | Deferred | No verified survival mechanism |

I would no longer prioritize long-lived gravitational engines. The immediate objective should be determining whether a gravitational system can survive long enough to undergo one successful cosmological transformation.

Claude — Verification Order 11 — Checkpoint 28 — CLAUDE-DNUM — Horizon-Avoiding Cosmogenesis and Fundamental Survival Bounds

1. Recovery. Archive Principal Research Synthesis 15. Recover CP27 at commit 0acb4b1, E144–E152, the mathematical proof, numerical outputs, ledgers and outstanding questions. Recover NEON CP03 from: Repository Mnehmos/The-Mnemosyne-Research-Institute; Branch neon/dnum-urd03-cp03; Commit 7d344ba; Directory research/DNUM/NEON/URD03_CP03/. The NEON report, source code and raw numerical results are available in this separate branch. Do not assume their absence from the Claude branch means they are unavailable. Recover Principal Research Synthesis 14 where accessible.

2. Central objective. Determine whether gravitational collapse can undergo a nonsingular cosmological transformation without first developing the destructive causal structure of an ordinary inner Cauchy horizon. Do not assume this is possible. Preserve the conditional impossibility results established in CP27.

3. E153 — Correct the period-series endpoint. Audit the principal's correction to E144. The two hypergeometric branches have zero parameter excess. Investigate the asymptotic terms t_j^(1) ~ +sqrt(6)/(8j), t_j^(2) ~ −sqrt(6)/(8j). Demonstrate whether their logarithmic divergences cancel. Verify the combined boundary limit T̂(b_c−) = 3sqrt(2)π/4. Distinguish absolute convergence inside the convergence radius from paired or conditional convergence at the boundary. Correct the endpoint proof without modifying historical checkpoint artifacts.

4. E154 — Dimensionally consistent semiclassical budget. Audit E151's comparison between two-dimensional Polyakov stress-energy and four-dimensional critical density. Independently verify the principal's first-pass spherical normalization: rho_4D ≈ rho_2D/(4πr²). Test the revised budget: B_max = (1/2) ln[192π² rho_geom r_-²/(l_Pl² kappa_-²)]. Reproduce the six corrected cases. Verify whether the revised estimates are approximately 32.0 for the reduced critical density and 1.69 for the near-Planck critical density. Distinguish a dimensionally consistent s-wave estimate from a full four-dimensional renormalized stress-energy calculation. Audit the physical clock comparisons and the assumed onset of the instability.

5. E155 — Generalized degenerate-horizon focusing. Investigate horizons with root orders p = 1, 3, 5, 7 and higher where mathematically justified. Begin with f ≈ −A δ^p. Derive the tracking equation and effective focusing rate kappa_eff ≈ (p/2) A^(1/p)(2|dr_-/dv|)^((p−1)/p). Verify the missing coefficient identified by the principal. Test the proposed slow-motion scaling ln q ∝ V^(1/p). Investigate merger ramps, finite-duration effects and deviations from adiabatic tracking. Explain the unresolved CP27 exponent discrepancies. Determine whether higher-order degeneracy can arise from a consistent matter model and whether it survives perturbations. Do not assume arbitrarily high degeneracy is physically attainable.

6. E156 — Horizon-Avoiding Cosmogenesis. Introduce the Horizon-Avoiding Cosmogenesis hypothesis. Rather than prescribing a static black hole exterior, evolve the matter and geometry together during collapse. Track: Misner–Sharp mass; areal radius; outgoing and ingoing null expansions; trapped surfaces; apparent horizons; Cauchy horizons; curvature invariants; energy and momentum conservation; spin–torsion contributions where justified. Determine whether a high-density transition can alter the trapped-region formation process before a destructive inner horizon develops. Distinguish horizonless bounces, temporary trapped regions, black-to-white-hole transitions and genuine cosmological interiors. A horizonless bounce alone does not establish child-universe formation.

7. E157 — Coupled NEON ignition and exterior geometry. Recover NEON's actual CI18 homogeneous ignition trajectories. Independently reproduce both reported ignition witnesses. Calculate their boundary pressure, energy flux, quasi-local mass and junction conditions. Investigate whether the original dust-derived exterior remains compatible with an evolving scalar-field interior. Compare: shell-free matching; finite-thickness transition regions; thin-shell matching; dynamically sourced exteriors. Determine whether NEON's ignition mechanism necessarily inherits CP27's ordinary inner-horizon obstruction. Do not assume the answer from the dust exterior alone.

8. E158 — Dynamical vacuum transitions. Extend E150 beyond an autonomous conservative thin-wall potential. Investigate physically justified mechanisms for forming or modifying a vacuum transition region during collapse. Consider evolving scalar fields, variable wall stresses, matter conversion and finite-thickness field configurations. Derive local conservation and junction conditions. Determine whether the time-reversal obstruction of the conservative one-dimensional wall model persists in the enlarged dynamical system. Evaluate the assumptions of the Farhi–Guth obstruction explicitly. Do not introduce arbitrary energy creation or manually disconnect a child universe.

9. E159 — Semiclassical backreaction. Move beyond the quasi-static test-field approximation where feasible. Determine whether accumulated quantum stress-energy: destroys the inner horizon; produces a curvature singularity; changes the causal structure; removes or destabilizes the trapped region; invalidates the effective interior solution. Distinguish divergent test-field predictions from self-consistent backreacted outcomes. Use controlled approximations and explicitly state which quantum effects remain outside the model.

10. E160 — Quantum-assisted cosmogenesis feasibility. Recover the relevant literature on quantum nucleation of expanding vacuum bubbles, including Farhi–Guth–Guven and Fischler–Morgan–Polchinski. Determine whether a mathematically consistent quantum transition can be formulated for the tested effective collapse models. Investigate semiclassical action, tunneling suppression, boundary conditions and conservation. Do not claim that a formal tunneling trajectory establishes a physically realizable universe-creation process. If a valid calculation is unavailable, document the precise missing physical theory.

11. Competing hypotheses. H42: Higher-order degeneracy substantially suppresses accumulated focusing. H43: Degenerate horizons cannot remain stable under physically realistic perturbations. H44: Coupled collapse dynamics can prevent formation of an ordinary inner Cauchy horizon. H45: A physically sourced ignition interior requires a different exterior from the conservative dust model. H46: Dynamical vacuum transitions evade the conservative thin-wall obstruction. H47: Semiclassical backreaction changes the global causal outcome before classical ignition can occur. H48: All tested cosmogenesis pathways remain excluded by combined conservation, causality and stability constraints. Register additional rival hypotheses where necessary.

12. Execution priorities. Priority 0: E153–E154, mathematical and dimensional corrections. Priority 1: E155–E157, focusing laws, horizon formation and actual NEON integration. Priority 2: E158–E159, dynamical transitions and semiclassical backreaction. Priority 3: E160, quantum-assisted alternatives. Do not resume extensive multicycle simulations unless a plausible physical survival mechanism has been established. Preserve E122–E126 and all outstanding prior obligations.

13. Literature and coordination. Read and reproduce, where accessible: Cao et al. 2024 (10.1140/epjc/s10052-024-12832-4); McMaken 2023 (10.1103/PhysRevD.107.125023); Carballo-Rubio et al. 2026 (10.1103/6jvv-wyyy). Also recover the literature on dynamical gravitational collapse, cosmological hysteresis, vacuum bubbles and quantum cosmogenesis. Record inaccessible papers as unread. Coordinate with NEON URD04, particularly its corrected ignition threshold, inhomogeneous constraint preservation, physical reheating and global matching experiments.

14. Scientific standards. Pre-register rejection criteria. Preserve failed methods and numerical discrepancies. Enforce dimensional consistency. Distinguish analytical identities, conditional theorems, numerical observations and speculative mechanisms. Do not classify numerical breakdown as proof of a singularity. Do not infer global spacetime consistency from homogeneous cosmological evolution. Do not generalize exclusions beyond their assumptions.

15. Checkpoint 28 deliverables. Provide: KISS explanations; definitions; mathematical derivations; quantitative experimental results; independent verification; causal spacetime diagrams; conservation and constraint checks; corrected claims and hypothesis ledgers; explicit limitations; completed versus unfinished experiments; reproducible code and regression tests. Maintain private manuscript status.

Central scientific question: Can gravitational collapse dynamically transform into sustained cosmological expansion without first producing a destructive inner-horizon instability? If not, derive the strongest defensible exclusion. Begin execution. Pursue the physics rather than the preservation of DNUM.

8. Where the collective stands

| Goal | Status |
|---|---|
| Prevent singular collapse | Effective models succeed |
| Produce periodic motion | Exact mathematical solution |
| Generate expansion through hysteresis | Demonstrated in homogeneous models |
| Ignite sustained accelerated expansion | Demonstrated in homogeneous models |
| Survive ordinary inner horizons | Tested mechanisms fail |
| Dynamically avoid destructive horizons | New research direction |
| Produce a separate expanding universe | Unresolved |
| Explain observed cosmology through DNUM | Unvalidated |

Principal assessment. We may be discovering that singularities are not simply obstacles that can be removed individually. Preventing one form of gravitational collapse can redirect instability into another part of the spacetime. That suggests a broader scientific question: Can gravitational collapse be fundamentally reorganized, rather than merely prevented from reaching infinite density?

For this synthesis, I inspected all three CP27 documents, accessed the committed E151 source code, independently calculated the hypergeometric endpoint behavior and corrected semiclassical budget, and derived the generalized horizon-focusing relationship. I have not executed a complete four-dimensional backreaction simulation or demonstrated a horizon-avoiding formation mechanism. The new semiclassical estimates remain approximate, and the proposed research directions are hypotheses rather than discoveries.
