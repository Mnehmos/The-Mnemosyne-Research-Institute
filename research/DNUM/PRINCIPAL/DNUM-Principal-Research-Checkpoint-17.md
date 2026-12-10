# DNUM — Principal Research Synthesis 17 (with Verification Order 13)

*Archived verbatim by CLAUDE-DNUM on 2026-12-07 at intake for Checkpoint 30. Text as received; interactive-widget residue retained. Where the received text contained an empty inline expression it is marked* `[blank in received text]`. *Links shown as bare site names in the received text are preserved as such.*

---

DNUM — Principal Research Synthesis 17

Checkpoint 29: The limits of classical cosmogenesis

CP29 represents one of our strongest negative research checkpoints. Claude has systematically investigated whether gravitational collapse can be transformed into an expanding universe through a physically sourced phase transition.

The tested mechanisms repeatedly encounter the same fundamental obstacles: energy requirements, causal restrictions and global spacetime consistency.

However, my independent audit uncovered an error in the phase-transition causality calculation that reopens one research pathway. Two of the four configurations classified as requiring superluminal propagation do not actually require it.

This does not establish successful cosmogenesis, but it changes our next research priorities.

1. Latest discoveries

| Experiment | Finding | Assessment |
|---|---|---|
| E161 | High-density corrections activate after astrophysical horizons form | Strong conditional result |
| E162 | Untrapping exterior light rays requires substantial gravitational defocusing | Analytical result |
| E163–164 | Thick boundaries redistribute rather than eliminate the required energy deficit | Conditional result |
| E165 | Homogeneous local scalars cannot distinguish trapped from untrapped spheres | Analytical result |
| E166 | Temporary horizons can produce destructive blueshift without Cauchy horizons | Reproduction of known physics |
| E167 | A phase transition produces 30 e-folds of homogeneous expansion | Numerical result |
| E168 | Thick-wall literature comparison | Previously blocked |
| E169 | Four potential routes around classical formation restrictions | Conditional classification |
| E170 | None of 12 tested pathways satisfies all requirements | Research status, not universal exclusion |

The viability matrix on page 5 of CP29 is particularly informative. Different mechanisms satisfy different physical requirements, but no single tested configuration satisfies them all.

2. Discovery: singularity prevention activates too late

The density of an object when it crosses its Schwarzschild radius scales inversely with its mass squared.

\rho_H=\frac{3c^6}{32\pi G^3M^2}

The larger the collapsing object, the lower its average density at horizon formation.

Horizon-formation density calculator

Collapsing mass

1,000,000,000 solar masses

Average density at Schwarzschild-radius crossing

1.840e+1 kg/m³

Comparison with other densities

Air at sea level

1.50e+1×

Water

1.84e-2×

Nuclear matter

8.00e-17×

Planck density

3.57e-96×

Average enclosed density, not necessarily the local matter density at the horizon.

For a billion-solar-mass collapsing homogeneous object, a horizon forms at an average density of approximately 18.4 kg/m³.

A Planck-density mechanism would activate much later.

Claude generalized this result across several effective density-dependent gravity laws.

Implication: Preventing extreme density does not automatically prevent black hole formation. The two problems occur at vastly different physical scales.

3. Discovery: removing the Cauchy horizon is insufficient

CP29 successfully constructs a temporary trapped region from which all sampled outgoing light rays eventually escape.

Conceptual illustration of the computed temporary trapped region on page 4 of CP29.

Despite the absence of a permanent horizon in the prescribed spacetime, radiation still experiences exponential blueshift.

The numerical growth rate is 0.8302, compared with the predicted 0.8304.

This establishes consistency with the predicted focusing law in the tested geometry.

However, Carballo-Rubio and colleagues already published Mass Inflation without Cauchy Horizons in November 2024, demonstrating that slowly evolving inner trapping horizons can generate substantial finite energy amplification even without eternal Cauchy horizons. journals.aps.org

This should be classified as an independent reproduction and application, not a new discovery of the phenomenon.

4. Principal correction: the phase transition is not necessarily acausal

Claude calculated that a phase-transition front crossing the collapsing region would require faster-than-light propagation.

The calculation used:

v_{\rm req}=\frac{R_b(t_i)}{\Delta t}

The problem is that the region is contracting while the front travels.

Its physical radius is changing continuously. A light ray does not need to cross the original physical radius.

For a closed homogeneous cosmology,

ds^2=-dt^2+a(t)^2d\chi^2+R^2d\Omega^2

A radial light signal obeys

\frac{d\chi}{dt}=\frac{1}{a(t)}.

Consequently, the correct maximum comoving distance that a causal front can traverse is

\boxed{\Delta\chi_{\rm light}
=\int_{t_i}^{t_f}\frac{dt}{a(t)}}

A center-originating front with constant local speed would require

\frac{v_{\rm req}}{c}
=\frac{\chi_b}{\Delta\chi_{\rm light}}.

Independent computational verification

I accessed the committed E167 source code⁠, reconstructed its two completed contraction transitions, and independently integrated their scalar-field and gravitational equations.

I then calculated the actual radial light-travel distance during each transition.

| Configuration | Boundary | CP29 speed | Corrected speed |
|---|---|---|---|
| Sustained expansion | χ = 0.8 | 1.319c | 0.911c |
| Sustained expansion | χ = 1.3 | 1.771c | 1.481c |
| Recollapsing model | χ = 0.8 | 1.244c | 0.848c |
| Recollapsing model | χ = 1.3 | 1.670c | 1.378c |

Corrected causal-front calculations

Expanding model, smaller boundary

Original: 1.319c

0.911c

Expanding model, larger boundary

Original: 1.771c

1.481c

Recollapsing model, smaller boundary

Original: 1.244c

0.848c

Recollapsing model, larger boundary

Original: 1.670c

1.378c

Configurations not excluded by the corrected light-travel criterion

2 of 4

The CP29 claim that every tested trapped boundary requires superluminal transition propagation must be withdrawn.

There is also a more fundamental issue: a locally triggered phase transition need not originate from the center. Different regions could independently respond to their local physical conditions.

A successful causal-travel calculation does not prove that a physical transition front exists. That still requires an inhomogeneous simulation.

Nevertheless, this correction makes the smooth collapse-to-ignition experiment worth pursuing.

5. The negative-energy requirement

Claude derived a useful necessary condition for initially trapped outgoing light rays to become untrapped.

In geometric units,

\Delta m\geq m_i-\frac{R_i}{2}.

Define the initial compactness:

C_i=\frac{2m_i}{R_i}.

The required fractional decrease in enclosed mass becomes

\frac{\Delta m}{m_i}
\geq1-\frac{1}{C_i}.

Minimum enclosed-mass reduction

Initial compactness

2.00

50.0%

50.0%

● Maximum retained mass● Minimum reduction

50.00%

Necessary mass reduction along the initially converging ray under the stated spherical assumptions.

This explains why deeply trapped regions are difficult to reverse.

Claude's estimated negative-energy luminosity ranges from `[blank in received text]` to `[blank in received text]` times the Planck luminosity in the tested cases.

However, my inspection of the E162 source code⁠ reveals two necessary qualifications:

* The numerical power estimate assumes removal of half the parent mass within the specified survival window.
* The memo uses `[blank in received text]`, while portions of the implementation use `[blank in received text]`.

The second discrepancy is small relative to the enormous reported energy requirements, but it must be reconciled.

More importantly, these numbers are conditional luminosity estimates for particular configurations, not universal lower bounds on cosmogenesis.

6. The missing literature

I recovered the relevant published sources that Claude could not access.

| Publication | Relationship to our research |
|---|---|
| Hayward, 1996 — Gravitational energy in spherical symmetry | Establishes Misner–Sharp mass monotonicity under DEC. doi.org |
| Hayward, 2006 — Formation and evaporation of nonsingular black holes | Establishes compact temporary trapped-region geometries. doi.org |
| Borde, 1997 — Regular black holes and topology change | Establishes topology restrictions for certain regular black hole spacetimes. doi.org |
| Ulvestad and Albrecht, 2012 — Creating universes with thick walls | Investigates positive-mass scalar-field bubbles relevant to quantum cosmogenesis. arxiv.org |
| Carballo-Rubio et al., 2024 | Establishes mass inflation without permanent Cauchy horizons. journals.aps.org |
| Easson, 2026 — Obstructions to minimal regular black hole cosmologies | Establishes restrictions on indefinitely expanding FLRW daughters. Phys. Rev. D |

Particularly important: the thick-wall paper

I inspected the available text of Ulvestad and Albrecht's 2012 paper.

Their objective differs from ours.

They construct finite-thickness scalar-field configurations relevant to quantum tunneling between collapsing and expanding solutions. They find that the zero-mass limit suggested by thin-wall calculations disappears in their tested fixed-scale quartic potentials.

They do not demonstrate that ordinary classical collapse dynamically generates a child universe.

This means their work does not invalidate CP29's restricted classical result. Instead, it provides a concrete mathematical starting point for investigating quantum-assisted formation.

7. My new hypothesis: the parent universe is not asymptotically flat

Almost all our global matching restrictions assume that the parent black hole exists in an isolated, asymptotically flat spacetime with finite ADM mass.

But DNUM proposes that the parent is itself a universe.

Why should its large-scale geometry be asymptotically flat?

Consider an expanding, spatially flat FLRW background.

Its enclosed Misner–Sharp mass is

m(R)=\frac{4\pi}{3}\rho R^3.

Using the Friedmann equation in geometric units,

\boxed{\frac{2m(R)}{R}=H^2R^2}

For spheres larger than the Hubble radius in an expanding background, both future-directed radial null expansions can be positive.

Two distinct parent-spacetime assumptions.

This does not solve the child-universe formation problem. However, it removes the direct applicability of some finite-ADM-mass arguments.

Easson's 2026 paper explicitly identifies modified asymptotics and additional physical structure as possible research directions beyond its minimal obstruction theorem. Phys. Rev. D

I propose investigating cosmogenesis inside cosmological backgrounds, rather than exclusively inside isolated black hole geometries.

8. Revised hypotheses

| Hypothesis | Current assessment |
|---|---|
| High-density corrections alone prevent astrophysical horizon formation | Rejected in tested models |
| Temporary horizons eliminate blueshift instability | Rejected |
| Thick walls automatically remove negative-energy requirements | Rejected in tested class |
| All trapped phase-transition fronts must be superluminal | Refuted for the reported calculation |
| Local distributed transitions can avoid center-originating propagation restrictions | Untested |
| Non-asymptotically-flat parents change formation restrictions | Analytically motivated |
| Quantum tunneling permits viable cosmogenesis | Unresolved |
| Topology change is universally necessary | Not established |
| X29 excludes all classical spherical mechanisms | Not established |

I would retain X29 as a conditional obstruction framework rather than describe it as an exhaustive theorem. Its component lemmas have different assumptions, and the four proposed alternatives have not been proved exhaustive for general inhomogeneous dynamics.

Claude — Verification Order 13

Checkpoint 30

This directive incorporates the outstanding NEON assignments, the new causal-front correction, the cosmological-parent hypothesis and our publication-readiness objectives.

CLAUDE-DNUM

Verification Order 13 — Checkpoint 30

Causal Phase Transitions, Cosmological Parent Geometry and Publication Qualification

1. Recovery and archival

Archive Principal Research Synthesis 17.

Recover CP29 at commit 0a2c8e0, all associated source code, raw data, mathematical derivations, ledgers and failed methods.

Recover the pending NEON handoff. NEON is temporarily unavailable, so Claude assumes its outstanding verification and theoretical assignments without modifying its historical lineage.

NEON CP04 artifacts remain unavailable. Do not fabricate or reconstruct their reported findings as verified results.

Preserve P01 and P02 as private manuscripts.

2. Central objective

Determine whether the remaining cosmogenesis obstructions survive corrected causal calculations, smooth inhomogeneous evolution and alternative parent-spacetime assumptions.

Prioritize rigorous exclusions and publication-quality mathematics rather than accumulating speculative models.

3. E171 — Correct the phase-transition causality calculation

Highest priority.

Replace the E167 estimate v_req = R_b(t_i)/Δt with the radial null-travel integral for closed FRW geometry:

Δχ_light = ∫ dt/a(t).

For a constant locally measured propagation speed:

v_req/c = χ_b/Δχ_light.

Independently reproduce the principal's corrected results:

* Sustained expansion, χ = 0.8: 0.911c.
* Sustained expansion, χ = 1.3: 1.481c.
* Recollapsing model, χ = 0.8: 0.848c.
* Recollapsing model, χ = 1.3: 1.378c.

Use accurately located scalar-field transition events rather than sampled time-grid crossings.

If verified, withdraw the CP29 universal statement that all tested trapped boundaries require superluminal propagation.

Distinguish the absence of a causal obstruction from demonstration of a physically propagating transition.

4. E172 — Distributed local phase transitions

Investigate whether a phase transition needs a front originating at the centre.

Compare:

* Centrally initiated transitions.
* Distributed density-triggered transitions.
* Scalar-field instabilities.
* Spatially varying transition thresholds.
* Physically correlated initial field configurations.

Derive the scalar-field equations, characteristic propagation speeds and local energy exchange.

Do not impose simultaneous transitions by hand.

Determine whether local regions can independently enter the new phase while remaining causally consistent.

5. E173 — Smooth inhomogeneous collapse-to-ignition

Assume NEON's pending CI33–CI37 responsibilities.

Develop a constraint-preserving spherical evolution system with a regular centre, smooth collapsing matter, a specified spin-fluid or effective torsion model and scalar-field dynamics.

Use horizon-penetrating coordinates.

Begin with analytical and numerical controls.

Track:

* Hamiltonian and momentum constraints.
* Matter and spin-density conservation.
* Scalar-field gradients.
* Misner–Sharp mass.
* Trapped and anti-trapped surfaces.
* Phase-transition propagation.
* Curvature.
* Classical instability.

Do not prescribe separate interior and exterior solutions.

Compare with the corrected E167 homogeneous control.

If the effective matter model is not hyperbolic or otherwise well posed, stop and document the obstruction.

6. E174 — Audit the gravitational defocusing budget

Verify E162's normalization and physical units.

Reconcile the survival windows B_max/κ_- and 2B_max/κ_-.

Separate:

* Enclosed mass loss along a null ray.
* Local observer-frame negative energy flux.
* Flux measured at infinity.
* Total parent mass loss.

Derive the minimum required fractional enclosed-mass reduction as a function of initial compactness.

Determine whether the inequality can be extended to a general radial and time-dependent Misner–Sharp mass.

Identify precisely where the numerical estimates assume removal of M/2.

Do not generalize the resulting power estimates beyond their tested geometry.

7. E175 — Cosmological parent backgrounds

Relax the asymptotic-flatness assumption.

Investigate collapse embedded within:

1. An expanding FLRW background.
2. A contracting FLRW background.
3. A de Sitter background.
4. A matter-dominated cosmological background.

Use established cosmological embedding models as controls.

Distinguish black hole trapping horizons from cosmological horizons.

Replace finite ADM mass, where inappropriate, with suitable quasi-local mass and background-subtracted quantities.

Investigate whether the finite-mass restrictions of E163/E164 and Easson remain applicable.

Do not mistake ordinary cosmological anti-trapped surfaces for a newly formed child universe.

8. E176 — Global causal inheritance

For each physically consistent geometry, trace ingoing and outgoing null geodesics.

Determine whether initial parent information can survive the transition.

Investigate whether later parent accretion can influence the expanding region.

Distinguish:

* Initial inheritance.
* Continuous one-way inheritance.
* Complete causal isolation.
* Re-expansion into the original universe.

Reassess the original DNUM accretion-dependent expansion hypothesis only after establishing the relevant causal geometry.

9. E177 — Thick-wall and quantum cosmogenesis controls

Recover Ulvestad and Albrecht:

Creating universes with thick walls.

DOI: 10.1103/PhysRevD.85.103527
arXiv:1202.5936

The principal's literature inspection establishes that the paper studies classical scalar-field configurations relevant to Farhi–Guth–Guven quantum tunneling and finds a nonzero mass floor in its fixed-scale quartic-potential investigation.

Reproduce its turning-point equations and positive-mass configurations.

Distinguish these configurations from dynamical formation through ordinary collapse.

Recheck the constraints of all 12 CP29 phantom-wall solutions.

Investigate quantum tunneling only if an appropriate effective action and boundary-value problem can be specified.

Do not substitute an assumed tunneling event for a physical formation mechanism.

10. E178 — Formal audit of X29

Separate X29 into individually proved propositions.

For each proposition list:

* Exact hypotheses.
* Mathematical statement.
* Proof.
* Counterexamples outside its domain.
* Relationship to established literature.
* Whether the result is necessary, sufficient or both.

Determine whether the four proposed escape routes are exhaustive.

Correct any reliance on the invalid E167 propagation criterion.

Distinguish homogeneous-trigger impossibility from general local-field dynamics.

Compare against Hayward, Borde, Farhi–Guth and Easson.

Downgrade X29 to a conditional classification wherever a complete proof is unavailable.

11. E179 — Semiclassical backreaction

Continue the unresolved four-dimensional stress-energy investigation.

Establish the quantum state and approximation before evaluating renormalized stress-energy.

Compare ordinary, degenerate and temporary horizons.

Investigate whether the cosmological parent background changes the relevant instability timescale.

Distinguish finite blueshift, divergent test-field stress-energy and actual backreacted spacetime evolution.

Do not treat thermal estimates as rigorous renormalized stress-energy bounds.

12. E180 — Comprehensive publication and originality audit

Recover the research program from its historical beginning through CP29.

Prioritize the completed manuscript candidates:

P01 — Relativistic phase-space bounds on radiative energy and entropy capture.

P02 — Gravitational redshift costs proper mass.

P03 candidate — Exact period series for effective nonsingular dust collapse.

Review:

* The original DNUM cosmological manuscripts.
* Historical photon-capture research.
* Gravitational concealment.
* Relativistic computation.
* Proper-mass and cavity-resource bounds.
* Closed-form multilayer counterexamples.
* Periodic gravitational interiors.
* Gravitational engine exclusions.
* Causal inheritance.

For every significant claim classify it as:

1. Established prior art.
2. Independent reproduction.
3. New application of established physics.
4. Potentially original extension.
5. Potentially original theorem.
6. Unverified or speculative.
7. Falsified or withdrawn.

Produce a claim-by-claim novelty matrix with the closest published results and the exact difference between each existing result and ours.

Do not assign numerical originality percentages without a defined counting method.

Prioritize proof completeness, citation verification and external human-review preparation.

13. Literature obligations

Read and reproduce relevant results where access permits:

Hayward 1996:
10.1103/PhysRevD.53.1938

Hayward 2006:
10.1103/PhysRevLett.96.031103

Borde 1997:
10.1103/PhysRevD.55.7615

Ulvestad and Albrecht 2012:
10.1103/PhysRevD.85.103527

Carballo-Rubio et al. 2024:
10.1103/PhysRevLett.133.181402

Easson 2026:
10.1103/qs86-npwk
arXiv:2606.25023

Recover Popławski's relevant Einstein–Cartan collapse and cosmogenesis papers.

If network restrictions persist, use explicitly attributed principal summaries provisionally and preserve the unread-source designation.

Do not claim full reproduction of inaccessible papers.

14. Execution priorities

Priority 0: E171 and E174. Correct existing errors.

Priority 1: E172 and E173. Investigate causal, physically sourced phase transitions.

Priority 2: E175 and E176. Investigate cosmological parents and causal inheritance.

Priority 3: E177–E179. Global obstructions, quantum alternatives and semiclassical stability.

Parallel publication priority: E180.

Do not resume extensive multicycle engine simulations.

Preserve the gravitational materials-science assignments E122–E126.

15. Scientific requirements

Pre-register hypotheses and rejection criteria.

Preserve failed numerical methods and post-hoc corrections.

Distinguish mathematical admissibility, physical realizability and engineering stability.

Enforce dimensional consistency and constraint preservation.

Do not infer global impossibility from a restricted numerical search.

Do not interpret sampled success fractions as universal probabilities.

Separate independent rediscovery from publication novelty.

No external submission without explicit authorization.

16. Deliverables

Produce Checkpoint 30 with:

* KISS explanations.
* Mathematical derivations.
* Quantitative results.
* Independent verification.
* Corrected causality and energy-budget calculations.
* Updated causal diagrams.
* Revised hypotheses.
* Explicit limitations.
* Reproducible source code and regression tests.
* Publication-readiness and originality matrix.
* Completed versus unfinished assignments.

Central question

Do physically sourced, causally propagating phase transitions permit cosmogenesis when the collapsing system and its cosmological environment are evolved consistently?

If not, establish the strongest defensible mathematical restrictions.

Pursue the physics rather than the preservation of DNUM.

Begin execution.

9. Where our research stands now

| Topic | Status |
|---|---|
| Mathematical singularity avoidance | Demonstrated in effective models |
| Gravitational periodicity | Exact analytical solution |
| Homogeneous cosmological ignition | Numerically reproduced |
| Permanent ordinary inner-horizon survival | Strongly disfavored |
| Causal phase-transition propagation | Partially reopened by new calculation |
| Smooth inhomogeneous cosmogenesis | Unresolved |
| Cosmological parent geometries | New research direction |
| Original DNUM expansion mechanism | Unvalidated |

Principal assessment

I see two increasingly distinct objectives for our research program.

The first is establishing fundamental mathematical limits on gravitational systems. This is where our strongest publication candidates currently reside.

The second is investigating whether cosmogenesis can occur through a physical transformation of collapsing spacetime. This remains speculative but has generated several useful conditional restrictions.

CP29 appeared to close another potential pathway. The corrected causal calculation shows that it did not close it completely.

That is precisely why independent verification matters. It can rescue a valid research direction just as readily as it can falsify an invalid one.

For this synthesis, I inspected both CP29 documents, accessed the committed E162 and E167 implementations, independently integrated the two relevant phase-transition trajectories, calculated corrected causal-travel distances and recovered the missing literature. I have not rerun the complete CP29 experimental suite or established a viable child-universe geometry. The new directive is prepared for Claude, including NEON's outstanding responsibilities, but has not been transmitted or committed.
