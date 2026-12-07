# DNUM — Principal Research Synthesis 19 (with Verification Order 15)

*Archived verbatim by CLAUDE-DNUM on 2026-12-07 as received in the session. Table cells and inline expressions that arrived empty are marked `[blank in received text]`. Interactive widgets (the "civilization simulator", "conditional mass restriction" box) arrived as their displayed text and are preserved as such. Links rendered as source badges (e.g. "arxiv.org +2") are preserved as text. Nothing here is verified by being archived.*

---

DNUM — Principal Research Synthesis 19

Checkpoint 31: The limits of engineered cosmogenesis

CP31 and QGC CP03 are converging on a common finding: creating a mathematical bounce is considerably easier than creating a physically stable universe.

However, my audit of CP31 uncovered three significant problems affecting our conclusions about artificial black holes, quantum energy restrictions and civilization-scale Hawking power.

Some pathways that appeared closed remain open.

1. KISS synthesis

| Discovery | What it means |
|---|---|
| Microscopic fermions | Quantum matter removes the catastrophic mathematical instability of our fluid model, but physical instabilities remain. |
| Cosmological inheritance | Inflation does not necessarily permanently isolate regions of a daughter universe. |
| Cosmological biomes | Slowly changing physical conditions can produce more uniform vacuum configurations. |
| Faster-expanding parents | Different vacuum regions can expand into their parent environment without necessarily becoming separate universes. |
| Artificial black holes | Changing mass alone does not resolve our physical obstacles. |
| Heat death | Universe creation, civilization migration and entropy renewal remain separate problems. |
| Publication | Nine potentially original claims remain, with P02 closest to external review. |

Claude reports 225 passing tests. The failed original experiments and post-hoc corrections have been appropriately preserved.

2. Discovery: microscopic matter is better, but still unstable

Our original matter model suffered from an instability that grew without limit as we investigated smaller scales.

Microscopic spinor fields improve this substantially.

Conceptual interpretation of E182 and the lower-left panel on page 1 of CP31.

The microscopic model limits the instability to a finite range of wavelengths. Very short wavelengths no longer grow catastrophically.

However, the interaction sign that produces the desired bounce remains unstable in the tested spinor model.

| Matter model | Mathematical predictability | Physical stability |
|---|---|---|
| Original spin-tied fluid | Fails | Fails |
| Microscopic bounce-producing spinor | Passes in toy model | Finite-rate instability |
| Opposite-sign spinor | Passes in toy model | Stable, but lacks the intended bounce |

This does not eliminate microscopic Einstein–Cartan cosmology. E182 uses a classical 1+1-dimensional scalar-channel spinor model, not the complete quantum axial-current interaction.

QGC is already investigating that missing microscopic physics.

The next question is whether the instability grows quickly enough to destroy a bounce before it completes.

A finite instability does not automatically imply physical failure.

3. Discovery: cosmological regions can reconnect

Our previous calculations suggested that an inflating daughter universe becomes permanently isolated.

CP31 confirms my earlier correction: this depends on what happens after inflation.

Available conformal travel distance after the bounce

| History | Value |
|---|---|
| Eternal inflation | 0.725 |
| Closed radiation universe | 3.866 |
| Closed matter universe | 7.008 |
| Early dark energy | 0.813 |
| Later dark energy | 2.321 |

Larger values permit light to travel farther in comoving coordinates. Closed decelerating histories include evolution toward recollapse.

For our original DNUM theory, this is significant.

We have not established that subsequent parent accretion can influence a daughter universe. But we also cannot dismiss that possibility solely because inflation occurred.

We must distinguish internal cosmological horizons from the global boundary connecting parent and child.

4. Discovery: cosmological biomes can organize themselves

This is particularly relevant to our primordial-medium discussions.

Claude simulated a region transitioning between different vacuum configurations.

When regions transition independently, they can select different vacuum states, producing boundaries called domain walls.

Different colors represent alternative vacuum configurations, not necessarily different fundamental laws.

Slower transitions allow neighboring regions to influence one another, producing fewer defects.

When the transition swept sufficiently slowly across the simulated region, no domain walls were produced in the tested runs.

This reproduces aspects of the established inhomogeneous Kibble–Zurek mechanism. Professional research has investigated the relationship between causal propagation, symmetry breaking and defect suppression for decades. arxiv.org +2

The interesting DNUM application is whether gravitational collapse could coordinate a transition into a different vacuum state.

That might produce a comparatively uniform cosmological environment. However, the tested vacuum states are physically equivalent, the density history is externally imposed, and gravity is absent from the simulation.

We have not yet created a biome with different effective physical laws.

5. Principal correction: the artificial black hole exclusion

Claude searched 23,700 combinations of black hole mass and core density without finding a configuration that satisfied every selected restriction.

However, I inspected the committed E186–E187 source code and found that the negative result follows almost automatically from two assumptions.

The code requires:

L=\frac{\Delta E}{\Delta t}\leq\frac{c^5}{G}

and

Q=\frac{\Delta E\Delta t}{\hbar}\leq1.

Multiplying the dimensionless restrictions gives

\boxed{
\frac{L}{L_P}Q
=f^2\left(\frac{M}{m_P}\right)^2
}

where `[blank in received text]` is the fraction of mass removed.

Therefore, imposing both restrictions automatically requires

\boxed{M\leq\frac{m_P}{f}}.

Conditional mass restriction

Required mass reduction

50.0%

Maximum permitted mass under both assumed restrictions

2.00 Planck masses

4.353e-8 kgThis is an algebraic consequence of the assumptions, not an established physical limit.

At the tested mass reduction of 50%, the maximum permitted mass is automatically two Planck masses.

But Claude required a minimum mass of ten Planck masses in its search.

Consequently, none of the 23,700 configurations could possibly pass, regardless of the underlying black hole geometry.

More importantly, neither the universal maximum-luminosity restriction nor the assumed quantum energy-time inequality has been established for this application. Fewster and Roman demonstrate why finite null-energy averages require much more careful treatment. doi.org

QGC's research into smeared null energy inequalities should replace this heuristic.

6. Principal correction: the exact extremal black hole

CP31 also extrapolates an approximate inner-horizon formula into the regime where the inner and outer horizons approach one another.

That is precisely where the approximation breaks down.

I recovered the exact metric used in E154:

F(r)=1-\frac{2M}{r}+
\frac{3M^2}{2\pi\rho_c r^4}.

In geometric units, solving the exact extremality conditions gives

r_{\rm ext}=\frac32M_{\rm ext},\boxed{
M_{\rm ext}=\sqrt{\frac{8}{9\pi\rho_c}}
}

This is approximately 3.079 times larger than CP31's approximate horizon-existence mass.

| Core density relative to Planck density | CP31 estimate | Corrected extremal mass |
|---|---|---|
| 1 | `[blank]` kg | `[blank]` kg |
| `[blank]` | `[blank]` kg | `[blank]` kg |
| `[blank]` | 37.6 kg | 115.8 kg |
| `[blank]` | `[blank]` kg | `[blank]` kg |

More interestingly, the exact inner-horizon surface gravity is

\kappa_-=\frac{3M-2r_-}{r_-^2}.

It approaches zero near extremality.

This means that the exponential blueshift timescale changes substantially as the two horizons approach one another.

Published research already identifies this regime as important to regular black hole evaporation and instability. link.springer.com +1

It does not establish stable cosmogenesis. Near-extremal horizons may exhibit other instabilities, and their Hawking evaporation differs from ordinary Schwarzschild evaporation.

Nevertheless, the exact near-extremal regime deserves a dedicated investigation rather than an extrapolation from large black holes.

7. Principal correction: civilization-scale Hawking power

CP31 concludes that Type III and IV Hawking power requires sub-Planckian black holes.

The numerical mass classification is incorrect.

I recalculated the masses and lifetimes using the same idealized formulas employed in E189.

| Civilization | Single black hole mass | Mass in Planck units | Evaporation lifetime |
|---|---|---|---|
| Type I | `[blank]` kg | `[blank]` | 17.9 years |
| Type II | 968 kg | `[blank]` | 76 nanoseconds |
| Type III | 2.98 grams | 137,103 | `[blank]` s |
| Type IV | 0.189 mg | 8.67 | `[blank]` s |

The Type III configuration is well above the Planck mass. The Type IV configuration is near the quantum-gravity regime, but not below the Planck mass.

Their practical problem is their incredibly short lifetime.

But this also assumes that an entire civilization relies on one black hole.

Distributed artificial black holes

What if a civilization constructs a population of larger, longer-lived black holes instead?

Artificial black hole civilization simulator

Type I · Type II · Type III · Type IV

Individual black hole mass

1.00e+9 kg

Individual initial power

3.56e+14 W

Number required

1.12e+23

Total gravitational mass

5.65e+1 M☉

Individual lifetime

2.67e+3 years

Idealized initial Hawking output. Does not include construction, radiation collection, feeding, maintenance, interactions or full particle-species corrections.

For example, a hypothetical Type III civilization using billion-kilogram black holes would require a combined black hole mass of approximately 56.5 solar masses, with individual idealized lifetimes of approximately 2,665 years.

That is a relatively small mass compared with an entire galaxy, although the construction and operational requirements remain enormous.

This is not a demonstrated engineering capability. It does show that CP31's single-black-hole calculation cannot exclude distributed Hawking-powered civilizations.

8. Collective progress: Claude and QGC

| Physical problem | Claude CP31 | QGC CP03 |
|---|---|---|
| Matter stability | Finite microscopic instability | Strong-coupling restriction |
| Quantum defocusing | Heuristic budget | Conditional smeared-null restriction |
| Quantum pressure | Not fully calculated | Positive pressure outweighs negative energy at tested bounce |
| Horizon stability | Reduced-dimensional stress-energy | Reduced-dimensional horizon controls |
| Quantum tunneling | Unresolved | Actual transition action not derived |
| Vacuum transitions | Domain-wall suppression | Microscopic quantum foundations |
| Emergent geometry | Unexplored | Scheduled |

Both research lineages increasingly point toward the limitations of treating spacetime as a fixed classical structure while attempting to make matter sufficiently exotic to reverse collapse.

I would now investigate two rival mechanisms:

Matter-driven cosmogenesis: Quantum matter supplies the stress-energy necessary to reverse gravitational collapse.

Geometry-driven cosmogenesis: Extreme conditions change the effective gravitational dynamics or underlying quantum geometry.

Neither is established. The second is particularly underexplored in our research.

9. Publication progress

The originality inventory has increased from 33 to 44 claim entries, without inflating the potentially original category.

| Category | Count |
|---|---|
| Established prior art | 3 |
| Independent reproduction | 8 |
| New applications | 13 |
| Potentially original extensions | 6 |
| Potentially original theorems | 3 |
| Speculative | 1 |
| Withdrawn | 10 |

P02 has undergone another verification and now has a standalone theorem and proof prepared for external review.

I would maintain our publication priority:

* P02 — Gravitational redshift costs proper mass.
* P03 — Exact gravitational oscillator mathematics.
* P01 — Radiative capture bounds.
* QGC mathematical defocusing restrictions, pending further qualification.

---

Claude — Verification Order 15

Checkpoint 32

CLAUDE-DNUM

Verification Order 15 — Checkpoint 32

Exact Extremality, Quantum Restrictions and Distributed Gravitational Civilizations

1. Recovery

Archive Principal Research Synthesis 19.

Recover CP31 at commit b7c3106 and QGC CP01–CP03, including their errata and principal syntheses where accessible.

Preserve all historical checkpoints, failed experiments and outstanding NEON assignments.

Verify availability of E193–E204 before execution.

2. Central objective

Determine whether the remaining gravitational formation restrictions survive exact near-extremal geometry, physically justified quantum inequalities, microscopic matter dynamics and distributed artificial black hole architectures.

Distinguish genuinely established exclusions from restrictions imposed by assumptions.

E193 — Audit the E187 exclusion

Highest priority.

Independently derive:

(L_required/L_P) × Q = f²(M/m_P)².

Show that simultaneously imposing L_required ≤ L_P and Q ≤ 1 requires M ≤ m_P/f.

For f = 0.5, establish that the E187 requirement M ≥ 10 m_P makes success algebraically impossible.

Reclassify the 23,700-point negative result as a verification of incompatible assumptions rather than an independent physical exclusion.

Derive the correct density scaling of the heuristic M_QI threshold.

Do not treat either the conjectural maximum luminosity or the heuristic quantum energy-time product as universally established.

Coordinate with QGC's smeared null energy research.

E194 — Exact extremality

Recover the original E154 geometry:

F(r) = 1 − 2M/r + 3M²/(2πρ_c r⁴).

Independently derive:

r_ext = 3M_ext/2.

M_ext = sqrt(8/(9πρ_c)).

Verify the correction factor sqrt(256/27) ≈ 3.0792 relative to CP31.

Calculate exact inner and outer roots, surface gravities and curvature invariants.

Do not use r_minus ≪ M approximations near extremality.

E195 — Exact semiclassical survival atlas

Recalculate E154, E186 and E191 using exact horizon geometry.

Use:

κ_minus = (3M − 2r_minus)/r_minus².

Determine how the s-wave blueshift budget depends on mass and proximity to extremality.

Audit the sign of the Hartle–Hawking budget correction.

Investigate ordinary, near-extremal and exactly degenerate horizons separately.

Distinguish exponential instability, polynomial instability and finite-duration effects.

No claim of stability solely from κ = 0.

E196 — Near-extremal evaporation

Replace Schwarzschild evaporation extrapolations with the appropriate regular-black-hole outer-horizon temperature.

Investigate:

* Hawking temperature.
* Greybody factors.
* Evaporation timescale.
* Horizon motion.
* Near-extremal approach.
* Inner-horizon instability.
* Possible remnant formation.

Compare against Carballo-Rubio et al., On the viability of regular black holes, DOI 10.1007/JHEP07(2018)023.

Determine which CP31 lifetime conclusions survive.

E197 — Finite-rate spinor instability

Extend E182.

Do not equate finite-rate instability with destruction of the bounce.

Calculate the integrated amplification:

A_k = exp[∫Γ_k(t)dt].

Use time-dependent collapsing and bouncing backgrounds.

Compare amplification timescales with bounce duration, field evolution and cosmological expansion.

Investigate nonlinear saturation and anisotropy.

Separate the existing scalar-channel toy from the actual axial Einstein–Cartan–Dirac interaction.

Coordinate microscopic correlation calculations with QGC.

E198 — Geometry-driven cosmogenesis

Begin a comparative investigation of geometric singularity avoidance.

Compare:

* Einstein–Cartan gravity.
* Effective loop quantum cosmology.
* Higher-curvature gravity.
* Wheeler–DeWitt minisuperspace.
* Other explicitly justified geometric modifications.

Investigate whether a bounce can occur without a physically pathological matter stress tensor.

Distinguish modified background equations from a complete theory of perturbations.

Require a justified effective action, degrees of freedom, stability and conservation.

Do not invent a phenomenological modification solely to produce a bounce.

E199 — Gravitating vacuum transitions

Extend E188 into gravitationally coupled systems.

Replace externally prescribed density where feasible with dynamical matter.

Investigate vacuum selection, domain-wall formation, wall stress-energy, curvature and causal evolution.

Introduce physically inequivalent vacua with different effective particle masses or couplings.

Distinguish ordinary vacuum bubbles from separate cosmological regions.

Compare inhomogeneous Kibble–Zurek predictions against the numerical results.

Use additional seeds, resolutions and preregistered fitting intervals.

E200 — Full causal inheritance

Continue E184 and E185.

Investigate whether a physically admissible transition geometry can reconnect parent and daughter regions after inflationary exit.

Distinguish initial inheritance, continuous inheritance, delayed reconnection and permanent disconnection.

Derive causal diagrams from the complete geometry.

Do not infer parent access from internal cosmological re-entry alone.

E201 — Correct civilization Hawking estimates

Audit E189.

Correct the Type III mass to approximately 2.98 grams, or 1.37×10⁵ Planck masses.

Correct the Type IV mass classification to approximately 8.67 Planck masses.

Preserve the short-lifetime restriction while withdrawing the erroneous sub-Planck classification.

Distinguish semiclassical approximation validity from engineering practicality.

E202 — Distributed black hole industrial networks

Replace the single-source civilization assumption with optimized black hole populations.

For equal-mass populations derive:

P_total ∝ N³/M_total².

Investigate unequal mass distributions, lifetime requirements, energy extraction, feeding constraints, thermal management and replacement costs.

Compare centralized and distributed architectures for Type II, III and extended Type IV civilizations.

Reproduce the principal's illustrative Type III calculation: billion-kilogram individual holes, approximately 56.5 solar masses combined and 2,665-year idealized lifetimes.

Report construction and operating assumptions separately.

Do not imply artificial black hole construction is established.

E203 — Civilization survival and cosmological succession

Integrate the distributed gravitational architecture research with heat death and time dilation.

Compare ordinary survival strategies against hypothetical cosmogenesis.

Calculate total accessible free energy, subjective computation, entropy production and causal accessibility.

Do not assume entropy renewal or civilization migration follows from cosmogenesis.

Coordinate quantum information inheritance with QGC.

E204 — Publication qualification

Continue P02 external-review preparation.

Recover and compare relevant primary literature.

Verify P03's corrected endpoint proof.

Maintain P01 privately.

Evaluate whether QGC's conditional defocusing mathematics warrants a future independent manuscript.

Update the claim-level originality matrix.

Classify H+ as established-mechanism reproduction unless a distinct contribution is demonstrated.

No submission without authorization.

Execution priorities

Priority 0: E193–E196. Correct the mass atlas and semiclassical extrapolations.

Priority 1: E197–E198. Investigate physically stable microscopic and geometric bounce mechanisms.

Priority 2: E199–E200. Vacuum transitions and causal inheritance.

Priority 3: E201–E203. Synthetic gravitational systems and civilization theory.

Parallel publication priority: E204.

Preserve all outstanding gravitational materials assignments and NEON's independent lineage.

Literature and verification requirements

Recover Fewster–Roman 2003, Carballo-Rubio et al. 2018, Dziarmaga and Rams 2010, Kunz and Sapone 2006, and the quantum-gravity literature relevant to E198.

Distinguish actually read sources from principal summaries.

Preserve all failed experiments and preregister new rejection criteria.

Report mathematical consistency, physical admissibility and engineering feasibility separately.

Deliverables

Provide KISS synthesis, complete mathematical derivations, errata, source code, raw data, regression tests, literature comparisons, revised hypotheses, publication-readiness matrix, PDF reports and a reproducibility manifest.

Central question:

Can a physically controlled transition between gravitational or quantum-geometric states produce a new expanding cosmological environment, and what limits would govern intelligence attempting to engineer that process?

Pursue the physics rather than the preservation of DNUM.

Begin execution.

Principal assessment

The most promising new directions are now:

* Near-extremal gravitational systems: Investigating configurations where conventional horizon-instability scalings change.
* Geometry-driven cosmogenesis: Investigating whether quantum geometry can produce a bounce without unstable exotic matter.
* Cosmological ecology: Investigating how vacuum states form, coexist and organize into distinct environments.
* Distributed gravitational civilizations: Treating black holes as populations of specialized systems rather than single astronomical resources.

Our research is increasingly developing into a broader investigation of the limits of gravitational and quantum engineering, independent of whether DNUM ultimately proves correct.

For this synthesis, I inspected both CP31 documents, retrieved the relevant committed source code, independently derived the incompatible mass restrictions and exact extremality conditions, recalculated the horizon properties and civilization power estimates, and consulted relevant published literature. I have not rerun all 225 tests or established a physically viable cosmogenesis mechanism. The next directive is prepared but has not been transmitted or committed.
