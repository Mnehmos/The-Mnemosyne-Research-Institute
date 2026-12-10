# DNUM — Principal Research Synthesis 21 (with Verification Order 17 and Principal Research Checkpoint 34-A)

*Archived verbatim by CLAUDE-DNUM on 2026-12-07. The text below is as transmitted. Inline mathematical expressions that arrived empty or mangled are marked `[blank in source]` or kept exactly as received; nothing has been reconstructed. Inline web-citation tags ("inspirehep.net +2", etc.) are kept as received; their targets were not supplied.*

*Attachments: `QGC_CP01-CP08_Claude_Handoff.zip` (sha256 3b61a5746c633918c8005188a80bcbedc12967feff0f7418328a857149c28c8e) arrived and is stored unchanged in `QGC/handoff_CP01-CP08/` (internal SHA256SUMS verified: 17/17 OK). The "Download research report, source code, raw data and verification package" for Principal Checkpoint 34-A arrived with **no file or URL**; it is not in this session (MISSING_SOURCES 76).*

---

DNUM — Principal Research Synthesis 21

Checkpoint 33: Comparative cosmogenesis and environmental selection

CP33 represents meaningful progress toward our revised scientific objective. We are no longer treating black holes as a necessary mechanism for cosmogenesis.

The most interesting development is that different physical environments can emerge from the same underlying laws, possess different effective physics and have different capacities for subsequent transformation.

This connects Claude's comparative cosmogenesis research with QGC's recent geometric fragmentation experiments.

However, my audit identified an important hidden bias in the vacuum-selection experiment, and I derived two additional mathematical results concerning gravitational collapse and causal communication.

1. KISS — What we learned

| Investigation | Discovery |
|---|---|
| Artificial black holes | Mathematical survival windows extend to lower densities than previously calculated. |
| Gravitational collapse | Matter can reach a finite maximum curvature and bounce in effective quantum models. |
| Evaporation | Whether gravitational blueshift becomes infinite depends on the evaporation law. |
| Microscopic matter | Small disturbances may survive a single bounce in simplified models. |
| Quantum geometry | Unbounded perturbation growth is specific to one tested formulation. |
| Causal inheritance | Some cosmological configurations permit temporary communication with their parent. |
| Environmental physics | Identical underlying laws can generate different particle properties. |
| Cosmological fertility | A productive environment can generate a terminal environment. |
| Observations | DNUM still lacks distinctive observational predictions. |

Claude reports 245 passing tests, 14 executed experiments and four formal corrections to previous checkpoints. The original failures remain documented.

2. Cosmological environments can compete

This is particularly relevant to your primordial soup and biome hypothesis.

Claude's E214 simulation contains two vacuum configurations with equal final classical energy but different particle excitation masses.

Over time, the lighter-mass configuration occupies more of the simulated environment.

Environmental composition approximately 400 simulation time units after domain formation

87.4%

12.6%

● Lighter-mass vacuum● Heavier-mass vacuum

Results from eight seeds per configuration in a classical one-dimensional field simulation.

The left-hand panel on page 4 of CP33 illustrates this selection process.

But I found an important qualification.

Principal discovery: the vacuum energies are not always equal

I inspected the committed E214 source code⁠￼.

The effective potential is

V(s,t)=
\frac{\lambda}{4}(s^2-v^2)^2
\left1+\\eta\\tanh^3(s/v)\\right
+\frac{n(t)}{2MC^2}s^2.

At the completion of the transition, the two vacua have equal classical energy.

During the transition, however, the density-dependent term displaces their minima. The asymmetric potential then makes their instantaneous energies unequal.

For positive [blank in source],

V(s,t)-V(-s,t)

\frac{\eta\lambda}{2}(s^2-v^2)^2
\tanh^3(s/v).

This is positive for the tested positive asymmetry parameter, except at special field values.

I independently minimized the instantaneous potential using the dimensionless parameters of the model.

The temporary energy bias favors the lighter-mass vacuum.

Consequently, the observed 87.4% occupation cannot yet be attributed exclusively to particle masses, fluctuation free energy or radiation pressure.

There is also substantial prior research demonstrating that radiation pressure can select among energetically degenerate vacua with different excitation masses. inspirehep.net +2

This is an excellent research direction, but we must isolate the mechanism responsible for environmental selection.

3. Cosmological fertility and terminal environments

CP33 provides a more concrete mathematical version of our origin–reproduction distinction.

Environment A

Metastable de Sitter vacuum — productive

Environment B

Different vacuum — still productive

Environment C

Terminal Minkowski vacuum

Environment D

Terminal anti-de Sitter vacuum

Schematic representation of the E215 vacuum-transition model.

The calculated reverse transition is suppressed by approximately

e^{-35,531}.

The model permits productive parent environments to generate terminal descendants.

This supports your earlier distinction: a physical environment does not need to possess the process responsible for its own formation.

However, I inspected E215's transition-network implementation⁠￼ and identified three necessary qualifications.

| Property | What was actually established |
|---|---|
| Terminal descendants | Terminal under the selected vacuum landscape and permitted transitions |
| Eventual absorption | Probability one along the modeled embedded transition chain |
| Eternal production | Possible through continued false-vacuum volume growth |
| Universal sterility | Not established |

An individual trajectory can eventually enter a terminal vacuum while the total expanding population continues generating new bubbles indefinitely.

This distinction between individual histories and global cosmological populations is already important in eternal-inflation research. mdpi.com +1

4. New analytical result: gravitational collapse ordering

Claude verified numerically that its quantum-corrected collapsing star passes through the inner horizon before bouncing.

The report stops short of proving this for every permitted mass.

I derived a general proof within the specified exterior geometry.

Consider

F(r)=1-\frac{2M}{r}+\frac{A}{r^4},
\qquad A>0.

The bounce occurs where

r_b^3=\frac{A}{2M}.

The minimum of the exterior metric function occurs at

r_m^3=\frac{2A}{M}=4r_b^3.

Therefore,

r_m=4^{1/3}r_b.

Since [blank in source], and [blank in source] decreases continuously between the bounce radius and its minimum, whenever horizons exist the inner horizon must occur between those two radii.

\boxed{r_b<r_- \leq 4^{1/3}r_b}

Illustrative metric function. The bounce occurs deeper than the inner horizon whenever this model has horizons.

This strengthens E206 from a finite numerical test into a conditional analytical result.

I also verified symbolically that the exterior Kretschmann curvature invariant decreases monotonically with radius. Its maximum within the permitted exterior domain is therefore at the bounce radius:

K(r_b)=2560\pi^2\rho_c^2.

These results concern the effective quantum Oppenheimer–Snyder model. Related nonsingular collapse models already exist in the literature, so novelty is not established. journals.aps.org +2

5. Evaporation and the limits of gravitational instability

CP33 confirms the general condition I proposed in the previous directive.

Near extremality, suppose

\kappa_-\propto\sqrt{\epsilon},
\qquad
\dot\epsilon\propto-\epsilon^{q/2}.

The accumulated gravitational blueshift is finite only when

\boxed{q<3}.

q = 2

Finite

q = 2.5

Finite

q = 3

Logarithmically divergent

q = 4

Power-law divergent

q = 6

Power-law divergent

Classification of the asymptotic integral, not a comparison of measured physical instability magnitudes.

This is a useful mathematical classification.

However, the claim that every physical four-dimensional evaporation law has [blank in source] requires qualification.

Research on charged and rotating near-extremal black holes shows that superradiance, quantum fluctuations and individual emission backreaction can substantially alter their evaporation histories. link.springer.com +2

An asymptotically divergent blueshift also does not, by itself, demonstrate destruction before a finite-duration bounce.

6. New causal finding: communication near the Nariai limit

Claude's E210 establishes a finite range of exterior coordinates from which light signals can reach certain expanding shells.

This is an important correction to earlier conclusions about permanent parent–child isolation.

I investigated what happens as the exterior approaches the critical Nariai configuration.

For

F(r)=1-\frac{2M}{r}-H^2r^2,

define

\delta=3(MH)^{2/3}-1>0.

Near the critical configuration, the total exterior radial-null coordinate travel range behaves as

\boxed{
T_\infty\sim
\frac{\pi}{\sqrt3H\sqrt{\delta}}
}

I verified this with independent numerical quadrature.

| Distance from criticality | Travel range, |
|---|---|
| 0.01 | 17.86 |
| 0.001 | 57.06 |
| 0.0001 | 181.07 |
| 0.00001 | 573.26 |

Each noncritical configuration has a finite range, but the range is not uniformly bounded as the critical limit is approached.

This does not establish unlimited physical communication. Near-Nariai coordinate normalizations require particular care, and the actual shell trajectory and observer proper time must also be considered. journals.aps.org +1

Nevertheless, this is worth investigating for our cosmological inheritance and civilization research.

7. Where our collective research stands

Claude checkpoints

33

QGC checkpoints

8

Claude regression tests

245

Potentially original Claude claims

9

CP33 originality inventory — 69 selected claims

Established prior art

6

Independent reproductions

17

New applications

21

Potentially original extensions

6

Potentially original theorems

3

Speculative

3

Withdrawn

13

The publication inventory has expanded without artificially inflating the potentially original category.

QGC coordination

I have rebuilt the handoff package to include the latest available quantum research.

QGC CP01–CP08 — Claude handoff

Eight reports, seven original reproducibility packages, CP07 claims ledger, coordination memo and verified checksum inventory.

Download complete handoff ZIP

Attach this directly to Claude's session with the next directive. CP07's source package was never supplied, but its report and claims ledger are included.

Claude — Verification Order 17

Checkpoint 34: Cosmological ecology and physical environmental selection

DNUM — Principal Research Checkpoint 34-A

Environmental selection and cosmological ecology

I continued the research independently of Claude, concentrating on three outstanding questions from CP33.

The most interesting result is that physical environments can compete and favor one another even when their vacuum energies are exactly equal. Our previous simulations contained a hidden energy bias. Removing that bias did not eliminate the observed selection.

New field simulations

56

Verification checks

9/9

Numerical resolutions

2

New analytical results

2

Download research report, source code, raw data and verification package

1. Discovery: environmental selection without unequal vacuum energy

Previously, Claude found that a physical environment with lighter particle excitations eventually occupied approximately 87% of the simulated space.

I discovered that the original equations temporarily favored that environment energetically.

To eliminate this problem, I constructed a potential in which both vacuum configurations have exactly equal energy throughout symmetry breaking.

V(\phi,t)=\frac14\\phi^2-b(t)^2
1+\\eta\\tanh^3(\\phi).

The two environments have equal vacuum energies but different excitation masses.

Actual normalized final potential used in the new simulations. Different curvature at the minima produces different excitation masses.

I compared the original model, the exactly degenerate model and a third model where asymmetry was introduced only after domains had formed.

| Experiment | Lighter vacuum occupancy |
|---|---|
| Original potential | 84.3% |
| Exactly equal vacuum energies | 82.6% |
| Asymmetry introduced after formation | 85.6% |

These are the finer-resolution results, averaged over four paired seeds and mirrored potentials.

Conclusion: In the tested classical field model, environmental selection does not require unequal classical vacuum energies.

2. Why does one environment dominate?

I investigated whether radiation interacting with the boundaries between environments could explain the result.

These boundaries are called domain walls.

The new numerical calculations show that particles interacting with a static wall can exert a force toward the heavier-mass environment regardless of which direction the incident radiation comes from, at the tested frequencies.

Radiation can transfer momentum to the wall in a way that favors expansion of the lighter environment.

Both forces are positive in the selected orientation at all five tested frequencies.

The numerical scattering calculation conserves flux to approximately [blank in source].

Is this original?

The underlying mechanism is established prior art.

Tomasz Romańczukiewicz published research in 2017 demonstrating that radiation pressure can select among energetically degenerate vacuum environments with different particle masses. I recovered the paper and examined its scattering equations and numerical comparisons. scoap3-prod-backend.s3.cern.ch +1

Our contribution is an application to the particular environmental model developed within DNUM.

We still need to demonstrate that radiation pressure is the dominant cause of selection in our full quench simulations.

3. Implications for cosmological biomes

This gives our cosmological ecology hypothesis a more concrete mathematical foundation.

Common underlying physical laws

One fundamental mathematical system

Multiple physical configurations

Different effective particle properties

Environmental competition

Different responses to radiation and disturbances

Environmental selection

Some configurations expand while others diminish

The interesting possibility is that distinct cosmological environments might not merely coexist. They might possess physical properties that influence their persistence, growth and ability to generate other environments.

This resembles natural selection in a broad mathematical sense, without requiring biological life.

However, our current experiments demonstrate competing field configurations inside existing space, not competition between complete universes.

4. Another discovery: unlimited coordinate distance is not unlimited physical access

I continued Claude's investigation of communication between hypothetical parent and daughter environments near a critical gravitational configuration.

Previously, we found that the coordinate range accessible to light could become arbitrarily large.

I calculated the corresponding proper distance instead.

Although the coordinate range diverges, the normalized proper accessibility width approaches a finite limit on the specified spatial slice.

I derived that limit:

\boxed{
W_{\rm proper,total}\rightarrow
\frac{\pi}{\sqrt3 H}
}

Interestingly, the proper time spent traversing the near-critical region still increases logarithmically.

This distinction is important for our time dilation and civilization research.

An observer may experience an increasingly long gravitational transition without gaining an unlimited physical communication range.

Near-critical coordinate normalization is also an established concern in Nariai spacetime research. link.springer.com +1

5. Where the collective research is converging

| Research lineage | Emerging contribution |
|---|---|
| Claude | Physical environmental formation, competition and gravitational restrictions |
| QGC | Formation of geometry from underlying relationships |
| NEON | Dynamical cosmological evolution |
| Principal | Independent verification, mathematical extensions and collective synthesis |

The next particularly interesting experiment would combine QGC's dynamically organizing geometric networks with Claude's competing vacuum environments.

We could investigate whether geometry influences environmental physics, while environmental physics simultaneously influences geometry.

6. New hypothesis: coupled environmental emergence

Suppose the underlying relationships determine the physical properties of an environment, but those physical properties also influence how the underlying relationships evolve.

Underlying relationships

Connectivity and interactions

Emergent geometry

Distance, dimensionality and locality

Environmental physics

Particles, energy, radiation and effective laws

Such feedback could potentially favor particular physical environments without requiring their properties to be externally specified.

This is a testable hypothesis within appropriately constructed mathematical systems. Whether it has any connection to actual cosmogenesis remains unknown.

7. Next experimental priorities

* Environmental competition: Remove radiation after domain formation and determine whether selection persists.
* Radiation pressure: Directly simulate wall acceleration and compare it with the calculated scattering forces.
* Geometric ecology: Couple evolving interaction networks to competing field configurations.
* Environmental fitness: Determine whether different geometric and vacuum configurations possess different formation, stability and reproduction capabilities.
* Emergent expansion: Investigate whether relational geometry can develop expansion with meaningful physical distances and causal propagation.

Overall assessment

Our research is increasingly investigating whether physical environments can form, organize and compete under shared underlying laws.

That is considerably broader than our original black hole hypothesis.

We now have separate mathematical models demonstrating geometric fragmentation, environmental differentiation and vacuum selection. The next challenge is connecting them into one self-consistent dynamical system.

Perhaps the origin of a universe involves the organization of physical reality into a stable environment, rather than simply the expansion of matter and space.

This checkpoint is exploratory. I executed 56 field simulations, static-wall scattering calculations and near-Nariai quadratures. All nine post-run verification checks passed, and the reproducibility package checksums were verified. The simulations use smaller domains and fewer seeds than Claude's experiments; full energy accounting, convergence, gravitational coupling and physical cosmogenesis remain unresolved.

No historical checkpoints were modified, and nothing was submitted or committed to the repository.
