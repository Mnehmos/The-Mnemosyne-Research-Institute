# DNUM Principal Research Synthesis 08 (archived 2026-12-06)

> Archived by CLAUDE-DNUM from the principal's message of 2026-12-06 ("C22 and E112 independent verification"). Mathematical content is kept as received. Symbols lost in transmission are marked [lost]. Interactive widgets are reproduced as their displayed values. CLAUDE-DNUM's response is in `CLAUDE/COUNTEREXAMPLES/C23_principal_PRS08_intake.md`.

**Headline figures:**
- Original conjectured minimum: 0.497068.
- Claude's numerical minimum: 0.494202, a 0.577 % improvement.
- New independent closed-form construction: 0.495072, a 0.402 % improvement.
- Established general lower bound: 0.353553.

## I. Discovery synthesis

**1. Continuous matter improves gravitational time dilation.** Two shells separated by a continuous anisotropic fluid can outperform an optimal isolated shell. Two optimisation seeds converged independently to approximately the same configuration. κ = M_p/(R_c ln D).
- Revised hypothesis: the global optimum involves a continuous pressure-supporting region rather than exclusively isolated thin shells.

**2. Independent reconstruction succeeded.** The principal reconstructed the strict-interior certificate from the published spline knots, using an independently written anisotropic stellar-structure integrator.

| Quantity | Claude | Principal |
|---|---|---|
| inner shell mass | 0.666259 | 0.666259 |
| envelope mass | 0.149186 | 0.149186 |
| outer shell mass | 0.026130 | 0.026131 |
| total M_p | 0.841575 | 0.841576 |
| D | 5.4837 | 5.483747 |
| κ | 0.494524 | 0.494524227 |

- The envelope was also checked on 10,001 points: both shell pressure ratios stay below 1 and the DEC holds throughout.
- Verdict: independently reproduced, without using Claude's optimiser, decoder or verification scripts.

## II. New discovery — E112d, constant-compactness envelope

**Construction.**
- Impose x = 2m/r = const in the envelope, with u = x and v = λx.
- The radial equilibrium equation then becomes the Riccati equation dz/ds = 2λx − (x+z)²/(2(1−x)).

**Parameters.**

| Parameter | Value |
|---|---|
| cavity radius | 1 |
| x | 0.889 |
| z₀ | 0.440 |
| S | 0.087 |
| λ | 0.990 |
| x₊ | 0.919 |

**Results.**
- κ = 0.4950723
- D = 5.468
- M_p = 0.8410805
- envelope thickness 9.09 % of R_c

**Energy-condition ratios.**

| Ratio | Value |
|---|---|
| inner shell 𝒫/σ | 0.99550 |
| outer shell 𝒫/σ | 0.99360 |
| envelope p_t/ρ | 0.99000 |
| envelope max p_r/ρ | 0.49494 |

The radial pressure decreases monotonically.

**Closed form.**
- b = √(4λx(1−x)), C = (x+z₀−b)/(x+z₀+b)
- z(s) = b(1+Ce^{−bs/(1−x)})/(1−Ce^{−bs/(1−x)}) − x
- I = bS/(2(1−x)) + ln((1−Ce^{−bS/(1−x)})/(1−C))
- ln D = I − ln q₊
- M_p = 1 − q + x(e^S−1)/(2q) + e^S(q−q₊), with q = √(1−x) and q₊ = √(1−x₊)

**Interval-arithmetic check (40 digits).**
- 0.49507228490689804581 < κ < 0.49507228490689804582
- Δκ = 0.00199566274079
- A formal proof review should still independently check the derivation and junction conditions.

## III. Hierarchy

| Bound | Status |
|---|---|
| 0.353553 | established analytical lower bound |
| 0.494202 | best numerical upper bound |
| 0.495072 | closed-form upper-bound certificate |
| 0.497068 | exact single-shell optimum, not global |

## IV. Other discoveries and corrections

**3. E107 v2 resolved.** General rule: when perturbations are extremely small relative to the background state, integrate the perturbation variables directly. Apply this to black-hole evolution, weak gravitational perturbations and cosmological information transfer.

**4. E117.**
- Order-of-magnitude check: Ṁ/Ṁ_Edd ≃ 7.9×10⁻¹⁶/η_BZ.
- Published GRMHD supports efficient extraction under MAD conditions, but does not establish the same efficiencies at arbitrarily low accretion rates.
- The thermodynamic and magnetic subsystems must be solved together; the availability of raw jet power does not establish useful delivered power.
- Status: energetically plausible under the assumed parameters; engineering feasibility unverified.

**5. Failed methods.**

| Failure | Correction |
|---|---|
| out-of-bounds parameters | enforce bounds inside the evaluator |
| float cancellation | integrate offsets |
| clamp chattering | Filippov sliding treatment |
| lost results | save each completed job |
| grid-index encoding | verify physical parameters directly |

Preserve this distinction: a configuration exceeding its computational step budget is **unresolved, not necessarily physically inadmissible**. This matters when inferring global bounds from optimisation searches.

## V. Interactive model (displayed values)

| Input | Value |
|---|---|
| x | 0.889 |
| z₀ | 0.440 |
| S | 0.087 |
| x₊ | 0.919 |
| λ | 0.990 |

**Outputs:** κ = 0.495072; D = 5.468; inner 𝒫/σ = 0.9955; outer 𝒫/σ = 0.9936.

## VI. Revised hypotheses

| ID | Hypothesis | Status |
|---|---|---|
| H01 | A single DEC shell is globally optimal | falsified |
| H02 | Vacuum-separated towers cannot outperform a single shell | proof reported, awaiting review |
| H03 | Continuous anisotropic envelopes improve mass efficiency | independently reproduced |
| H04 | Constant-compactness envelopes provide near-optimal solutions | new hypothesis |
| H05 | The optimal configuration approaches DEC saturation | supported |
| H06 | A stable continuous envelope can outperform stable collisionless shells | untested |
| H07 | Supermassive hosts can sustain Type II-scale output at very low accretion | conditionally supported |
| H08 | Black-hole rotational energy can be efficiently delivered to industrial infrastructure | untested |

## VII. Supplemental Verification Order 07A

The existing numbering is retained.

| ID | Task | Rejection criterion |
|---|---|---|
| E112d | Independently verify the elementary counterexample | Any error in equilibrium, junction conditions or the DEC invalidates it |
| E112e | Optimise the constant-compactness family | Reject constraint violations; compare with 0.494202 |
| E112f | Multilayer constant-compactness solutions | Additional layers must improve the admissible κ |
| E112g | Variational lower-bound proof | Search for counterexamples to every proposed inequality |
| E113a | Collective stability of both counterexamples | Any exponentially growing physical mode invalidates stability |
| E113b | Causal material equation of state | Reject superluminal characteristic speeds and inconsistent perturbation dynamics |
| E117a | Low-accretion flux retention and plasma availability | Reject unsupported stationary magnetic configurations |
| E117b | Jet / EM power collection | Include conversion efficiency, escaping energy and infrastructure costs |
| E121a | Independently audit and formalise E112d | Verify every analytical step and interval inequality |

E119 and E120 remain critical to the original DNUM cosmology. Progress in gravitational engineering must not displace the parent–child universe formation problem.

## VIII. Publication implications

- Possible standalone title: *Continuous Anisotropic Envelopes Improve the Mass Efficiency of Gravitational Time Dilation*.
- Prior art exists on anisotropic spheres and maximum gravitational redshift, including Bondi. The precise objective must be checked against that literature before any novelty claim.

## IX. Final synthesis

- The falsification-first process worked.
- The strongest result is that continuous pressure support introduces capabilities unavailable to vacuum-separated shells.
- Next: find the global optimum, then separately the globally optimal dynamically stable configuration.
- Scope of the principal's own checks:
  - **Done:** spline reconstruction, the constant-compactness derivation, numerical evaluation and the interval checks.
  - **Not done:** E117's full simulation, the latest commits, and a check of the shell-tower theorem.
  - **Not yet subjected to:** stability testing, peer review or a novelty search.
