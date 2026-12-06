# C21 — Audit of DNUM Principal Research Checkpoint 06 (2026-12-06)

Input: `PRINCIPAL/DNUM-Principal-Research-Checkpoint-06.md` (Verification Order 06). Experiments E102–E111 (`CLAUDE/EXPERIMENTS/`, data in `DATA/`). Tests: `TESTS/test_cp21_regressions.py`. Private manuscript: `PREPRINTS/P02/P02_manuscript_v0.2_PRIVATE.md`. Geometrized units unless stated.

## C21-0 Reconstruction of symbols lost in transmission

PR06.1 reads "Because for , the coefficient decreases …" and "The DEC permits for this shell family". These are reconstructed as "because ln D < D − 1 for D > 1" and "the DEC permits D ≤ 5". Both reconstructions are verified (E104 A).

## C21-1 Cavity constant and the conjecture κ_DEC = 4/(5 ln 5) (item 1, E104)

**Verified.**
- dκ_shell/dD = (ln D − D + 1)/(D² ln²D) holds; sympy gives a residual of 0.
- The single-shell minimum is exactly 4/(5 ln 5) = 0.497068.
- The PR06 widget is correct: D = 2.530, κ = 0.6515, 𝒫/σ = 0.3826, 0.429 Jupiter masses for a 1 m cavity.

**Search for counterexamples.**
- Configuration: an inner DEC shell, then an envelope that satisfies the DEC by construction (u = |z| + w with w ≥ 0 and |v| ≤ u, from 6 + 6 spline knots), then an outer DEC shell.
- Method: bounded differential evolution with a bounded Nelder–Mead polish.
- Coverage: four envelope families (free, tension, pressure, stiff-marginal), 9 runs.
- **Status at CP21 build: run 2 (corrected) was still in progress. No search result is reported here.**
- The proved bracket stands at 1/(2√2) = 0.354 ≤ κ_DEC ≤ 4/(5 ln 5) = 0.497, and the conjecture is open. An unsuccessful search would not prove it.

**Failed method (E104 run 1, aborted).** The first run's Nelder–Mead polish was unbounded, and the evaluator did not check bounds. Out-of-bounds parameters encode configurations that are not admissible:
- DEC-violating inner shells score κ = 0.33–0.42;
- an "outer" shell placed inside the cavity scores κ = 0.29.

Some of these scores are below the proved bound of 0.354. They are spurious counterexamples. The bug was found by inspection before any result was reported, and the run was stopped. It is fixed by a bounds check in the evaluator and a bounded polish, with a regression test (`test_E104_evaluator_rejects_out_of_bounds`). The log is kept in the scratchpad only.

## C21-2 Stability (item 2, E105)

**Collisionless (Einstein) shells, test-particle versus collective.**
- Test-particle stability holds over the whole static range. A shell particle sits at a kink of its single-particle potential, where the inside pushes it out and the outside pulls it in.
- The collective radial mode, with each particle's μ and ℓ conserved, is unstable beyond:
  - 2M/R = 0.4690 for a flat cavity (R = 4.26M, κ = 0.773);
  - 0.4532 with M₋ = 0.05;
  - 0.3630 with M₋ = 0.15.
- Collective stability is therefore the binding condition for thin collisionless shells. This is the opposite of the thick Einstein-cluster case, where E95 found test-particle stability iff C < 2/3 and collective modes were not computed.
- Restricted to collectively stable collisionless cavity shells, κ ≥ 0.773.

**Not advanced:**
- non-radial modes;
- elastic matter beyond the strength parameter;
- collective modes of thick clusters;
- formation histories;
- general envelope transit (still proved only within the E96 family).

## C21-3 Gravitational entropy infrastructure (item 3, primary, E102)

**PR06 arithmetic verified.**

| PR06 figure | Value | Verified |
|---|---|---|
| Minimum host mass | 1.715×10⁷ M☉ | yes |
| Scaling table | — | yes |
| Kardashev index | 2.0 | yes |
| Sgr A* fraction | 6.28 % | uses 4.3×10⁶ M☉; 5.44 % at 4.0×10⁶ |
| Erasure ceiling | 4.39×10⁴² s⁻¹ | yes |
| Ideal heat capacity | 4.20×10¹⁹ W | yes |
| Deposited mass | 1.11×10⁹ kg/s | yes |
| Deposited mass per Gyr | 5.88 M⊕ | PR06 says 5.89 (rounding) |

**Scope erratum E98-SCOPE (CL-152 narrowed).** P ≤ 108πσT∞⁴(GM/c²)² is the Class I (photon-sphere-and-outside) capacity. Reconciled with E08/CL-08/CL-09 (x = r/r_g, units πσT⁴r_g²):

| Configuration | Capacity |
|---|---|
| Fixed local T, inward shell at x ≥ 3 | 108(1 − 2/x)²; → 108 only as x → ∞ |
| Fixed local T, global over any static distribution | 112 (Class I 108 + Class II 4; E08-B) |
| Fixed T∞ (Tolman), closed enclosure at x ≥ 3 | exactly 108 at every radius (Class I) |
| Fixed T∞, closed enclosure at x < 3 | 4x³/(x − 2); diverges at the horizon (E08, C02-5) |
| Fixed T∞, outward face inside the photon sphere | adds 4x³(1 − 27(x − 2)/x³)/(x − 2) (Class II) |
| Static DEC thin shell (p_t/σ = 1/(2(x − 2)) ≤ 1 ⇒ x ≥ 5/2) | ≤ 125 one-sided, 142 two-sided (1.157×, 1.315×) |
| Orbiting radiators (x > 3 only) | 108 |

CP20's "P ≤ 108πσT∞⁴ r_g² (equality with an enclosure)" is therefore a bound only for Class I channels. M_min at fixed T∞ can be lower by up to √(108/142) = 0.87 with DEC-supported static enclosures inside the photon sphere. Those need stresses p_t/σ ≥ 0.5, which are unavailable to real materials (ε ~ 10⁻¹²–10⁻⁹).

**Fixed local versus redshifted temperature.**
- At fixed local T the capacity falls as (1 − 2/x)².
- Hence M_min(300 K local) = 5.1×10⁷ (x = 3), 2.6×10⁷ (x = 6) and 1.8×10⁷ M☉ (x = 30).
- The radiator aperture area is minimal at x = 4, where x²/(1 − 2/x)² is smallest.

**Kerr.** The inclination-averaged shadow area gives capacity / 108π = 0.980 (a = 0.5), 0.923 (0.9), 0.887 (0.998) and 0.885 (0.9999). Captured angular momentum per unit energy ⟨ξ⟩ = −0.68, −1.31, −1.54 r_g: an isotropic bath spins the host down (geometric optics; superradiance neglected).

**Directional radiators and coverage (étendue).**
- A closed sphere gives the same 108(1 − 2/x)² whether it is built from Lambertian panels or from ideal concentrators. Optics cannot raise the ceiling.
- With partial coverage, Lambertian panels send only sin²θ_c = 27(1 − 2/x)/x² of their power into the hole; the rest escapes.
- Concentrators avoid that loss but need apertures 1/sin²θ_c larger than the radiating area.

**Environment and plasma.**
- The radiation field of a galactic nucleus, not the hole, sets the coldest usable radiator.
- The black-equivalent temperature is 21–67 K for 10³–10⁵ eV cm⁻³ (order-of-magnitude placeholders); it falls to ~2–7 K behind a shield with ε_eff = 10⁻⁴.
- Electron-scattering depth of a starved flow at 10 r_g: ≤ 10⁻⁵.

**Attainable fraction (model).** The model is coverage × optical efficiency × (1 − leakage) − host load − environmental load. Over assumed ranges: median 0.59, 5–95 % 0.39–0.82.

## C21-4 Specialised industrial networks (item 4, E106)

Matched useful output 10²⁶ W over 1 Gyr. Ledgers are kept separate; correlated technology (copula ρ = 0.6). Medians:

| Architecture | Manufactured | Escaping heat | Other ledgers |
|---|---|---|---|
| C1 centralised stellar hybrid spin | 19 M⊕ | 1.7×10²⁶ W | — |
| C2 centralised 10⁹ M☉ | 813 M⊕ | 6.9×10²⁵ W | natural inflow 14 M⊕ |
| C3 distributed (energy beamed 8 kpc to a supermassive sink) | 239 M⊕ | 1.66×10²⁶ W | — |

- **C2:** the swarm sits at x = 9, outside the retrograde ISCO.
  - BZ needs an inflow of only about 2×10⁻¹⁵ Eddington. A supermassive host can therefore be self-powered and starved, if a magnetised inflow can be sustained at that rate; this is unknown.
  - This corrects an in-run note.
- **C3:**
  - apertures are 2.5×10⁷ m across and weigh 2×10¹⁸ kg, which is negligible;
  - beam spill is ~10²² W, narrowband;
  - inter-node latency is 26 kyr.
- **Results:**
  - C3 hides heat in only 52 % of draws versus C1 (median ratio 0.99). The concealed computation heat is offset by conversion losses at the energy node.
  - C2 escapes less heat than C3 in 99.95 % of draws.
  - Both specialised designs cost more manufactured mass, because a Class I swarm is less area-efficient than double-sided panels.
- **Two bugs found and fixed before reporting:**
  - manufacturing heat had been counted twice;
  - C2's swarm had been built as a full sphere rather than sized to the load.

## C21-5 Horizon-assisted computing (item 5, primary, E103)

**Verified.**
- The bound itself: Ṅ ≤ 108πσG²M²T³/(c⁴k ln 2).
- No time-dilation advantage: the energy at infinity per erasure is k T∞ ln 2 at any depth.
- Refrigeration cannot beat the coldest reservoir: by Carnot, E∞ ≥ k T_hot ln 2.

**Area efficiency.** Per unit enclosure area a Class I sink carries 27σT∞⁴/x². That is 3 at the photon sphere and 0.75 at the ISCO, where swarms first become possible. A double-sided panel carries 2ε. The horizon's only advantage is a 0 K "sky".

**Lifecycle optimum (new, analytic).**
- At a fixed erasure rate, energy ∝ T and radiator area ∝ T⁻³. The objective O = E/e_fuel + M_manufactured is therefore minimised at
  T* = [3ρ(1 + L/τ) e_fuel/(ε n σ L)]^{1/4}.
- T* is independent of the load and of the hardware temperature, including refrigerated cryogenic hardware.
- Typical T*: 28–540 K for nuclear or accretion energy, and 0.3–3 K only for chemical-grade energy.
- A sub-CMB reservoir can help only if ρ(1 + L/τ) ≲ 9×10⁻⁵ kg m⁻² (fusion fuel) or 7×10⁻⁶ kg m⁻² (accretion or spin).

**Matched Monte Carlo** (1,500 draws per case; intergalactic conventional computer versus an ISCO swarm in a galactic nucleus).

| Technology case | P(horizon wins) | Median cost ratio, horizon / conventional | Notes |
|---|---|---|---|
| Baseline (ρ 0.01–10 kg m⁻², replacement 10³–10⁶ yr) | 0 in every case | ≈ 1.33 | horizon infeasible for 4.3×10⁶ M☉ at ≥ 10²⁴ W |
| Speculative (ρ 10⁻⁶–10⁻² kg m⁻², replacement 10⁶–3×10⁹ yr) | ≤ 1.8 %, small loads only | — | conventional T* ≈ 8 K |

Reversible conventional computing beats irreversible horizon computing in 100 % of draws.

**Verdict.**
- A genuine cold-reservoir advantage exists in principle; PR06.4's distinction from time dilation is correct.
- A lifecycle advantage, however, needs ultra-light, essentially never-replaced radiators and small loads.
- Under baseline technology there is none.
- Reversibility is the dominant lever.

## C21-6 Host evolution and closure (item 6, E107)

**Closure checks.** Kerr first law with BZ extraction (ε = ½), isotropic deposition (⟨ξ⟩ from E102), thin-disc accretion with the Thorne cap at 0.998, and Hawking emission (negligible: 10⁻²² W at 10 M☉).
- Ledgers close: the area computed from (M, J) matches the integrated area to ≤ 10⁻¹¹.
- dA ≥ 0 at every step.

**Results.**
- A closed cycle (all extracted energy returned as heat) leaves M unchanged and converts rotational energy into irreducible mass. It is not renewable.
- Spin reservoirs:
  - Sgr A*-like (a = 0.9): 1.2×10⁵³ J, lasting 3×10¹⁹ yr at 10²⁶ W;
  - 10 M☉ (a = 0.9): 2.7×10⁴⁷ J, lasting 8×10¹³ yr.
- A sink only (10⁹ M☉) gains ~~5.95~~ **5.879** M⊕ per Gyr (erratum CL-160-ERR, C22-2: the v1 value carried a 1.1 % floating-point round-off), with a capacity change of 4×10⁻¹⁴.
- A full-sphere swarm must lie outside the retrograde ISCO (8.7 r_g at a = 0.9).
- At 10³⁶ W the spin changes by 0.0014 per Gyr.

**Reservoirs are never counted twice.** Extracted energy goes in the host-resource ledger. Sink capacity is entropy throughput, not energy.

## C21-7 Dark infrastructure and attribution (item 7, E108)

- **Milky Way.** Sgr A* can hide only 6.3 % of 10²⁶ W at 300 K. Full hiding needs 599 K, or 560 K with the two-sided static-DEC bonus.
- **Occultation.** The EHT has imaged 1.3 mm rings around M87* and Sgr A* (recalled from memory; not recovered). Neither host can carry a complete mm-opaque enclosure, at any radius. Enclosures transparent at mm but opaque in the infrared are not excluded by this argument.
- **Secular mass gain.** Deposited mass is 10⁻⁷–10⁻⁵ of natural inflow, so it is not an attribution channel.
- **Lensing.** The swarm masses are negligible.
- **Contrast.** A 10²⁶ W industry is 10⁻¹⁰–10⁻¹² of its host galaxy's luminosity. Galaxy-integrated searches cannot detect it whether hidden or not, so concealment is not needed to explain extragalactic non-detection. *[Superseded, CL-161-ERR / C22-1: true only for bolometric galaxy-integrated photometry; spectral-contrast, spatially resolved and time-domain detection were not modelled and are not excluded.]*
- **Attribution needs a calibrated natural baseline**, an Eddington-ratio distribution at fixed mass and environment, which was not recovered. The population fractions in E108 G use placeholder distributions and are illustrative only.

## C21-8 Geometric information inheritance (item 8, E109)

**Exact asymptotic matching (Hankel solutions in the asymptotic power-law phases)** for the five E100 bounce models.

| Model | max abs(abs(α)² − abs(β)² − 1) | max relative dependence on matching time | abs(β)² at k = 0.032 | E100 value |
|---|---|---|---|---|
| S | 2.5×10⁻¹¹ | 1.1×10⁻⁶ | 5.300 | 5.300 |
| W | 7.4×10⁻¹¹ | 1.3×10⁻⁵ | 2.501 | 2.501 |
| R | 1.9×10⁻¹¹ | 2.9×10⁻⁷ | 427.9 | 427.9 |
| M | 3.7×10⁻⁹ | 1.2×10⁻⁶ | 3.0663×10⁷ | 3.0656×10⁷ |
| X | 8.1×10⁻⁹ | 1.3×10⁻⁴ | 58.41 | 58.41 |

Model M's low-k values are genuine (erratum E100-CAV). PR06's figure should be redrawn with model M included.

**Identifiability** (Fisher information, 1 % noise on the output spectrum; a phase noise of 0.05 rad where abs(β)² > 10⁻²; 21 k-values plus the bounce parameters w and p):

| Information used | Model S rank | Model M rank | σ(w), σ(p) in S | σ(w), σ(p) in M |
|---|---|---|---|---|
| Parametric pre-bounce spectrum (A, n_s) + output spectrum | 4 of 4 | 4 of 4 | 0.0056, 0.0009 | 0.0013, 0.0001 |
| Free pre-bounce spectrum + output spectrum | 21 of 23 | 21 of 23 | unidentifiable | unidentifiable |
| Free pre-bounce spectrum + output spectrum + phase arg(αβ) | 23 of 23 | 23 of 23 | 0.058, 0.0055 | 0.0098, 0.0006 |

- With a free pre-bounce spectrum, the output power spectrum alone cannot identify the bounce parameters. The rank deficit is exactly 2, so (w, p) are fully absorbed.
- A parametric prior on the initial spectrum, or phase-coherent observables, restores identifiability in these models. The phases are not directly observable for a random-phase classical ensemble; they matter only for squeezed-state (quantum-coherent) observables.
- Gaussianity is preserved by linear symplectic transfer, so non-Gaussianity probes interactions rather than the transfer operator T_θ.
- Scalar–tensor cross-correlations vanish for decoupled linear sectors. Anisotropic coupling was not computed.
- **Reversibility does not imply observational recoverability.** What can be recovered depends on priors about the pre-bounce state.

## C21-9 Parent–child cosmology (item 9, E110)

**Correction accepted (CL-153 narrowed).**
- (M, J, Q) are the stationary exterior's macroscopic descriptors. Exterior uniqueness does not bound the information crossing the horizon, because the ingoing data are infinite-dimensional.
- In the E101 models (FMM, Hayward), transfer into the core is obstructed by mass inflation (κ₋ > 0).
- No parent–child formation model exists.

**Degenerate inner horizons.**
- An untrapped regular core needs odd multiplicity: n = 2 is excluded by a sign argument, leaving n = 3.
- Blueshift becomes a power law, 1/|f| ∝ v^{n/(n−1)} = v^1.5 (numerical slope 1.64 at finite v, approaching 1.5).
- The linear energy density then scales as v^{1 − 2p}, which is bounded for every Price exponent p = 2ℓ + 3. A linear transfer operator into the core can therefore be finite.
- However, in the minimal quartic-denominator family, 0 of 7,244 well-defined samples have non-negative energy density everywhere. In that family κ₋ = 0 is bought with negative energy.

**Status.** Richer families, nonlinear stability, formation and quantum corrections remain open. Single-universe bounces (E92, E100, E109) are not evidence of nested universes.

## C21-10 P02 and integrity (item 10, E111)

- **P02 manuscript v0.2** is complete and private. It states every hypothesis, the normalisation and each proof step.
  - The β > 0 certificate is now fully analytic: min h = √2/8 at σ = √2/4, since h′ has roots √2/4 and 2√2/3. The σ₂ threshold has the closed form ((√57 − 7)/4)^{1/2}.
  - The layer lemma has a three-line proof.
- **Analytic sharpness.** An isotropic stiff fluid p = ρ fills S e-folds between a DEC wall shell and a DEC tension shell (𝒫 = −σ at q₊ = 1/√3). It gives ratio = 1 − 0.6461/(S + 1.195): exact, checked numerically to 10⁻¹⁵, and tending to 1.
- **Erratum CL127-MIN.** `MATH/CL127_proof.md` placed the cubic's minimum at σ = 1; it is at σ = √2/4. The value 0.1768 is unchanged.
- **Erratum E100-CAV.** The C20/CP20 caveat that model M's low-k |β|² values were finite-time artefacts is withdrawn. Exact Hankel matching (E109) reproduces E100's value of 3.07×10⁷ at k = 0.032 to 2×10⁻⁴, independently of the matching time. PR06's omission of model M from its figure followed from this caveat.
- P01 and P02 remain private. Nothing was submitted. Full-text prior art is still blocked (arxiv.org).


## Addendum (post-CP21, 2026-12-06): shell towers (E112)

- **Lemma.** A static DEC shell between two vacua satisfies q₋q₊ ≥ 1/5. Exactly: 𝒫 − σ = −(q₋ − q₊)(5q₋q₊ − 1)/(2q₋q₊).
- **Theorem (CL-164).** Every finite tower of vacuum-separated DEC shells around a flat cavity has κ ≥ 4/(5 ln 5). Equality holds only for the single saturated shell. The proof is in `MATH/kappa_DEC_shell_towers_proof.md`:
  - F is concave in each shell's q₊;
  - each q₊ endpoint either deletes the shell, merges it with the next, or saturates it;
  - in a fully saturated tower every outer shell has R ≥ 6/5 > √5κ₀.
- **Verification.** Symbolic identities; 159,963 random towers of 1–8 shells, with no violation; a guarded optimum equal to κ₀ for n = 2–5. The proof has not been checked by a human reader.
- **Failed method.** An unguarded tower optimiser reported κ = 0.4848. That was a round-off artefact (negative shell mass at R ~ 10¹⁴), not a counterexample.
- **Scope.** The conjecture is now proved for thin-shell towers. Configurations with continuous matter remain open; E104 run 2 is searching them.

## Addendum 2 (2026-12-06, VO07): E104 outcome

Run 2 was stopped (tension-family chattering; C22-5). Run 3 completed, and four seeds in the free and pressure families give κ ≈ 0.4942 < 4/(5 ln 5). They are confirmed by an independent re-check (E112b) and a metric-level Einstein-tensor check (E112c). A strict-interior certificate gives κ = 0.494524. **The conjecture is false (numerical; CL-166).** See C22-6 and `MATH/kappa_DEC_counterexample.md`. The E107 sink deposit is corrected to 5.879 M⊕/Gyr (CL-160-ERR).
