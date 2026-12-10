# CLAUDE-DNUM CP40 — pre-registration

Written 2026-12-08, before any CP40 run, and committed before execution.

**Directive.** Principal Research Synthesis 32 / Verification Order 22, archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-32.md`. No attachment was received.

**Experiment numbers.** E293–E301 were checked unused before execution: no files with these numbers exist in CLAUDE/EXPERIMENTS, DATA or FIGURES, and `SHARED/EXPERIMENT_REGISTRY.md` does not list them. E293–E298 were proposed (not run) in `REPORTS/CLAUDE-DNUM-CP39.md`.

**Inputs and apparatus checks before registration.**
- Code read: E284, E286–E287, E288, E290–E291 (CP39). No CP40 experiment code exists yet.
- Feasibility probe (apparatus, not an experiment): labelled state-space sizes via E284's class enumeration and orbit sums N!/|Aut|. Reproduced: 2-regular N = 8 → 3,507; N = 10 → 286,884; N = 12 → 34,944,085; cubic prism N = 8 → 19,355; prism N = 10 → 11,180,820; 3×3 torus (4-regular N = 9) → 1,024,380. This sets the E298 scope below.
- Intake audit of PRS32 numbers against CP39 DATA (done before registration, read-only): 16 → 5.6 (E284c), +59 % (E285: 0.3364/0.2108 = 1.596), 13.1 %, 16.0 % (E290/E291 P = 200) reproduce. CP39's KISS line "about 1.7×" is wrong (1.6×); this becomes erratum E-CP40-1.

**Missing inputs (reported, not reconstructed).**
- PRS31 was not received. PRS10, PRS14, PRS24 and PRS26–PRS28 remain unreceived. QGC18 not received.
- PRS32 lost inline mathematics: "decreasing approximately as ." (CP39's fitted form was N^(−1/2), M2) and "surface tension ," (symbol only).
- PRS32 §8 "three distinct forms of environmental protection": the list itself was not received. E301 uses the three forms named in the directive text ("geometric, thermal and temporal").
- The principal's interactive shell widget and network figure were not received. The DOI / inspirehep records the principal located were not received; literature below is labelled *recalled* or *principal-reported*.

**Rules.**
- Verdicts are T or F as registered. Post-hoc analyses are labelled post hoc. Failed and invalid runs are preserved (`*_INVALID*`).
- Principal and QGC numbers are targets, not inputs.
- Hardware: 4 cores, about 15 GB. Only numpy, scipy, mpmath and matplotlib.
- Labels carried on every result: *prescribed background* vs *self-consistent*; *scalar-field wall* vs *idealised membrane* vs *engineered material* vs *engineered boundary*; *driven / nonequilibrium* vs *equilibrium*.
- Geometry metrics are kept separate (PRS32 requirement): **connectivity** (components, largest fraction); **metric preservation** (⟨d⟩/⟨d⟩₀ and Spearman ρ between current and initial graph distances on 400 sampled pairs); **spectral dimension** d_s (return probability fit, E287 method); **information transport** (Laplacian gap λ₂ relative to the start graph; walk mixing); **structural development** (E_loc/N and the fraction of edges with s_e = 2 and t_e = 0, "square order", starting from disorder).
- PRS30's "Radiation can reverse vacuum selection" is corrected in the CP40 intake memo: the established result is single-packet recoil reversal (E275, E288), not ensemble selection. No principal file is edited.

## Hypotheses (VO22)

| H | Statement | Decided by |
|---|---|---|
| H40-0 | No tested architecture achieves formation, persistence and emergent locality simultaneously | standing null; E301 and matrix update |
| H40-1 | Relational-geometry formation under E_loc fails kinetically (glassy), not thermodynamically | E293 |
| H40-2 | Intrinsic, reversible distance-suppressed switching preserves metric structure without changing the equilibrium ensemble | E294 |
| H40-3 | A pinned composite wall gives the registered two-sided recoil (above band reversed, below band ordinary) | E295 |
| H40-4 | A self-consistent GR radiation-filled shell has radially stable static equilibria | E296 |
| H40-5 | Expansion–contraction cycles regulate selection beyond what their heating explains | E297 |
| H40-6 | The E284 conclusions hold outside the S_N-symmetric sector | E298 |
| H40-7 | Prescribed expansion cycles deliver net work to a load, with closed energy balance | E299 |
| H40-9 | Geometric + thermal + temporal mechanisms combined outperform each alone, with no imposed outcome | E301 |

E300 is an engineering-requirements calculation with checks, not a hypothesis test.

## P0 — E296 (priority): self-consistent GR radiation-supported shell

Units G = c = 1, radiation constant a_r = 1 (ρ = T⁴, p = ρ/3, s = (4/3)T³). Scaling r → λr, ρ → ρ/λ², σ → σ/λ, so the central density is fixed at ρ_c = 1 and the shell tension σ is the single parameter.

**Interior.** TOV: m' = 4πr²ρ, p' = −(ρ + p)Φ', Φ' = (m + 4πr³p)/(r(r − 2m)); optional interior vacuum energy ρ_v (ρ → ρ + ρ_v, p → p − ρ_v). Integration: solve_ivp DOP853, rtol 1e-12, from a series start at r = 1e-6.

**Shell (static Israel junction).** Interior metric −e^{2Φ}dt² + dr²/(1 − 2m/r) + r²dΩ², exterior f = 1 − 2M/r (Λ_out = 0). With [X] = X₊ − X₋, K^θ_θ = √(1 − 2m/r)/R (−) and √f/R (+), K^τ_τ = Φ'√(1 − 2m/R) (−) and f'/(2√f) (+):
- surface energy σ_s = (1/4πR)[√(1 − 2m/R) − √f(R)]
- surface pressure 𝒫 = (1/8π)([K^τ_τ] + [K^θ_θ])

Shell classes (kept separate):
- **Idealised membrane / scalar-field thin wall:** σ_s = σ, 𝒫 = −σ (Nambu–Goto). The scalar-field version adds the thin-wall validity condition R ≥ 10 δ (δ = wall thickness), and is the only class to which DNUM numbers apply.
- **Engineered material:** σ_s = μ (areal mass-energy), 𝒫 = −τ, with τ/μ ≤ 1e-9 as the registered material bound. Recalled specific strengths: steel ≈ 1.4e-12, aramid/PBO fibres ≈ 4e-11, graphene ≈ 7e-10 in units of c².

Registered tests:
- **E296a existence.** For σ on a log grid [1e-4, 0.3], solve the junction for R_eq. Flat-limit check: for 2M/R < 1e-3, R_eq agrees with the principal's R_eq = (a/8πσ)^{1/3} (equivalently Laplace p = 2σ/R), with a = E_rad R, to 1 %. Report the σ range in which equilibria exist (requires √f > 0).
- **E296b independent equilibrium check.** Method 2: at fixed radiation entropy S, the exterior mass of a momentarily static shell is M(R; S), from the σ-junction alone, with the interior hydrostatic at that R. Equilibria are stationary points ∂M/∂R|_S = 0. T iff methods 1 and 2 agree on R_eq to 1e-6 (relative) at every grid point.
- **E296c radial stability (quasi-static).** Stable iff ∂²M/∂R²|_S > 0 AND the interior is on the stable side of its own turning point at fixed R (∂M_int/∂ρ_c|_R > 0). The onset of instability along the equilibrium sequence is located by the turning point of (M_eq, S_eq). H40-4 is T iff a stable equilibrium exists for some σ with 2M/R ≥ 0.01 (genuinely gravitating).
- **E296d maximum compactness.** Maximum 2M/R over all equilibria and over stable equilibria, reported, with Buchdahl's 8/9 as a recalled comparator (it applies to fluid balls, not to shells, so no pass/fail).
- **E296e energy conditions.** Membrane: WEC, NEC, SEC, DEC evaluated from (σ_s, 𝒫); prediction: NEC saturated, SEC violated. Engineered material: τ/μ required for equilibrium mapped against the 1e-9 bound; report the zero-tension (gravitationally confined) branch and its compactness.
- **E296f Tolman equilibrium and first law.** max |T(r)e^{Φ(r)} − T_∞|/T_∞ < 1e-9 (Φ integrated independently of the TOV pressure). Along the equilibrium sequence at fixed σ: dM = T_∞ dS, residual < 1e-5 relative (finite differences, two step sizes).
- **E296g finite reflectivity and leakage.** Emissivity ε = 1 − r. Luminosity at infinity L∞ = ε(T_R⁴/4)4πR²·f(R). Flat-limit prediction, derived before computing: τ_leak/(R/c) = 4/(3ε), and quasi-static shrinkage Ṙ = −εc/4. Check both against the GR quasi-static track for 2M/R < 1e-3 to 1 %. Report whether leakage ends in disappearance or horizon formation.
- **E296h collapse and runaway branches.** With interior vacuum energy ρ_v ∈ {−1e-3, 0, +1e-3} (in ρ_c units), count equilibria and their stability; flat-limit cross-check against the roots of U'(R) = 0 for U = 4πσR² − (4π/3)ε_v R³ + a/R.
- **E296i nonspherical modes.** Flat-space analytic result only: δ²E = σR²/2 Σ (ℓ − 1)(ℓ + 2)|ε_ℓm|² at fixed volume and entropy, so ℓ ≥ 2 stable and ℓ = 1 a zero mode. A numerical check of the area formula is made on ℓ = 2, 3, 4 deformations (quadrature, 1e-6). GR corrections to ℓ ≥ 2 are **not computed** and reported as open.
- **Precision check.** One equilibrium is recomputed with mpmath (30 digits, independent Taylor/RK implementation); agreement in R_eq and M to 1e-9.

## P1 — geometry

### E293 — is relational-geometry formation kinetic or thermodynamic?
Energy E_loc and moves as E287 (`E286_287_locality.G`), unchanged.
- **E293a (T = 0 thermodynamics, census).** Zero-energy connected components are taken from square-lattice quotients: orientable Z²/Λ (all Hermite-normal-form lattices of index n) and axis-aligned Klein bottles. Each is built, checked for 4-regularity, simplicity and E_loc = 0, and deduplicated by `canon`; w_n = Σ 1/|Aut|. The fraction of labelled zero-energy graphs that are a single component is P₁(N) = w_N / [x^N] exp(Σ_n w_n xⁿ). Reported for N = 50, 64, 100, 144, 256. *Thermodynamically disfavoured* is registered as P₁(N) < 0.5. Limitation recorded: completeness of the census is assumed, not proved; every E_loc = 0 state found by any CP40 run is tested against the catalogue, and unclassified ones are reported.
- **E293b (sampling).** Parallel tempering, 12 replicas, T geometric in [0.1, 3.0], swaps every 50 sweeps-equivalent, N ∈ {30, 50, 64}, 2 seeds, 1.5e5 proposals per replica. Plus slow anneals at N = 64: 10× the E287b schedule (4000 N per decade), 4 seeds. N = 30 is the sampler control (5×6 torus exists).
- **E293c (hysteresis).** 8×8 torus heated stepwise T = 0.25 … 3.0 (12 steps, 20 N proposals per step, 3 seeds), then cooled back on the same schedule from the hot state.
- **Verdict.** *Kinetic* is registered T iff: no N ∈ {50, 64} run reaches E_loc = 0, AND the lowest energy reached is > 0.3 N, AND the heated torus keeps E_loc/N < 0.1 at T ≤ T_c while the cooled state ends with E_loc/N > 0.3 (hysteresis). *Thermodynamic* is reported from E293a independently. H40-1 is T iff kinetic is T AND P₁(64) ≥ 0.5. Prediction recorded: kinetic T; P₁ falls with N.

### E294 — intrinsic distance-dependent rearrangement with microscopic reversibility
A 2-switch G → G' removes ab, cd and adds ac, bd; the pair of graphs fixes the move uniquely. Forward span ℓ_f = d_G(a,c) + d_G(b,d) − 2; reverse span ℓ_r = d_{G'}(a,b) + d_{G'}(c,d) − 2 (graph distances; no coordinates).
- Naive kernel (PRS32's warning): k_n(G → G') = exp(−ℓ_f/ξ).
- Symmetric kernel (used): k_s(G → G') = exp(−(ℓ_f + ℓ_r)/(2ξ)) = k_s(G' → G).
- Stochastic: W = k·min(1, e^{−βΔE}). Quantum: H = −K Σ k |G'⟩⟨G|.

Registered tests:
- **E294a reversibility (exact, labelled 2-regular N = 8 and cubic N = 8).** k_s: max |W(G→G')π_B(G) − W(G'→G)π_B(G')| < 1e-12 and ‖H − H^T‖ = 0. k_n: report max asymmetry, Kolmogorov cycle-violation, stationary distribution and its KL divergence from π_B. Registered: k_n violates detailed balance (driven, nonequilibrium) and changes P(connected) relative to π_B.
- **E294b ensemble and formation.** For k_s, the exact stationary distribution equals π_B (E_loc Boltzmann for the cubic case at β ∈ {0, 1}) to 1e-10; the chain stays irreducible, so formation is not forbidden in equilibrium. The spectral gap ratio gap(ξ)/gap(∞) for ξ ∈ {0.5, 1, 2} is reported (kinetic slowing).
- **E294c dynamics on the 32×32 torus (β = 0, pure kinetics).** Uniform kernel vs k_s with ξ ∈ {0.5, 1, 2}, 3 seeds, 20 N proposals, distances in BFS capped at 16. All five geometry metrics are tracked. Registered: k_s with ξ = 0.5 keeps ⟨d⟩/⟨d⟩₀ ≥ 0.8 and Spearman ρ ≥ 0.9 at the end in 3/3 seeds, while uniform does not. Prediction recorded: true for ξ ≤ 1 over this horizon, because the equilibrium (uniform) ensemble is unchanged and the collapse is only delayed. Long-run check: ξ = 1 continued to 200 N proposals, 1 seed, reported.
- **E294d continuum test.** After 0.01·|E| accepted switches on the 32×32 torus, spectral interquartile width/ω of the k = 2π/L mode (E286a post-hoc measure): k_s ξ = 0.5 gives < 0.1 while uniform gives > 0.3.
- **E294e with energy.** k_s combined with E_loc at T ∈ {0.5, 1.0} from the 16×16 torus, 4 seeds, 200 N proposals: persistence as E287c plus the metric criteria. Reported.

H40-2 is T iff E294a, E294b and E294c (registered statement) are all T.

### E301 — integrated geometric, thermal and temporal protection
Random 4-regular start, N = 64, E_loc only (no connectivity, target or global term). 2×2×2 factorial, 6 seeds per cell, the same proposal budget per run (4.1e5):
- **G (geometric):** uniform kernel vs k_s, ξ = 1.
- **T (thermal):** fixed T = 0.3 vs cooling by heat rejection, T(t) = 2.0 → 0.05 geometric.
- **C (temporal):** no cycling vs temperature cycles T(t)·(1 + 0.5 sin(2πt/τ_c)), τ_c = budget/8.

Outcomes: formed (E_loc = 0 and one component), final E_loc/N, square order, largest fraction, d_s.
- Registered: integration is T iff the G+T+C cell has mean final E_loc/N lower than every single-factor cell by > 2 SE (paired seeds), AND it does not reduce the largest fraction below 0.99. H40-9 is T iff integration is T AND ≥ 1 run of the G+T+C cell forms.

## P2 — walls, cycles and work

### E295 — pinned composite wall (scalar-field wall, E288 apparatus)
V = V₃ + κ·VS²·(1 − u²)², u = φ/VS. The added term vanishes with zero slope at u = ±1 and at u = 0, so all three vacua stay; it raises the middle vacuum and gives the sub-walls a constant inward pressure balancing their repulsion, which fixes a plateau width.
- **E295a.** κ is chosen by bisection so the fully relaxed (gradient flow to residual < 1e-9) plateau width (distance between the u = ±½ crossings) is 12.0 ± 0.3. Registered: such κ exists in [1e-6, 1e-1], m_M² > 0, and a +1 displacement of one sub-wall relaxes back within 0.1 under gradient flow (finite breathing stiffness). The κ = 0 profile is reported for comparison (expected: no restoring force).
- **E295b.** Arms chosen by E288's rule on the pinned profile's R(ω) (ABOVE: 1.60, 2.00, 2.40 and the first ω > 2.55 with R > 3R*; BELOW: first four ω ≥ 2.95 with R < 0.1R*, spaced ≥ 0.15), A ∈ {0.03, 0.05, 0.1}. T iff ≥ 10/12 reversed above AND ≥ 10/12 ordinary below (E288b criterion unchanged).
- **E295c.** Sub-wall shifts |Δx| < 1.0 in every run with A ≤ 0.05.
- **E295d.** Linear prediction at A = 0.03 within 30 % in ≥ 6/8.
- **E295e (diagnostic).** Bound-state spectrum of the fluctuation operator for pinned and unpinned profiles; the E288 ω = 3.07 reversals are compared with internal-mode frequencies.
- H40-3 is T iff E295a and E295b are T.

### E297 — cycles re-registered with exact discrete energy and heat-matched controls
Apparatus = E290 (prescribed background, 1+1D, Lx = 2000, dx = 0.1), with three changes fixed here:
1. **Energy.** The exact conserved quantity of the semi-discrete system: E = Σ w_i a(½v_i² + V_i) + Σ (Δs)²/(2 dx a), trapezoid weights w (matching E188's Neumann Laplacian). The rhs is a[H(V − ½v²) + ∂_tV] summed with w, minus H Σ(Δs)²/(2 dx a), integrated by the trapezoid rule every step.
2. **Arms.** STATIC; cyclic (P, a_max) ∈ {(200, 1.9), (200, 1.3), (100, 1.9), (400, 1.9)}, H0 = π ln(a_max)/P; heat-matched static controls HM for each cyclic arm.
3. **Seeds.** 16 seeds (6000–6015) × η = ±0.3 = 32 runs per arm, paired by (seed, η) across arms.

HM construction: the paired cyclic run's heating h(t) = E_cyc − E_STATIC at cycle ends (a = 1), interpolated linearly in t, is injected every 25 time units into the static run as smoothed white-noise velocity (Gaussian kernel width 1.0, seed-derived), solving for the amplitude exactly; negative increments scale v down.

Registered tests (statistic: Δf = change in light-vacuum fraction from t_f + 30 to t_f + 800, per run):
- **E297a regulation.** Paired d = Δf_cyc − Δf_STATIC over 32 pairs; significant iff |mean d| > 2 SE_paired. T iff significant in ≥ 3/4 cyclic arms.
- **E297b beyond heating.** Paired Δf_cyc − Δf_HM; T iff significant in ≥ 2/4 arms with the same sign as E297a. H40-5 is T iff E297a and E297b are T.
- **E297c energy accounting.** Residual max|ΔE − ∫rhs| < 1e-3 of max|E − E(t_f)| in every run. Convergence: 2 runs repeated at dt/2 must reduce the residual by ≥ 3× (second order).
- **E297d heating.** Cumulative heating per arm at each cycle end, with its paired SE, and HM injection fidelity (|achieved − target| < 1 %).

### E299 — work extraction from prescribed expansion cycles (classical field modes, external driving)
Modes of a minimally coupled scalar of mass m = 1 in a prescribed flat FRW a(t) = exp[(H0P/2π)(1 − cos 2πt/P)], H0 = π ln(a_max)/P, with a load: φ̈ + 3Hφ̇ + (k²/a² + m²)φ = −γφ̇. Comoving-volume energy E = a³(½φ̇² + ½ω²φ²). Driver power P_drive = a³[−(3/2)Hφ̇² + (3/2)Hω²φ² + ½(ω²)˙φ²] (the external source is the prescribed metric); load power P_load = γa³φ̇².
- **E299a energy balance.** E(t) − E(0) = W_drive − W_load to 1e-8 relative (W integrated as extra ODE variables).
- **E299b controls.** (i) Conformally coupled massless field, in conformal time χ'' + k²χ = 0: net work per cycle 0 to 1e-10. (ii) Adiabatic limit: net work per cycle → 0 as P grows (reported scaling).
- **E299c extraction map.** a_max ∈ {1.3, 1.9}, P ∈ 40 log-spaced values in [2, 400], k ∈ {0, 0.5, 1}, γ ∈ {0, 0.01, 0.03, 0.1, 0.3}, 20 cycles, starting from the vacuum-variance amplitude (½ω). Report W_load per cycle, the efficiency W_load/W_drive and the regime: bounded (steady W_load per cycle) vs runaway (parametric resonance, growth exponent μ > γ/2). Registered: positive W_load > 0 for every γ > 0 (T expected; trivial in sign, the content is the magnitude map), and W_drive = W_load + ΔE closes.
- **E299d back-reaction.** By construction the cycles are unaffected (prescribed). The ratio of extracted energy per cycle to the background's 3H0²/(8πG) per comoving volume is reported as the condition under which neglecting back-reaction is valid. No self-consistent gravitational energy accounting is attempted; this is registered as not done.
- H40-7 is T iff E299a and E299b hold and W_load > 0. Language rule: this is driven work from an external source, not autonomous energy production.

## P3 — dynamics beyond the symmetric sector and engineering

### E298 — quantum switch dynamics beyond the S_N-symmetric sector
A labelled start |G0⟩ evolves under H = −(K0/N)A_sw in the subspace invariant under Aut(G0), exactly. This subspace contains all S_N irreps with Aut(G0)-fixed vectors, so it goes beyond the symmetric sector; |G0⟩ has weight |Aut(G0)|/N! in the symmetric sector. Basis: Aut(G0)-orbits o with ⟨o'|A|o⟩ = √(n(o→o')n(o'→o)).
Families: rings N = 8, 9, 10 (2-regular) and the cube (prism N = 8, cubic). The 3×3 torus (1,024,380 labelled states) and N ≥ 12 are infeasible in this environment and recorded as such.
- **E298a construction checks.** Full labelled evolution (ring N = 8 and cube, sparse expm_multiply) equals the orbit-basis evolution to 1e-10 at 20 times. The symmetric initial state evolved in the orbit basis reproduces the symmetric-sector (E284 method) P_disc(t) to 1e-10. Detailed balance of n(o→o') to 1e-12.
- **E298b short time.** Slope of log P_disc on t ∈ [1e-3, 1e-2] equals 2k within 1 % (k = switch distance to the nearest disconnected graph), from the labelled start.
- **E298c long time.** Diagonal-ensemble P̄_disc from |G0⟩ vs the labelled microcanonical value (E284b definition, energy window = spread of |G0⟩) and vs the symmetric-sector P̄_disc. Protection registered as P̄_disc < 0.5 P_mc AND return probability above the 90th percentile of orbit starts. Prediction: protection F, as in E284.
- H40-6 is T iff E298b holds and E298c reaches the same protection verdict as E284b.

### E300 — radiative architectures: dimensional requirements (CODATA constants as recalled)
Four architectures: (1) planetary heat rejection; (2) directional orbital radiators; (3) black-hole horizon capture; (4) radiation confinement in a supported shell. For each: power scale Q ∈ {1 GW, 1 TW, 100 TW}, temperatures, areas, masses, tensions, leakage, and required objects.
- Checks: the principal's p(T) table reproduced to 1 %; Stefan–Boltzmann and radiation constants mutually consistent (a = 4σ_SB/c) to 1e-9; Hawking temperature formula cross-checked against T_H(M_sun) ≈ 6.2e-8 K (recalled) to 2 %.
- Feasibility rule, fixed now: **conventional** iff T ≤ 2000 K, required tensile stress ≤ 5 GPa at a stated thickness, areal density ≥ 0.1 kg/m², and no object outside current industry (black holes excluded). Otherwise **speculative gravitational / exotic**.
- E296 results feed architecture 4.

## Errata planned before running
- E-CP40-1: CP39 KISS "π-flux … about 1.7× likelier" → 1.6× (0.3364/0.2108). Data and the results line were right.
- E-CP40-2: PRS30 vacuum-selection language (principal lineage, recorded in the memo; file unchanged).

## Not attempted (registered)
- Ensemble selection with reflective walls (RICH-type quench): deferred; E295 stays single-packet.
- GR nonspherical stability of the shell; self-consistent Friedmann back-reaction in E299; the 3×3 torus and N ≥ 12 labelled dynamics.
