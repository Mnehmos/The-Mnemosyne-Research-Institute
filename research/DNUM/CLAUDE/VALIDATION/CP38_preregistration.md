# CLAUDE-DNUM CP38 — pre-registration

Written 2026-12-08 before any CP38 run and committed before execution.

**Directive.** Principal Research Synthesis 29 / Verification Order 20, archived in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-29.md`.

**Handoff.** The CP37/QGC17 handoff was imported into `QGC/handoff_CP37_QGC17/`:
- outer checksums 10/10 OK and all nested checksums pass;
- MS79 and MS80 resolved, MS78 still partial;
- PRS24 and PRS26–28 not received (MS81);
- QGC18 not received.

Details are in `QGC/handoff_CP37_QGC17/COORDINATION.md`.

**Experiment numbers.** E263–E282 were checked unused before execution: no E263–E282 files exist in CLAUDE/EXPERIMENTS, DATA or FIGURES, and no ledger cites them.

**Rules.**
- Verdicts T/F as registered. Post-hoc analyses are labelled as such. Failures are kept.
- Principal and QGC numbers are targets to reproduce, not inputs.
- Hardware: 4 CPU cores, 15 GB RAM. Wall-clock time is recorded per experiment.

## Hypotheses (VO20)

| H | Statement | Decided by |
|---|---|---|
| H38-1 | Energy normalisation does not by itself suppress macroscopic geometric fragmentation | E263, E264, E271 |
| H38-2 | Nonlocal geometric transitions are responsible for apparent instability | E267, E268 |
| H38-3 | Collective local dynamics can produce topology change without elementary nonlocal interactions | E268 |
| H38-4 | Higher-dimensional geometry offers protection absent from cycle models | E272 |
| H38-5 | Physically admissible radiation spectra can reverse environmental selection | E275 |
| H38-6 | Cosmological expansion substantially changes environmental competition | E280 |
| H38-7 | Formation and persistence can emerge as distinct regimes of common underlying physics | E269 |
| H38-0 | None of the tested mechanisms establishes complete physical cosmogenesis | standing |

## P0 — independent verification

### E263 — split count
`S(N,L)` is the number of single degree-preserving 2-switches that take the labeled N-cycle to two cycles, both of length ≥ L.

- **E263a** Brute-force enumeration over all edge pairs and both reconnections, keeping only simple results, matches N(N − 2L + 1)/2 exactly for 6 ≤ N ≤ 40 and 3 ≤ L ≤ ⌊N/2⌋.
- **E263b** General cycle partition. For a 2-regular graph G of cycle type λ, the number of switches producing a given child type is Σ over cycles of the single-cycle split count, plus the merges, l_i·l_j·2 for each pair. Checked by brute force on random labeled 2-regular graphs, 200 graphs with N ≤ 30. The closed form for the number of macroscopic splits from G (every child part ≥ L) is Σ_i [l_i ≥ 2L] · l_i(l_i − 2L + 1)/2.
- **E263c** REPORTED: the census of microscopic children (a part ≤ 4) against macroscopic children (both parts ≥ αN) from the N-cycle. Microscopic count = N·(number of d ∈ {3,4} with N − d ≥ 3), against N(N − 2L + 1)/2 macroscopic.

### E264 — short-time normalised fragmentation (geometry only, H = −K0 A_sw/N on labeled 2-regular graphs, start |C_N⟩)
- **E264a** P_split(t) = K0²S t²/N² + O(t⁴). The t² coefficient is checked against exact evolution, by exact Krylov or expm on the reachable labeled space, for N = 6–9. Tolerance: relative 1e-6 at t = 1e-3, via the coefficient fit.
- **E264b** With L = αN: K0²S/N² → K0²(1 − 2α)/2, and α = 1/4 gives K0²/4. The exact sequence is reported to N = 10⁶ and the 1/N correction checked analytically.
- **E264c** Rigorous remainder |√P − t K0√S/N| ≤ t²‖H²|C_N⟩‖/2, where ‖H²C_N‖ = (K0/N)²‖A²C_N‖ is computed exactly by two-step enumeration for N ≤ 40.
  Registered prediction: ‖A²C_N‖/N² → const, so the bound is uniform in N. This is decided by a fit on N ≤ 40 with relative scatter < 5 % at N ≥ 20.
- **E264d** REPORTED: the exact finite-time P_split(t) for N = 6–9 up to t = 10, and the time at which the t² law fails by 10 %. The quadratic coefficient is not used to infer finite-time probability.

### E265 — low-density degeneracy
- **E265a** D_m(s) = [x^s] ∏_{j=1}^m (1 − x^j)^{-1} ∏_{l≥3} (1 − x^l)^{-1} equals the number of cycle-type multisets attaining E_min = −2m. The ground energy of each cycle (l, k particles) is E(l, k) = −2 sin(πk/l)/sin(π/l) (hard-core bosons = free fermions). Checked by brute force over all cycle partitions with particle assignments, 1 ≤ m, 3m ≤ N ≤ 40.
- **E265b** Uniqueness (D = 1) iff s ∈ {0, 1} or (m = 1, s = 2). This corrects CP37 E-CP37-4, which omitted (m = 1, s = 2).
- **E265c** Three distinct degeneracies, all checked for N ≤ 9 against exact diagonalisation of the matter Hamiltonian at K = 0 on labeled graphs:
  - multisets D_m(s), the S_N-symmetric-sector ground degeneracy;
  - labeled quantum ground states, N! [x^N] C(x)^m/m! · e^{C(x)} with C(x) = Σ_{l≥3} x^l/(2l);
  - labeled (graph, occupation) configurations restricted to the ground space.
- **E265d** Intermediate density, analytic. The per-vertex lower convex hull of {(k/l, E(l,k)/l)} has vertices exactly (0,0), (1/3,−2/3), (1/2,−1/√2), (2/3,−2/3) and (1,0).
  Proof route: l sin(π/l) increasing, plus an exact check for l ≤ L0 and an analytic bound beyond. The numerical check covers l ≤ 2000.

### E266 — QGC17 energy-accounting audit
The audited source is `qgc148_153_continuity.py`, QGC17 package, sha in the package ledger. The statically identified defect: the cached E_cur is not recomputed after the walker hops of step 1, so switch Metropolis decisions use a stale matter-edge count. Registered checks:
- **E266a** The verbatim code reproduces the QGC17 table for every model:
  - survival fractions A–D 0/0;
  - E 0.4 at N = 12 and 0.667 at N = 16;
  - mean hops 154.4, 155.4, 150.1, 154.4, 156.8.
- **E266b** The defect affects only models with w_matter ≠ 0, which are C and E. Models A and D have energy ≡ 0, since w_local = w_matter = 0, so their temperature labels are dynamically vacuous. With identical seeds they must give identical trajectories.
- **E266c** Fresh-energy correction, minimal diff: recompute E_cur from the current state before each switch decision.
  REPORTED: the fraction of switch decisions changed, and survival fractions for C and E with 200 seeds per N and Wilson 95 % CIs. Registered verdict: the QGC17 conclusion H0 (no model reaches 100 % strict continuity) survives the correction.
- **E266d** Second variant, Metropolis matter hops (detailed balance in the same energy). REPORTED.
- **E266e** QGC150–151 audit. I(ref:env) = 2 bits is invariant under any env unitary that preserves the vacuum branch, so it is a tautology of the construction. Checked by replacing the geometry Hamiltonian with random Hermitian matrices on the 6-site block: I must stay 2.000 to 1e-12.

## P1 — locality

### E267 — interaction-range atlas
Geometry-only labeled dynamics, start C_N. The per-vertex scale is fixed: each rule's amplitude is normalised so that ‖H|C_N⟩‖²/N is equal across rules. Rules:
- **U:** unrestricted.
- **Rmax(r):** intrinsic finite radius, Hermitian by the max rule, which requires both endpoint graphs to have distance ≤ r.
- **Rmin(r):** min rule.
- **X(ξ):** exp(−d/ξ) decay with the max rule.
- **Bg(r):** background-ring embedding, |i − j| ≤ r on fixed labels.
- **M:** matter-mediated, where some switched vertex carries a particle; intrinsic.

Checks:
- **E267a** Theorem: any Hermitian rule whose amplitude vanishes when the switched edges lie in different components of either endpoint graph conserves the component count exactly. Rmax, X and M (at intrinsic radius) are checked exactly on labeled N = 9.
- **E267b** REPORTED: P(connected), ⟨largest fraction⟩ and microscopic fraction (parts ≤ 4) against t, for N = 9 quantum and for classical symmetric-rate Markov at N = 64 and 256.
- **E267c** Rmin(r) splits locally but merges nonlocally. Measured: the fraction of merge transitions whose switched edges were at intrinsic distance ∞ is 1 by construction. Reported as a locality violation.

### E268 — collective local topology change
- **E268a** Under intrinsic Hermitian locality, macroscopic separation is impossible at any order (E267a).
- **E268b** Under background locality Bg(r), the minimum number k*(N, r) of local switches from C_N to "≥ 2 components, each ≥ N/4" comes from BFS on all labeled 2-regular graphs, N ≤ 10, r = 3, 4.
  Registered prediction: k* is non-decreasing in N at fixed r and k* ≥ 2 whenever N/4 > r. Constructive upper bounds are given for N ≤ 64.
- **E268c** REPORTED: the minimum barrier, max along path of w(3n₃ + 2n₄) (DNUM microscopic penalty), over minimum-order paths, and the effective tunnelling order (K/ΔE)^{k*}.

### E269 — formation against persistence (common Hamiltonian, nothing switched off)
Classical kinetic Monte Carlo on Bg(r = 3) switches with Metropolis energy E = w(3n₃ + 2n₄), w = 1, N = 128. A cooling schedule T(t) runs from 3 to 0.1 at rates τ_Q ∈ {10², 10³, 10⁴} sweeps, with 40 runs each.
- **E269a** Registered: at fixed T the lifetime of a macroscopic component (≥ N/8) against further split or merge follows τ ∝ exp(B/T) with B within 20 % of the E268c barrier. Fitted for T ∈ [0.3, 1.0].
- **E269b** REPORTED: the number of macroscopic components frozen in at T = 0.1 against τ_Q.
- **E269c** Caveat registered in advance: Bg uses a fixed background embedding, so persistence here is relative to imposed locality. That cannot by itself establish H38-7 for intrinsic geometry. H38-7 is T only if E269a holds; it remains qualified by this caveat.

### E270 — operational propagation
One particle on an evolving labeled geometry. H = −K0 A_sw/N ⊗ 1 + 1 ⊗ H_hop(G), N = 8 and 9, particle at site 0 of the ring 0–1–…–N−1, compared with a frozen-ring control.
- **E270a** Registered: P(particle at antipode ⌊N/2⌋, t = 0.5) evolving / frozen > 10 at K0 = 1 (shortcuts).
- **E270b** REPORTED: arrival time to P = 1e-3 at the antipode against K0 ∈ {0, 0.25, 1, 4}, and the frozen-ring Lieb–Robinson front.
- **E270c** Leading-order analysis. Frozen: P ∝ t^{2⌊N/2⌋}. Evolving: one switch then one hop gives P ∝ (K0/N)² t⁴ × (path count). The exponent is checked by a log-log fit at t ∈ [1e-3, 1e-2], within ±0.2.

## P2 — extensive geometry

### E271 — large-N, geometry-only symmetric sector
H = −(K0/N)A_sw, (K0/N)(D − A_sw), or Rmax(r) in the S_N-symmetric sector on cycle-type partitions (parts ≥ 3). The orbit matrix elements come from single-cycle brute-force counts. Cross-check: this independent partition implementation reproduces the CP37 E251 model-E (geometry-only) numbers to 1e-9 at N ≤ 16, if comparable data exist; otherwise against labeled exact diagonalisation at N ≤ 9.
- **E271a** Laplacian ground state = uniform over labeled graphs, hence Ewens(θ = 1/2) statistics. Registered:
  - ⟨largest fraction⟩ → the Poisson–Dirichlet(1/2) value (≈ 0.758, by quadrature);
  - P_conn = ((N−1)!/2)/a(N) exactly;
  - both checked to 1e-9 for N ≤ 80.
- **E271b** Adjacency ground state. Scaling models registered before held-out data:
  - M1: P_conn → c > 0;
  - M2: P_conn ∝ N^{-1/2};
  - M3: P_conn ∝ e^{−N/ξ};
  - same three forms for 1 − ⟨largest fraction⟩.
  Fit on N ≤ 40, held out N ∈ {50, 60, 70, 80}. A model passes if all held-out points are within 5 % relative.
- **E271c** REPORTED: participation ratio, energy density and spectral gap for each Hamiltonian.

### E272 — beyond cycles
- **E272a** The minimum number of degree-preserving 2-switches that disconnect a d-regular graph into parts ≥ αN is at least ⌈bw_α/2⌉, where bw_α is the minimum edge cut. Registered:
  - L×L torus: k_min = L, shown by an explicit construction verified for L = 4–16 plus the cut bound;
  - random 4-regular: k_min ≥ (spectral lower bound on the cut)/2, growing linearly in N for N = 64–1024 (10 graphs each);
  - cycles: k_min = 1.
- **E272b** REPORTED: spectral dimension, volume growth exponent and isotropy (direction-resolved ball growth) for the torus and random 4-regular graphs. QGC152's Tr A⁴ = 640 / 544 is checked for the torus (exact: 640).

### E273 — continuum limit
One particle on a ring of N = 2000 with a random shortcut density p ∈ {0.001, 0.01, 0.05} (one switch-generated chord per 1/p sites), 50 realisations.
- **E273a** Registered: the quasiparticle damping Γ(k) of the k-mode tends to a nonzero constant ∝ p as k → 0, so Γ/ω(k) diverges as k → 0. There is no stable long-wavelength dispersion at any fixed p > 0. T if Γ/ω > 1 at the smallest k for every p.
- **E273b** REPORTED: the scale k_c(p) below which modes are overdamped.

## P3 — environmental selection

### E274 — wall-mode repair (E256 model and seeds)
New arms:
- **Emp:** E with u re-estimated to preserve the window momentum.
- **Tr:** translation removal, u → 0.
- **ISO = 8** variants of F and E.

Checks:
- **E274a** Calibration: |Δu/u| < 2 % for Emp, which repairs E256a.
- **E274b** Additivity: |(F−E) − [(F−C) + (F−D)]| < 2 SE, from the E256 runs plus new runs.
- **E274c** REPORTED: Δf, energy and momentum removed for Tr, Emp and ISO = 8.

### E275 — reflection-dominated walls
A three-vacuum extension of the DNUM potential: a metastable middle vacuum M of adjustable mass m_M and plateau width w creates evanescent tunnelling, R → 1 for m_H < ω < m_M.
- **E275a** Linear scattering R(ω) by transfer-matrix integration across the static composite wall. Registered: at least one admissible parameter set with R(ω) > (k_L − k_H)/(k_L + k_H) on a band of ω.
- **E275b** Packet runs in that band, nonlinear field, against the threshold. Registered: the sign of the wall momentum transfer reverses relative to E257 for an R above threshold, and does not reverse for an R below it.
  - 12 packets per arm;
  - T if ≥ 10/12 reversed above and ≥ 10/12 ordinary below.
- **E275c** REPORTED: zero-recoil frequencies, plus resonant transmission peaks (Fabry–Pérot, bound states of the plateau).

### E276 — 2D/3D ecology
- **E276a** Radial (d = 2, 3) reduction of a circular or spherical H domain in an L bath. R0 ∈ {15, 25, 40}; incident radial wave amplitudes A ∈ {0, 0.05, 0.1}; phases 0 and π/2. Registered: collapse time increases with R0, and radiation from the L side shortens H-domain lifetime, the same direction as E257.
- **E276b** 2D thermal ensemble: 128² grid, 16 runs per T ∈ {0, 0.05, 0.1}, R0 = 25. H-domain survival fraction at t = 300 with Wilson CI. REPORTED.

## P4 — gravitational environments

### E277 — Nariai limit (E259 model, g → 4±)
- **E277a** r0 = (m/χ)^{1/3}, F0 = f(r0) and y = (R − r0)√(3χ/F0) at g = 4 ± 10^{-k}, k = 2…12, in mpmath at 50 digits. Registered to 1e-6 at k = 12:
  - y → ±1/√2;
  - f(R)/F0 → 1/2;
  - f′(R)/(2β_out) → −4.
- **E277b** Limiting metric ds² = F0[−(1−y²)dτ² + dy²/(3χF0)·…]. In rescaled coordinates this is dS₂(ℓ = 1/√(3χ) = 1/4) × S²(r0 = 1/4). The wall sits at |y| = 1/√2 with proper acceleration a = |y|/(ℓ√(1−y²)) = 4.
  Israel in the limit: [K^θ_θ] = 1/R − 0 = 4 = κ and [K^τ_τ] = a − 0 = 4 = κ. Analytic check, plus numeric continuity from g = 4 ± 10^{-12}.
- **E277c** The degenerate SdS chart at g = 4 (f(R) = 0) is a coordinate artefact. The wall is timelike in the Nariai geometry.

### E278 — causal classification
REPORTED analytic classification, with Penrose-type schematic, for β_out > 0, β_out < 0 and the Nariai limit:
- two-way signalling between the light interior and the exterior static patch whenever f(R) > 0 (all g ≠ 4), and also in the Nariai limit;
- the unstable radial mode, growth rate λ = √(X''(R*)) = √(6m/(gR⁴));
- the fate of each perturbation sign.

E278a: the λ closed form is checked numerically against V'' to 1e-8.

### E279 — continuum thermal pressure (3D free scalar)
- **E279a** Two independent implementations: radial quadrature, and the Bessel series P = (m²T²/2π²) Σ K₂(nm/T)/n². At T = 2.5 with the given masses, reproduce to 1e-9 relative:
  - ΔP = 0.08383488288;
  - ρ_H = 12.29720206;
  - ratio 146.683596.
  The sign of ΔP is reported.
- **E279b** REPORTED: renormalised one-loop vacuum difference ΔV₁(μ) (MS-bar, Coleman–Weinberg), showing μ-dependence; additional species n_s scaling.
- **E279c** Classical equipartition ΔP_cl grows linearly with cutoff Λ (analytic). Checked numerically for Λ ∈ {5, 10, 20, 40}: slope within 1 %.

### E280 — expansion and selection
The E232 RICH ensemble with Hubble friction, in conformal-time-free proper form: φ_tt + Hφ_t − e^{−2Ht}φ_xx + V′ = 0. H ∈ {0, 0.001, 0.003, 0.01}, 8 seeds × 2 signs each. Energy bookkeeping: d(ρ)/dt + H(ρ + p) = 0, checked to 1 %.
- Registered: Δf (light fraction change, t = 30 → 400) decreases monotonically with H. At H = 0.01 it is less than half the H = 0 value, meaning expansion suppresses or freezes selection.
- No thermal pressure is substituted into any junction.

## P5 — integration

**E281.** Matrix rows for QGC15–17, P36A–D, CP15-A, CP16-A and CP37-A, by the CP37 criteria. QGC18 is excluded (not received).

**E282.** Publication audit:
- P02, P03 (not present in PREPRINTS: reported as missing) and P01;
- the potential extensions listed by VO20;
- literature hosts unreachable, so the comparison is recalled or not performed and labelled as such;
- no novelty certification or submission.
