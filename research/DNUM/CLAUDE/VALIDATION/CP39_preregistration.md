# CLAUDE-DNUM CP39 — pre-registration

Written 2026-12-08, before any CP39 run, and committed before execution.

**Directive.** Principal Research Synthesis 30 / Verification Order 21, archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-30.md`. No attachment was received. Figures and some inline mathematics in PRS30 are missing from the received text, as noted in that file.

**Experiment numbers.** E283–E292 were checked unused before execution:
- no E283–E292 files in CLAUDE/EXPERIMENTS, DATA or FIGURES;
- no `.md`, `.py` or `.json` file cites them.

**Inputs.**
- The only new code before this registration is `CLAUDE/EXPERIMENTS/graph_tools_cp39.py`: colour-refinement plus individualisation canonical forms, written because `pip install` of external graph libraries was refused in this environment.
- A feasibility probe that only enumerates graph classes was run before registration. It reproduced the recalled numbers of connected unlabeled cubic graphs (6, 21, 94, 540 for N = 8, 10, 12, 14) and 4-regular graphs (16 for N = 9, 1547 for N = 12). This is an apparatus check, not an experiment.

**Missing inputs (reported, not reconstructed).**
- PRS10, PRS14, PRS24 and PRS26–PRS28 are not in `PRINCIPAL/`.
- QGC18 was not received.
- MS81 is still open. No cross-lineage claim in CP39 depends on these.

**Rules.**
- Verdicts are T or F as registered.
- Post-hoc analyses are labelled as post hoc.
- Failed and invalid runs are preserved under `*_INVALID*` names.
- Principal and QGC numbers are targets, not inputs.
- Hardware: 4 cores, about 15 GB.
- Only numpy, scipy, mpmath and matplotlib are used; no new packages.
- *Prescribed background* means a geometry or flux that is put in by hand. *Self-consistent* means a solution of the coupled equations. Each result is labelled with one of the two.
- *Scalar-field wall* means a soliton of the DNUM potential or the E275 three-vacuum potential. *Engineered boundary* means a boundary condition imposed by hand. The two are labelled separately.

## Hypotheses (VO21)

| H | Statement | Decided by |
|---|---|---|
| H39-0 | No tested architecture achieves formation, persistence and emergent locality simultaneously | E292 (standing null) |
| H39-1 | Higher-dimensional geometry gives collective *dynamical* resistance to fragmentation | E283, E284 |
| H39-2 | Matter stabilises geometry without freezing it | E285 |
| H39-3 | Effective locality emerges if long-distance geometric changes are dynamically suppressed | E286, E287 |
| H39-4 | Reflective boundaries give controllable environmental selection | E288 |
| H39-5 | Expansion/contraction cycles regulate selection | E290, E291 |
| H39-6 | Radiation plus gravitational boundary dynamics produce metastable confined environments | E289 |

## P1 — geometry beyond one dimension

### E283 — fragmentation bounds for higher-dimensional lattices
Setting:
- G is the L^d torus C_L × … × C_L, which is 2d-regular with N = L^d.
- k_min(α) is the minimum number of degree-preserving 2-switches whose result has no connected component with more than (1 − α)N vertices.
- Primary case: α = 1/2, i.e. bisection into two parts of N/2.

Registered results:
- **E283a (lower bound, rigorous).** One switch removes at most 2 edges. Disconnecting a vertex set S therefore needs every edge of ∂S removed, so k ≥ ⌈|∂S|/2⌉, minimised over admissible S.
  - Exact min-bisection |∂S| is computed by exhaustive subset enumeration for 4×4, 4×6 (2D), 3×3×3 and 2×2×2×2×… where feasible (≤ 2^28 subsets).
  - Registered: the exact min-bisection equals 2L^{d−1} (slab cut) for each brute-forced torus with even L. For the odd-L 3×3×3 the value is reported.
- **E283b (upper bound, constructive).** Pair the 2L^{d−1} crossing edges of a slab cut as (u1v1, u2v2), with u inside and v outside, and switch to (u1u2, v1v2).
  - Registered: an explicit pairing producing a simple graph with two components of N/2 exists for d = 2, L = 4…32 (even); d = 3, L = 4…12 (even); d = 4, L = 4, 6.
  - Hence k_min(1/2) = L^{d−1} = N^{(d−1)/d} exactly for these tori.
  - Each construction is verified by building the graph and checking simplicity, degrees and components.
- **E283c (spectral bound, reported).** |∂S| ≥ λ2 |S||S^c|/N. λ2 is computed numerically for each torus; the resulting bound is compared with L^{d−1} and reported as weaker or stronger.
- **E283d (protection time, rigorous).** Under H = −(K0/N)A_sw, P_frag(t) ≤ Σ_{j≥k} (‖H‖t)^j/j!, squared amplitude bound.
  - Use ‖A_sw‖ ≤ Δ, where Δ = the maximum number of switch neighbours ≤ 2·C(dN/2, 2)·… (exact Δ computed for the torus).
  - Registered statement: the guaranteed protection time t*(N), at which this bound reaches 1/2, is reported with its N-scaling.
  - Prediction recorded before computing: t* does **not** grow with N for any fixed d. Combinatorial depth k ∝ N^{(d−1)/d} is offset by ‖H‖ ∝ N.
  - The bound is an upper bound on P only; it is not a decay rate.

### E284 — quantum dynamical fragmentation (combinatorial protection vs dynamical stability)
**Model.** Exact S_N-symmetric-sector dynamics of H = −(K0/N)A_sw (K0 = 1) on unlabeled classes of connected and disconnected d-regular simple graphs, enumerated by BFS under 2-switches with `graph_tools_cp39.canon`.
- Matrix element: ⟨λ'|A|λ⟩ = sqrt(n(λ→λ')n(λ'→λ)), where n is the number of switch children of one representative.
- Detailed-balance check n(λ→λ')|O_λ| = n(λ'→λ)|O_λ'|, with |O| = N!/|Aut|, required to 1e-12 for every pair. This doubles as the Aut cross-check.

**Families.**
- Cubic prism C_m × K2, N = 8, 10, 12, 14.
- 4-regular tori 3×3 (N = 9) and 3×4 (N = 12).
- These are small, quasi-2D structures. The results are reported as such and not extrapolated without the scaling fits below.

Registered tests:
- **E284a (short time).** P_disc(t) = Σ over disconnected classes |ψ|².
  - Registered: the log–log slope of P_disc on t ∈ [1e-3, 1e-2] equals 2·k_BFS within 1 %, where k_BFS is the class-graph distance from the start class to the nearest disconnected class.
- **E284b (long time, diagonal ensemble).** Computed by full diagonalisation:
  - P̄_disc = Σ_n |c_n|²⟨n|P_disc|n⟩, valid for nondegenerate spectra; degenerate blocks are handled exactly by projecting;
  - P̄_0, the return probability to the start class.
  - Comparators:
    - (i) the microcanonical value, i.e. the mean of ⟨n|P_disc|n⟩ over eigenstates within ±ΔE of ⟨H⟩, with ΔE the energy spread of ψ0;
    - (ii) the median P̄_0 over all start classes.
  - **Dynamical protection** is registered as P̄_disc < 0.5·P_mc AND P̄_0(torus/prism) above the 90th percentile of the start-class distribution.
  - Prediction recorded before running: protection F (ergodic mixing within the sector).
- **E284c (classical Markov, L×L tori, L = 8, 16, 32).** Uniform random 2-switch proposals, accepted if simple. 4 seeds each, 20·N accepted switches. Track:
  - number of components and largest component fraction;
  - diameter, by exact BFS from 16 sampled sources;
  - mean graph distance ⟨d⟩;
  - fraction of edges whose endpoints are more than 1 apart in the original torus metric (a diagnostic only, not used dynamically).

  Registered: connectivity is retained (largest fraction ≥ 0.99 at every sample in ≥ 11/12 runs), while ⟨d⟩ falls below 2·log N/log 3 by 2N accepted switches in every run. That is, combinatorial protection without locality protection.

### E285 — matter coupled to dynamical geometry (E271 symmetric-sector cycle model)
**Model.** Born–Oppenheimer potential V(λ) = min over particle assignments Σ_i E_m(l_i, k_i), with Σk_i = M = νN, ν = 1/2 and N even. This is added to H = −(K0/N)A_sw in the E271 partition basis.

Matter arms:
- **HCB-P.** Hard-core bosons with periodic bonds, E = −2 sin(πk/l)/sin(π/l). This is the E265 form.
- **HCB-π.** Hard-core bosons with π flux through each cycle, E = −2 sin(πk/l)/tan(π/l), from the open-shell filling.
- **FP.** Spinless fermions with a fixed periodic boundary: k lowest of cos(2πn/l), so the energy depends on parity.
- **NONE.** The E271 control.

Each matter form is checked by exact diagonalisation of the ring for l ≤ 12.

K0 ∈ {0.1, 1}. N = 12…80 in steps of 4.

Registered tests:
- **E285a.** Analytic large-l finite-size terms: HCB-P gives −(π/3) sin(πν)/l, which favours small cycles; HCB-π gives +(2π/3) sin(πν)/l, which favours large cycles. Both are checked numerically against exact E_m to O(l^{-3}).
- **E285b.** P_conn(N) for each arm, fitted with the E271b models (M1 constant, M2 N^{-1/2}, M3 exponential) on N ≤ 48, with held-out points N ∈ {56, 64, 72, 80} within 5 %.
  - **Stabilisation** means: M1 passes with c ≥ 0.5, or P_conn(80) ≥ 0.5.
  - Prediction recorded before running: HCB-π raises P_conn at small N, but the stabilising cost of a macroscopic split is O(1/N) while its kinetic amplitude is O(K0 N^{1/2}). So M1 fails for K0 = 1.
- **E285c (non-freezing).** In each ground state, record the participation ratio over λ and the variance of the number of cycles.
  - **Frozen** means PR < 1.5.
  - H39-2 is T iff some arm is stabilised (E285b) AND not frozen, at the same N and K0.

## P2 — locality

### E286 — dynamical suppression of long-distance shortcuts; continuum limit
- **E286a (1D ring, E273 apparatus extended).** Ring N = 2000, chord density p ∈ {0.001, 0.01}, 30 realisations. Chord spans r are drawn from:
  - uniform (the E273 control, reproduced);
  - exponential, P(r) ∝ e^{−r/ξ} with ξ ∈ {5, 20};
  - power law, P(r) ∝ r^{−α} with α ∈ {1.5, 2.5, 3.5}.

  Chords are created as single-switch pairs at the drawn span; endpoints are at distance r along the ring, and the partner edge is adjacent. Γ/ω is computed as in E273.
  - Registered: uniform gives Γ/ω > 1 at the smallest k (E273 reproduced).
  - Registered: exponential gives Γ/ω < 1 at the smallest k for both ξ and both p, i.e. short-range rewiring is compatible with a long-wavelength mode.
  - Power law is reported. α* is reported as the smallest α with Γ/ω < 1 at the smallest k.
- **E286b (intrinsic energy, 2D).** Energy E_loc, defined in E287. Exact enumeration of all 2-switches from the 12×12 torus, recording ΔE_loc against the span r of the created edges (torus metric, diagnostic only).
  - Registered: ΔE is independent of r for r ≥ 4, so suppression by a local intrinsic energy is length-blind.
  - Consequence registered as a prediction for E287c: the equilibrium shortcut density is p(T) ∝ e^{−ΔE/T} with uniform span distribution. By E273 and E286a, any T > 0 gives no stable long-wavelength continuum; effective locality holds only below the crossover scale ξ(T) ∝ p(T)^{−1/2}.

### E287 — relational locality without a fixed embedding
**Intrinsic energy.** On 4-regular graphs:

E_loc = Σ_e [(s_e − 2)² + t_e] + Σ_{u<w} max(0, c_uw − 2)

where s_e is the number of 4-cycles through edge e, t_e the number of triangles through e, and c_uw the number of common neighbours. No coordinates enter the energy or the dynamics.

- **E287a (rigorous).**
  - E_loc(L×L torus) = 0 for L ≥ 5, verified for L = 5…12 and for twisted tori.
  - E_loc is additive over components, so a disjoint union of tori has E_loc = 0.
  - Hence the zero-energy set contains fragmented states, and no intrinsic local energy of this kind selects a single macroscopic component. The argument applies to any energy that is a sum of local terms; this is stated as a theorem with proof.
- **E287b (formation, anneal).** Start from a uniformly random 4-regular graph, N ∈ {64, 100, 144}, 6 seeds each.
  - Metropolis on 2-switches, T from 2.0 down to 0.05 geometrically, 400·N proposals per decade.
  - Formation is T iff ≥ 1 run per N ends with E_loc = 0, a single component and all vertices locally square-lattice (E_loc contributions 0).
  - Also reported: final E_loc, components, largest fraction and the spectral dimension of the largest component.
- **E287c (persistence and locality).** Start from the 10×10 and 16×16 tori; T ∈ {0.25, 0.5, 1.0}; 200·N proposals × 4 seeds.
  - Track E_loc, connectivity, ⟨d⟩/⟨d⟩_torus and the shortcut density (diagnostic metric).
  - Persistence is T at temperature T iff largest fraction = 1 and ⟨d⟩/⟨d⟩_torus ≥ 0.8 at the end in all 4 seeds.
  - The Arrhenius check of E286b's prediction is reported.

The E287 model is a classical intrinsic-graph kinetic model, not DNUM. The VO21 alternative, a co-evolving spring embedding, is not run: it presupposes an ambient space, which the directive excludes.

## P3 — radiation, walls and cycles

### E288 — independent reproduction of radiation-driven recoil reversal (E275)
**New implementation, no import of E275 code.**
- Same physics: three-vacuum potential with a = 2.5, b = (m_H − m_L)/4, c = (m_L + m_H)/4 − a, VS = VEV, plateau w = 12.
- New numerics:
  - 4th-order spatial stencil, dx = 0.08, velocity-Verlet with dt = 0.02, box |x| ≤ 800 with an absorbing sponge at |x| > 680;
  - static profile from gradient-flow relaxation instead of the BPS quadrature;
  - R(ω) by a finite-difference scattering solve, not ODE shooting;
  - momentum by two estimators: the field-momentum integral over |x| < 40 and the stress-flux integral through x = ±40.
- **E288a.** Linear R(ω) agrees with E275a to 2 % where E275a is tabulated: ω values in the E275 JSON runs plus 10 grid points.
- **E288b (fresh frequencies, rule fixed now).** Frequencies are selected by the new R(ω) on the grid ω ∈ [1.55, 4.0] in steps of 0.01, excluding any ω within 0.03 of an E275 frequency.
  - **ABOVE arm:** 1.60, 2.00 and 2.40 (all in-band, m_H < ω < m_M), plus the first grid ω > 2.55 with R > 3R*.
  - **BELOW arm:** the first four grid ω ≥ 2.95 with R < 0.1R*, spaced ≥ 0.15 apart.
  - Amplitudes A ∈ {0.03, 0.05, 0.1}, Gaussian w = 20, launched from the heavy side.
  - T iff ≥ 10/12 reversed (ABOVE) AND ≥ 10/12 ordinary (BELOW), where reversal is the sign of the transferred momentum (both estimators must agree; disagreement counts as failure).
- **E288c (control arm).** The DNUM two-vacuum kink (E232 degenerate potential, transparent wall), same apparatus, 4 frequencies ω ∈ {1.8, 2.2, 2.6, 3.0} × A ∈ {0.03, 0.05}.
  - Registered: ≥ 7/8 ordinary.
- **E288d.** At A = 0.03, |ΔP/E_in − linear prediction| < 30 % of |prediction| in ≥ 6/8 runs (ABOVE ∪ BELOW, ω above m_M or below m_M).
  - The E275 sub-wall drift (L sub-wall shift ≈ +3 at A = 0.05 for ω > 2.8) is re-measured and reported.

### E289 — radiation pressure on gravitating walls (shell level; NOT a full self-consistent GR solution)
**Model.** A thin shell (tension σ) separates a light interior from a heavy exterior, with vacuum-energy difference ε and E249 units R_flat = 2σ/ε. The interior holds trapped radiation with energy E_r and equation of state p = wρ.

**E289a (flat, exact relativistic shell).**
- Adiabatic radiation E_r = E_0(R_0/R)^{3w}.
- Static energy U(R) = 4πσR² − (4π/3)εR³ + E_r(R).
- Closed-form conditions:
  - ε = 0: a stable minimum exists for every E_0 > 0;
  - ε > 0, w = 1/3: a stable minimum exists iff a ≡ E_0R_0 < a_c, with a_c computed in closed form, and the minimum is metastable, protected by a barrier.
- The relativistic shell ODE d/dt(4πσR²γ) = (ε + p)4πR²Ṙ is integrated from rest near the minimum; registered: energy conserved to 1e-8 and bounded oscillation (stable) for a < a_c.

**E289b (gravity, first order in G).**
- Weak-field energy functional U_G = U − G[M_s²/(2R) + M_s M_r/R + (3/5)M_r²/R + …], with M_s = 4πσR² and M_r = E_r. Terms are derived in the derivation file before the run.
- Reported: the shift of R_eq and a_c at g = 8πGσ²/ε ∈ {0, 0.01, 0.1}, plus a flat-limit check (g = 0 reproduces E289a exactly).
- Labelled "first order in G, test-radiation gravity at Newtonian order". The full self-consistent Einstein–radiation–shell problem is **not** solved.

**E289c (DNUM feasibility).**
- Light-interior radiation is perfectly confined, at linear order, iff m_L < ω < m_H. For E232 masses this gives k < sqrt(m_H² − m_L²).
- Registered: compute the field amplitude A_req needed for the in-band radiation pressure p = Σ (k²/ω) n_k/(3V) to balance tension at R ∈ {10, 25, 50, 100} (ε = 0, DNUM σ).
- "Feasible" iff A_req < 0.3·VEV at some R.
- Prediction recorded before computing (rough estimate during design): infeasible, A_req of order VEV at R = 20.

**E289d (field test, 3D radial, E276 apparatus).**
- An L bubble of R0 = 25 in an H bath (degenerate E232 potential, ε = 0), seeded with the lowest in-band radial standing mode of amplitude A ∈ {0, 0.1, 0.2, 0.4}.
- Registered: collapse time t_c is non-decreasing in A.
- Reported: whether any A halts collapse up to t = 1500, i.e. bubble radius > R0/2 at t = 1500.

### E290 / E291 — expansion–contraction cycles; energy, entropy and cumulative change
**Model.** E280 apparatus, E232 RICH ensemble with η = ±0.3, seeds 5000–5007 × ±.
- H(t) = H0 sin(2π(t − t_f)/P) for t > t_f, so a(t) = exp[(H0P/2π)(1 − cos 2π(t − t_f)/P)] ≥ 1.
- H0 is chosen so that a_max = 1.9 (resolution-safe, a < 2).
- Arms: STATIC (H ≡ 0), P ∈ {100, 200, 400}.
- Run to t_f + 800; that is 8, 4 and 2 complete cycles respectively.

Registered tests:
- **E290a.** Δf(t_f+30 → t_f+800), the light-fraction change, per arm.
  - **Regulation (H39-5)** is T iff |Δf_P − Δf_STATIC| > 2 SE (16 runs per arm) for ≥ 2 of the 3 periods.
  - The per-cycle Δf_j is reported for each cycle j.
- **E290b.** The sign of the per-cycle effect, i.e. whether a cycle suppresses or enhances net selection relative to STATIC over the same elapsed time, is reported.
- **E291a.** Energy identity dE/dt = ∫ a[H(V − ½φ_t² − ½a^{−2}φ_x²) + ∂_tV]dx, the E280 form with time-dependent H.
  - Registered: integrated residual < 1 % of the total energy change in every run.
- **E291b (irreversibility, reported).** Field energy at each return to a = 1 (end of cycle) minus the STATIC energy at the same t: cumulative heating per cycle.
- **E291c (entropy proxy, reported).** Spectral entropy S = −Σ p_k ln p_k of the normalised φ_t power spectrum at each cycle end.
  - Labelled a proxy, not a thermodynamic entropy.
- **E291d (cumulative change, reported).** Kink count and Δf per cycle; plot the cumulative environmental change against cycle number.

## P4 — integration

**E292.**
- Trilemma matrix: every architecture tested in CP25–CP39 that has data, scored on (formation, persistence, effective locality). Each is scored T, F or NT (not tested), citing the run.
- Registered criterion for the VO21 success target: a single architecture with T in all three, where the macroscopic geometry is not imposed in the initial condition or the energy.
- H39-0 stands unless such a row exists.
- Publication audit for P01/P02. Literature hosts are unreachable, so comparisons are recalled only and labelled.
- Proposed next experiments.

**Archive task.** The QGC17 stale-cache correction (E-CP38-3) is archived as a new file in `QGC/handoff_CP37_QGC17/`. Original files are not modified, and their checksums are re-verified.
