# CLAUDE-DNUM CP36 — pre-registration (written 2026-12-07, before any CP36 run; committed before execution)

Directive: Principal Research Synthesis 23 / Collective Research Directive CP36 (archived `PRINCIPAL/DNUM-Principal-Research-Checkpoint-23.md`).
The combined handoff package named in PRS23 did **not** arrive. The principal's 39 Hamiltonians, the N ≤ 100 optimisation code and
the QGC CP11 package are unavailable; every check below is an independent reconstruction from the PRS23 text.

Hypotheses (PRS23 §8, numbered H36-1 … H36-6) and the experiments that bear on them:

| H | Statement | Experiments |
|---|---|---|
| H36-1 | Matter density controls geometric selection | E243, E245 |
| H36-2 | Matter-driven fragmentation survives the large-system limit | E243, E245 |
| H36-3 | Microscopic fragmentation prevents macroscopic spacetime emergence | E243, E245 (projected model only) |
| H36-4 | Additional physically justified interactions permit stable extended geometry | E245 (graph-switch term as the extra interaction) |
| H36-5 | Environmental competition can occur independently of bulk radiation | E246, E247 |
| H36-6 | None of the tested systems establishes complete physical cosmogenesis | standing; not testable by one run |

Convention: verdicts T/F as registered; post hoc analyses are labelled and never overwrite a registered verdict.

## E243 — ring formula and half-filling theorem (principal PRS23 §4)
Model: hard-core bosons, hopping −t Σ_edges (b_i† b_j + h.c.), t = 1, on a disjoint union of simple cycles (each length ≥ 3).
- E243a  Exact diagonalisation on C_N, N = 3…16, every m: E_0 = −2 sin(πm/N)/sin(π/N) to < 1e-10 (all 0 ≤ m ≤ N).
- E243b  Fixed m = 2: minimum over all cycle partitions of N and all allocations (exact DP using E(l, m_l) validated in E243a) is
         −4 for every N ≥ 6, so ΔE = 4(1 − cos π/N) to < 1e-12, N = 6…100; N²ΔE → 2π² (|N²ΔE − 2π²| < 0.01 at N = 100).
- E243c  Half filling: for N = 4k (8…100) the DP minimum is −2√2 k, attained only by all-squares with two bosons each; connected
         values reproduce the PRS23 table to 3 decimals (−5.226, −12.785, −25.491, −63.672 / −5.657, −14.142, −28.284, −70.711).
- E243d  Proof check (analytic, numerical certificate): −E(l, m) ≤ l/√2 for every l ≥ 3, 0 ≤ m ≤ l, equality only at (4, 2).
         If true, all-squares-half-filled is the global minimum over geometry AND particle number. F if any (l ≤ 10⁴, m) violates.
- E243e  Statistics: spinless fermions (Jordan–Wigner on each cycle) — REPORTED: optimal partition at half filling for N = 8…40.
         Registered prediction: squares are NOT optimal for fermions (E_F(4,2) = −2 > −2√2).

## E244 — QGC11 component-reward audit (principal PRS23 §5; QGC11 code unavailable)
Reconstruction hypothesis: N = 6 geometries counted with labeled multiplicity (C6: 60, 2×C3: 10), Boltzmann weight on the
fixed-graph ground-state hopping energy plus ε_c × (number of components), inverse temperature β.
- E244a  β fitted from the m = 2 unbiased value 97.25 % and ε_c fitted from the m = 1 biased value 65.39 %; the SAME (β, ε_c) then
         predicts m = 2 biased = 99.75 % (± 0.01 %), m = 1 and m = 3 unbiased = 14.29 % (± 0.01 %), m = 3 biased = 65.39 % (± 0.01 %).
         F ⇒ the principal's table is not reproduced by this reconstruction (reported as unresolved, not as a principal error).
- E244b  REPORTED sensitivity: unlabeled counting measure; full matter spectrum (finite-β trace) instead of ground energy;
         β ∈ {1, 3, 10, 30}. The QGC11 99.08 % figure is NOT addressed (its vacuum configuration is not specified in PRS23).

## E245 — finite geometric coupling, half filling (QGC priority, independent check)
Model: E239 projected model H = −K A_switch ⊗ 1 − t Σ_G |G⟩⟨G| ⊗ A_m(G), K = 1, hard-core bosons, m = N/2.
Bosonic H is stoquastic and S_N-symmetric ⇒ ground state in the symmetric sector ⇒ exact reduction to orbits = multisets of binary
bracelets (cycle with occupation pattern up to rotation/reflection); symmetrised matrix √(B_pq B_qp).
- E245a  N = 8: orbit reduction equals the full 3507 × 70 = 245 490-dimensional ground state (E_0 and P(all-squares)) to < 1e-8.
- E245b  t/K = 100: P(all-squares type) > 0.9 for N = 8 and N = 12 (and N = 16 if tractable).
- E245c  Crossover t*/K (P(all-squares) = 0.5) increases with N (switch kinetic energy grows ~N², matter advantage ~0.07 N).
         Registered prediction: t*(12)/t*(8) > 1.5. If t* is N-independent or decreasing, H36-2 gains support at fixed t/K.
- E245d  REPORTED: fermions N = 8, m = 4 (full space): P(all-squares), P(connected) at t/K ∈ {1, 10, 100}.

## E246 — wobbling-wall recoil (mechanism candidate for CP35 residual selection)
Isolated E232 kink (η = ±0.3, b = v, L = 400, dx = 0.1) with its bound shape mode (ω_s from the linearised operator) excited
at amplitude A ∈ {0.5, 1, 2} (field units), radiation absorbed by the E232 bulk sink beyond 10 from the wall.
- E246a  The wall acquires a net drift toward the HEAVY side (the light domain grows) for both signs of η (mirrored), with
         |Δx_wall(t = 300)| > 0.5 for A = 2. F (no drift, |Δx| < 0.1, or drift toward light) ⇒ wobble recoil is not the mechanism.
- E246b  Momentum balance: wall momentum change = −(momentum flux through x = ±25) within 25 % (A = 2).
- E246c  REPORTED: radiated energy split light/heavy side; shape-mode decay time.

## E247 — REKINK ensemble: remove ALL wall-localised excitations (decisive for H36-5 mechanism)
E232 SINK protocol (same seeds 5000–5007, ±η, L = 2000, dx = 0.1, τ_Q = 32, start t_f' + 30) plus, every 0.5: each wall whose
nearest neighbour wall is > 16 away is replaced within |x − x_w| < 6 (cos² taper to 8) by the ideal boosted kink with the
same position and velocity u = −∫s_t s_x / ∫s_x² (exact for a boosted kink). Removes shape-mode excitation and near-wall
radiation; keeps wall translation, tail forces, collisions.
- E247a  Calibration: an isolated kink boosted to u = 0.1 keeps u within 2 % over t = 200 under REKINK.
- E247b  Coarsening still occurs: kinks(400) < 0.8 kinks(30).
- E247c  DECISIVE: if wall-localised excitations (incl. wobble recoil) drive the CP35 residual selection then
         Δf_L = f_L(400) − f_L(30) < 0.15 (half of SINK's +0.30). If instead Δf_L > 0.20 (with E247b T), wall excitations are not
         necessary: the residual is carried by translation/collision/tail dynamics. 0.15–0.20: inconclusive.
- E247d  REPORTED: mean signed wall velocity (+ = toward heavy) between collisions; annihilated-domain census (light vs heavy).

## E248 — critical domain size in three dimensions
- E248a  Deterministic thin-wall check: gradient flow s_t = ∇²s − V'(s) in d = 2, 3 (radial, exact Laplacian (d−1)/r ∂_r) with a
         small tilt making ΔV = V(light-side vacuum) − V(heavy) explicit; bisection critical radius R_c^num.
         T if |R_c^num / ((d−1)σ/ΔV) − 1| < 0.10 for both d at R_c ≥ 15 (thin wall). In particular 3D: R_c = 2σ/ΔP, NOT σ/ΔP.
- E248b  Full 3D lattice spot check (96³, dx = 0.5, same tilt, R_c ≈ 8–10): a light ball at 1.4 R_c^num grows and at 0.7 R_c^num
         shrinks.
- E248c  Thermal 3D pressure: planar walls in a 3D slab (Langevin γ = 0.1, OU step, dx = 0.5, 128 × 16 × 16), η = 0.6, T = 2.5:
         |u_meas/u_pred − 1| < 0.3 with u_pred = ΔP_lat,3D/(γσ), ΔP_lat,3D = (T/2)∫_BZ d³k/(2π)³ ln[(m_H² + ω²)/(m_L² + ω²)].
- E248d  REPORTED: 3D thermal R_c = 2σ/ΔP_lat,3D and the quantum-field 3D atlas from E230.

## E249 — gravitational backreaction, constraint-preserving thin wall
Israel junction for a spherical wall (tension σ) between interior de Sitter/flat (ρ_in) and exterior Schwarzschild–(A)dS (ρ_out,
mass M); the junction equation IS the Hamiltonian constraint; dynamics R̈ from V'(R) with the first-order constraint monitored.
The pressure difference is modelled as a vacuum-energy difference ε = ρ_out − ρ_in (stated limitation: a thermal ΔP is not
vacuum energy).
- E249a  Weak-gravity limit: the static (critical) solution R_* → 2σ/ε, |R_*/(2σ/ε) − 1| < 1e-3 at 4πGσR_flat = 1e-4.
- E249b  Constraint preservation: integrating the second-order equation, |Ṙ² + V(R)| stays < 1e-8 over the run.
- E249c  REPORTED: R_*/R_flat vs g = 4πGσ R_flat; threshold g for a 1 % correction.

## E250 — publication qualification update (P02, P03, P01)
- E250a  Every CP36 result gets a qualification row (known / reproduction / potentially original / withdrawn), with literature
         labelled recalled or principal-reported (hosts unreachable). T if no CP36 row is labelled "original".
