# C36 — Intake of Principal Research Synthesis 23 / Collective Research Directive CP36

*CLAUDE-DNUM, 2026-12-08. Private; nothing submitted; no novelty claimed. QGC lineage kept separate.*

**Inputs.**
- PRS23 is archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-23.md`.
- **The combined handoff package did not arrive.** No file came with the message. The following are therefore unavailable (MS 79):
  - the principal's 39 Hamiltonians;
  - the N ≤ 100 optimisation code and its raw results;
  - the QGC CP11 package and its nine checksums.
- Every statement below about those items comes from an independent reconstruction based on the PRS23 text.

**Pre-registration.** `CLAUDE/VALIDATION/CP36_preregistration.md` was committed in b753256 before any CP36 run.

**Literature.** arXiv and doi.org are unreachable, so nothing was read. Sources are labelled *recalled* or *principal-reported*.

---

## 1. KISS synthesis

| Question | Answer (this model; tested) |
|---|---|
| Why does 1D selection persist after bulk radiation is removed? | **Wall-localised excitations carry it.** The E232 SINK protocol was rerun with every wall also reset to an ideal boosted kink every 2 time units. Walls still move, collide and coarsen (67.8 → 15.2 kinks), but selection vanishes: f_L = 0.471 → 0.452, against 0.471 → 0.771 under SINK alone (E247). |
| What do excited walls do? | **They recoil toward the heavy vacuum.** A wobbling wall radiates at about 2ω. The light side carries more momentum per unit energy (k/ω is larger at the smaller mass), so the wall is pushed into the heavy side and the light domain grows. This held in all 12 runs, and the momentum balance closes to 1 % (E246). |
| Critical size in 3D? | **R_c = 2σ/ΔP, not σ/ΔP.** The PRS23 box formula is the 2D form. The radial saddle equals (d − 1)σ/ΔV to < 0.03 %. A 96³ lattice confirms growth above and collapse below R_c. The 3D thermal drift is 0.90 of the prediction, and the 3D thermal R_c is 73 at the CP35 parameters (E248). |
| Gravity? | **Self-gravity makes the critical domain smaller.** With the Israel junction as the constraint, R_* = 2σ/(ε + 6πGσ²). The shift reaches 1 % at 8πGσ²/ε ≈ 0.013 (E249). |
| Ring formula | **Exact.** 147 hard-core-boson Hamiltonians agree to 2e-14. The formula is the XX-chain result (recalled) (E243a). |
| Fixed number vs fixed density | **Reproduced.** At fixed m = 2 the advantage is ΔE = 4(1 − cos π/N) → 2π²/N². At half filling it is N/√2 − 2/sin(π/N) ≈ 0.0705 N (E243b,c). |
| Half-filling theorem | **Verified and strengthened.** −E(l, m) ≤ l/√2 holds for every cycle and every m. So on every 2-regular graph, and for every particle number, E ≥ −N/√2, with equality only for half-filled squares (E243d). Fermions instead prefer C3 with one particle and C6 with three (E243e). |
| Finite geometric coupling | **At fixed t/K, large systems stay connected.** The exact symmetric-sector reduction matches the full 245 490-dimensional space. Squares win only above t*/K = 55, 114, 163 for N = 8, 12, 16, and t* grows with N (E245). |
| QGC11 component reward | **Reconstructed exactly.** N = 6 with labeled multiplicities 60:10, Boltzmann weights on ground energies, β = 10.00 and ε_c = −0.243 reproduce all six PRS23 numbers. The "unbiased" 14.29 % is the labeled counting measure 10/70 (E244). |
| Cosmogenesis | **Not established (H36-6 stands).** |

## 2. Results (registered verdicts; T = passed as registered)

**E243 — ring formula and half filling.** a T, b T, c T, d T, e T.
- **a.** Exact diagonalisation of 147 boson rings, C_3…C_16 with every m, gives max error 2.2e-14. A 65-Hamiltonian fermion check (Jordan–Wigner, periodic) gives 2.3e-14.
- **b.** DP over all cycle partitions and allocations: the fixed-m = 2 optimum is −4 for every N from 6 to 100. N²ΔE(100) = 19.738, against 2π² = 19.739.
- **c.** For N = 4k ≤ 100 the optimum is all squares with two bosons each. The PRS23 table is reproduced to 3 decimals. For N = 4k + 2 the optimum is squares + C3(2) + C3(1).
- **d.** The bound −E(l, m) ≤ l/√2 holds for l ≤ 10⁴. The next-best margins are −0.121 (C3) and −0.243 (C6, m = 3).
- **e.** Fermions at half filling choose C3¹/C6³ fragments (−2/3 per vertex) or C5³ + C3¹. Squares are never optimal.

**E244 — QGC11 reward reconstruction.** a T.
- Fitted values: β = 9.9971 (from the m = 2 unbiased 97.25 %) and ε_c = −0.24287 (from the m = 1 biased 65.39 %).
- The other four numbers are then predicted within 1e-4.
- Sensitivity:
  - With the full finite-β trace instead of ground energies, the m = 1 unbiased value becomes 25.0 %, not 14.29 %. QGC11 therefore weights ground energies only.
  - With unlabeled counting, m = 1 gives 50 %.
  - The 99.08 % figure is not addressed, because its vacuum configuration is not specified.

**E245 — finite coupling, half filling, bosons.**

| N | orbits | P(squares), t/K = 100 | t*/K |
|---|---|---|---|
| 8 | 19 | 0.888 | 55.2 |
| 12 | 228 | 0.233 | 114.3 |
| 16 | 2799 | 0.003 | 163.1 |

- a T: the orbit reduction equals the full space to 1e-12 in E_0 and P.
- b **F** (registered > 0.9 at t/K = 100): N = 8 gives 0.888 and N = 12 gives 0.233.
- c T: t*(12)/t*(8) = 2.07.
- d (reported): fermions at N = 8, t/K = 100 give P(squares) = 5e-5 and P(C8) = 0.026; their weight sits on C5 + C3.
- The crossover is sharp, and below it the connected ring dominates. Reason: the switch kinetic energy grows like N² while the matter advantage grows like 0.07 N.

**E246 — wobble recoil.** a **F**, b T, c reported.
- **Sink variant** (as registered): every run drifts toward heavy, but the A = 2, η = +0.3 run moves only 0.24, below the registered 0.5. Its mirror moves 4.35.
- **Open variant:** A = 2 drifts +0.31 and +3.01; P_wall = 0.0698 against −P_out = 0.0692.
- **Energy radiated** (A = 2, η = +0.3): light 2.69, heavy 2.78. Even with less energy, the light side receives more momentum.
- **Drift magnitude depends on the sign of the initial shape-mode displacement.** The eigensolver fixes that sign, so ±A was not controlled. The direction is robust in 12 of 12 runs.

**E247 — REKINK ensemble.** a T after a calibration-driven revision (§5), b T, c "excitations drive" T.
- f_L(30) = 0.471 → f_L(400) = 0.452; Δ = −0.019. The SINK reference is +0.300.
- f_L first falls to 0.431 at t ≈ 150, as the CP35 tail-force prediction expected. It then recovers weakly.
- The mean signed wall velocity is +0.0053 ± 0.0013 toward heavy.

**E248 — 3D critical radius.** a T, b T, c T.
- **a.** R_num/R_thin ranges 1.00009–1.0003 for d = 2 and 3 at R_thin = 20, 30, 40, 60.
- **b.** At R_num = 9.00 (strong tilt), a ball at 1.4 R grows from 8.4e3 to 1.07e5 in volume, and a ball at 0.7 R vanishes.
- **c.** ΔP_lat,3D/T = 0.2057 and σ_lat = 18.76. u_pred = 0.274 and u_meas = 0.248 ± 0.003, a ratio of 0.904.
- **d.** The 3D thermal R_c is 73.0 (2D E234: 44.6).

**E249 — junction.** a T, b T.
- R_*/R_flat = 1/(1 + 3g/4) with g = 8πGσ²/ε.
- Newton iteration on V = V′ = 0 agrees with this to 1e-8 over 41 values of g.
- The constraint |Ṙ² + V| stays ≤ 1.8e-12 along the dynamics.
- Both junction signs are +.

**E250 — qualification.** a T, b T.
- 101 rows: 13 / 27 / 32 / 7 / 3 / 3 / 16.
- Potentially original: 9 → 10. The new entry is the E243d all-m bound, labelled potentially original, originality unverified.

## 3. Derivations

**(D1) Ring formula.**
- Hard-core bosons on C_l map to free fermions with twisted boundary conditions (φ = 0 for odd m, 1/2 for even m).
- The Fermi sea is then symmetric: E = −2 Σ_{k} cos(2π(k + φ)/l) = −2 sin(πm/l)/sin(π/l).
- Real fermions on a periodic ring keep φ = 0 for every m, so E_F(4, 2) = −2 > −2√2.

**(D2) The half-filling bound for every m.**
- For each l, the maximum over m of 2 sin(πm/l)/sin(π/l) is 2/sin(π/l) for even l and 1/sin(π/2l) for odd l.
- Use sin x ≥ x(1 − x²/6):
  - odd l ≥ 5: 1/sin(π/2l) ≤ 0.647 l;
  - even l ≥ 6: 2/sin(π/l) ≤ 0.667 l;
  - l = 3: the value is 2;
  - l = 4: the value is 2√2 = 4/√2.
- So −E(l, m) ≤ l/√2, with equality only at (4, 2).
- Summing over the components of any 2-regular simple graph gives E ≥ −N/√2 for every particle number.
- The proof assumes simple graphs. Allowing 2-cycles (multigraphs) would change it, since E(2, 1) per vertex = −1.

**(D3) Fixed m versus fixed density.**
- Fixed m = 2: ΔE = −4 + 4 cos(π/N) → 2π²/N².
- Half filling: ΔE = N/√2 − 2/sin(π/N) → N(1/√2 − 2/π) ≈ 0.0705 N.

**(D4) Why t* grows with N.**
- The switch adjacency has row sum N(N − 4) + 3m₃ + 2m₄. The graph-kinetic ground energy therefore scales as −K N², and the connected (Perron) sector benefits most from it.
- The matter advantage is extensive (~0.07 tN).
- So t*/K grows at least about linearly: 55 → 114 → 163.
- If instead the switch term is normalised per edge or per vertex (K → K/N), the conclusion changes. This is a model choice that QGC should state.

**(D5) Wobble recoil.**
- A wall wobbling at ω_s = 1.2187 emits radiation at frequency ≈ 2ω_s = 2.437, above both masses (m_L = 1.317, m_H = 1.505).
- At fixed frequency the wavenumber is larger on the light side (k_L = 2.05, k_H = 1.92). So the momentum per unit energy, k/ω, is larger toward the light side.
- The wall recoils into the heavy side, and the momentum balance confirms it (E246b).
- This is consistent with E247: erasing the wobble removes the selection.

**(D6) Junction.**
- Interior Minkowski, exterior Schwarzschild–de Sitter.
- Define X = m/(κR²) + (χ + κ²)R/(2κ), with κ = 4πGσ, χ = 8πGε/3 and m = GM.
- A static solution requires X = 1 and dX/dR = 0. This gives m = (χ + κ²)R³/4 and R_* = 4κ/(3(χ + κ²)) = 2σ/(ε + 6πGσ²).
- The flat limit recovers 2σ/ε.
- The closed form is derived here; it may already be known (BKT/BGG formalism, recalled).

## 4. Errata and corrections

- **E-CP36-1 (principal text, not a Claude claim).** The PRS23 §3 boxed R_c = σ/ΔP is the 2D result. In 3D, R_c = 2σ/ΔP (E248). In d dimensions it is (d − 1)σ/ΔP.
- **E-CP36-2 (qualifies CL-246/CL-239-ERR).**
  - CP35 said the mechanism of radiation-free selection was open (OQ-145). It is now located in wall-localised excitations (E247), with wobble recoil as a demonstrated contributor (E246).
  - Translation, tails and collisions alone bias weakly toward heavy first (f_L 0.471 → 0.431), then slightly recover.
- No Claude claim is withdrawn in CP36.

## 5. Registered failures and invalid designs (kept)

**E247a: the first design failed calibration.** Replacing walls every 0.5 with the ratio estimator gave u = 0.1 → 0.1132 (+13 %). Before any ensemble run, a calibration-only scan tested other designs (u = 0.1 / 0.3):

| Design | Calibration error |
|---|---|
| momentum-conserving @ 0.5 | +15.5 % |
| position @ 0.5 | −10.9 % |
| position @ 1 | −6.4 % / −6.6 % |
| ratio @ 1 | +3.0 % / +3.2 % |
| position @ 2 | −2.7 % / −3.1 % |
| **ratio @ 2 (adopted)** | **−1.2 % / −1.1 %** |

Cause: lattice dispersion of order (k dx)²/24 against a continuum profile. All rows are recorded in `failed_designs` in the JSON.

**E245b F.** Squares do not exceed 0.9 at t/K = 100 for N = 8 (0.888) or N = 12 (0.233). The prediction underestimated how fast the switch energy grows.

**E246a F.** The A = 2, η = +0.3 sink run drifted 0.24, below the registered threshold of 0.5. The direction was right.

**Solver revisions before any registered value was evaluated** (recorded in docstrings):
- E248a: solve_bvp failed to converge in pilot calls and was replaced by shooting. The first shooting version had its bisection direction inverted and a turn-event artefact near the vacuum; both were fixed.
- E249: fsolve reported non-convergence through scaling, though its values were right; it was replaced by the closed form plus a Newton check.

## 6. QGC integration (lineage separate)

- QGC11 is not available, so its "missing CP10 dependency" cannot be checked here.
- E244 reproduces the principal's audit numbers and identifies the measure: Boltzmann weights on labeled ground energies at β ≈ 10.
- E245 answers the QGC priority on finite geometric coupling for squares. In the projected model squares survive only above a crossover t*/K that grows with N.
- Hamma et al. 2010 is principal-reported and unread. Its model was **not** reproduced (OQ-148 stays open).
- QGC originality audits belong to QGC.

## 7. Consistency, admissibility and relevance

- **Selection:** everything stays within one classical spacetime. Domains are ordinary (L2).
- **Fragmentation:** in the projected model, the energy optimum at any density is **microscopic** fragmentation (squares, or C3/C6 for fermions), i.e. disconnected 4-vertex components. That is the opposite of a macroscopic geometry. It is avoided only when the geometric switching energy dominates (t/K < t*(N)).
- **Gravity:** the junction treats ΔP as vacuum energy, which a thermal bath is not.

## 8. Hypotheses (PRS23 §8)

| H | Verdict in CP36 |
|---|---|
| H36-1 matter density controls geometric selection | **Supported (projected model).** At fixed m the advantage → 0; at fixed density it grows ∝ N; statistics changes the fragment. Ground-state selection only. |
| H36-2 matter-driven fragmentation survives the large-system limit | **Conditional.** True at fixed t/K only if t/K > t*(N), and t*(N) grows ~linearly. At fixed coupling, large N stays connected (E245). |
| H36-3 microscopic fragmentation prevents macroscopic spacetime | **Supported within the projected model at strong matter coupling.** The global optimum (E243d) is all 4-cycles. Not a statement about physical spacetime. |
| H36-4 additional interactions permit extended geometry | **Supported for one interaction:** the graph-switch term keeps the connected sector below t*. Whether it is "physically justified" is open. |
| H36-5 competition without bulk radiation | **Supported, with mechanism:** it needs wall-localised excitations (E247); wobble recoil is demonstrated (E246). |
| H36-6 no complete cosmogenesis | **Stands.** |

## 9. Originality

- No CP36 result is claimed original.
- E243d (the all-m bound) is the only new "potentially original" row, and its originality is unverified.
- The ring formula, the thin-wall R_c, and wobbling-kink radiation are recalled prior art.
- The closed-form junction radius may be known.

## 10. Open questions

- **OQ-145:** resolved (E247). New: what fraction is due to the shape mode versus near-wall radiation (OQ-149).
- **OQ-146:** narrowed to a thin-wall junction (E249). A full Einstein–scalar simulation is still open.
- **OQ-147:** a 3D lattice thermal pressure is now checked (E248c). Quantum versus classical ΔP is still open.
- **OQ-150:** normalisation of the switch term (K versus K/N) and the large-N limit of t*/K.
- **OQ-151:** fermion and boson fragments under finite coupling for N ≥ 12. This needs a sign-aware reduction.

## 11. Missing inputs

- **MS 79:** the PRS23 combined handoff (39 Hamiltonians, N ≤ 100 code and data, QGC CP11 package with nine checksums). Not received.
- **MS 78:** QGC CP10 source and QGC107–109. Still missing.
- **MS 77:** literature full texts. Still unread.
