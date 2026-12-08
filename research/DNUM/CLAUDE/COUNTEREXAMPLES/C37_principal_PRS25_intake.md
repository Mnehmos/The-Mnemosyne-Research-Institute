# C37 — Intake of Principal Research Synthesis 25 / Verification Order 19

*CLAUDE-DNUM, 2026-12-08. Private; nothing submitted; no novelty claimed. QGC lineage kept separate.*

**Inputs.**
- PRS25 is archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-25.md`. PRS24 was never received.
- **The combined handoff archive did not arrive (MS 80).** The following are unavailable:
  - Principal CP36-A–D;
  - QGC CP11–14;
  - the PRS23 missing materials (MS 79).
- Nothing from those items was reconstructed. Coordination items (E255 with CP36-A/B, E261 with QGC15) were executed on Claude's side only.

**Pre-registration.**
- `CLAUDE/VALIDATION/CP37_preregistration.md` was committed (c64bde0) before any CP37 run.
- E251–E262 were verified unused before execution.

**Literature.** Hosts were re-checked: arxiv.org and journals.aps.org are refused by the proxy. Nothing was read. Sources are *recalled*, *principal-reported* or *internal*.

---

## 1. KISS synthesis

| Question | Answer (this model; tested) |
|---|---|
| Does suppressing squares give a connected geometry? | **No.** At N = 16, t/K = 100: P(all squares) = 0.0029, but P(single cycle) = 0.398. 60 % of the weight is fragmented into 2–3 mid-sized cycles. ⟨largest⟩ = 0.78 N and ⟨#components⟩ = 1.80. Any implication that square suppression means connectivity is **withdrawn** (E251). |
| Is "large systems stay connected" a normalisation artefact? | **Largely, yes.** With the switch term normalised (K0/N), the crossover is t*_B = t*_A/N exactly: 6.90, 9.53, 10.19, and **10.43 at held-out N = 20**. It saturates, so the fragmentation threshold becomes intensive (E252, E254). |
| Adjacency vs Laplacian normalisation? | **The same up to a constant and a bounded term.** H_L = H_A + K0(N − 4) + (K0/N)(3n₃ + 2n₄), and 0 ≤ remainder ≤ K0. Energy densities differ by ≤ K0/N. States differ most near the crossover: fidelity ≥ 0.970, ΔP_sq ≤ 0.198. t*_C is within 15 % of t*_B (E252, E254c). |
| Is the microscopic optimum universal over density? | **No; this corrects C36 §7.** For ρ ≤ 1/3 the optimum is exactly −2m, i.e. each boson alone on a cycle. It is degenerate whenever N − 3m ≥ 2, and the degenerate set includes **extensive rings**. It is unique iff N − 3m ∈ {0, 1}. For ρ ≥ 2/3 it is −2(N − m), and full occupancy gives 0. Only for 1/3 < ρ < 2/3 is the optimum on the C3¹–C4²–C3² hull (E253). |
| Do extensive geometries persist dynamically? | **Partly, as finite-size memory.** Starting from the connected ring at t*_B, the infinite-time connected weight exceeds the ground-state value by +0.42 (N = 12) and +0.30 (N = 16). From all squares there is no excess. No class is exactly conserved (E255). |
| Is the wall shape mode the selection driver? | **Neither necessary nor sufficient.** Selection without the shape mode: Δf = 0.21 ± 0.04. With only the shape mode: 0.10 ± 0.02. Sham: 0.30, which equals E232 SINK. Removing both gives 0.04. The two channels add up: 0.10 + 0.21 ≈ 0.30 (E256). |
| Can admissible radiation reverse selection? | **Not in the tested linear regime.** All 30 incident packets, from either side at η = 0.1, 0.3, 0.6 and ω up to 3, push the wall toward the **heavy** side, so the light domain grows. The wall is almost transparent (R ≤ 0.03). The transmitted wave carries k_L > k_H, and reversal would need R > (k_L − k_H)/(k_L + k_H). **The registered reversal prediction is falsified** (E257). |
| Does it carry to 2D? | **Only partly.** Excitation slows light-disc collapse by 2.3 % and also slows heavy-disc collapse, by 0.7 %. The registered criterion fails (E258). |
| What happens at g = 4? | **The exterior becomes Nariai.** β_out = (1 − g/4)/(1 + 3g/4) changes sign exactly where 27 m²χ = 1: the two exterior horizons merge, and the wall sits on the degenerate horizon. For g > 4 the wall bounds the region on the black-hole side of the exterior static patch. The static solution is always unstable (V'' < 0). The geometry is standard GR classification (recalled) (E259). |
| Gravitating thermal environment? | **Cosmological, not static.** ρ + 3p > 0 forbids a static bath. (H R_c)² = (4/3) g_th ρ/ΔP, and ρ/ΔP ≈ 39 on the DNUM lattice, so the bath's own expansion dominates the wall's self-gravity (E260). |
| Distinct spacetime? | **None.** Every mechanism forms either an ordinary domain or a combinatorial graph. GR enters only as an assumed input (E261). |

## 2. Results (registered verdicts; T = passed as registered)

**E251 — connectivity audit.** a T, b reported, c T (H37-3 supported).
- a: P_sq = 0.002875487598, P_conn = 0.398048394825 (targets 0.0028754876, 0.3980483948).

| N (t/K = 100, A) | P_conn | P_sq | ⟨largest⟩/N | ⟨#comp⟩ | vertices in comps > N/2 |
|---|---|---|---|---|---|
| 8 | 0.101 | 0.888 | 0.552 | 1.90 | 0.108 |
| 12 | 0.292 | 0.233 | 0.667 | 2.01 | 0.543 |
| 16 | 0.398 | 0.003 | 0.780 | 1.80 | 0.712 |

- The size-weighted distribution at N = 16 is in Fig. CP37_geometry (a).

**E252 — normalisation.** a T, b T, c T.
- a: t*_B = t*_A/N to < 1e-4 relative. t*_A = 55.20, 114.31, 163.11; t*_B = 6.900, 9.526, 10.195.
- b: the orbit row totals equal N(N−4) + 3n₃ + 2n₄ on every orbit (max deviation 0). The residual offset E0(H_L) − K0(N−4) − E0(H_A) lies in [0.054, 0.497] K0 over N = 8–16 and t ∈ [0.1, 30].
- c: |ΔE|/N ≤ K0/N holds.
- **State difference (reported, no equivalence inferred):** fidelity ≥ 0.970. The largest ΔP_squares is 0.198, at t = 10 for N = 16, near the crossover.

**E253 — density structure.** a T, b T (with a wording correction), c T, d T, e T.
- a: −E(l, m) ≤ l/√2 for l ≤ 2000; equality only at (4, 2).
- b: the energy-only DP for N ≤ 60 gives −2m for ρ ≤ 1/3 and −2(N − m) for ρ ≥ 2/3.
  - Degeneracy rule, from exact enumeration (N ≤ 24): unique iff N − 3m ∈ {0, 1}.
  - A constructive pair of distinct optima exists for every N − 3m ≥ 2 up to N = 60.
  - The registered wording "ρ ≤ 1/3 degenerate" was too broad; see §4.
- c: lower hull (ρ, e) = (0, 0), (1/3, −2/3), (1/2, −1/√2), (2/3, −2/3), (1, 0).
- d: at m = 2, two extensive rings (N/2 each, one boson each) reach the optimum −4 for every N = 6–60. A single ring gives −4cos(π/N).
- e: corrected D3 is ΔE = 4 − 4cos(π/N) > 0.

**E254 — normalised atlas.** a T, b **F**, c T; held-out models **all F**.

| model (frozen on N = 8, 12, 16) | B pred(20) | C pred(20) | error vs observed (10.43 / 10.78) |
|---|---|---|---|
| M1 a + b/N | 11.06 | 11.40 | 6.0 % / 5.8 % |
| M2 a + b ln N | 11.55 | 11.82 | 10.7 % / 9.6 % |
| M3 a N^c | 11.83 | 12.00 | 13.4 % / 11.3 % |

- No model is retained under the 5 % gate. The data saturate faster than all three: the increments are 2.63, 0.67 and 0.24.
- **Post hoc, labelled:** a finite limit near 10.6 is suggested but not established. No thermodynamic-limit claim is made.
- **Variants at N = 16:**
  - D (matter only): ground state is all squares, gap 0.42.
  - E (geometry only): P_conn = 0.479, ⟨largest⟩ = 0.82 N.
  - B and C track each other except near t*.
- N = 20 has 35 865 orbits. There, B at t/K0 = 10 gives P_conn = 0.21 and P_sq = 0.11.
- b: at fixed m = 2 and t/K0 = 10, P_conn under B peaks at 0.488 (N = 12) and decays to 0.356 at N = 28, so the registered "> 0.5" fails. ⟨largest⟩/N stays ≈ 0.79–0.81.
- **Transport:** only ⟨−H_hop⟩ is reported; no Drude weight was computed.

**E255 — persistence (symmetric sector).** a reported; b **F**.
- a, at t = t*_B, diagonal ensemble minus ground state:

| start | N = 12 | N = 16 |
|---|---|---|
| connected alternating (registered) | +0.42 CONN | +0.30 CONN (kinetic-trapping label T) |
| all squares 1010 (registered) | −0.09 SQ | −0.28 SQ (no trapping) |
| connected matter ground (extra) | +0.05 | +0.01 |
| squares matter ground (extra) | −0.08 | −0.11 |

- **Lifetimes:** class weight falls below 1/2 within t ≤ 2.5 in nearly all runs. The exceptions are the connected start at N = 12 (t = 11.5) and censored runs at 2 t*_B.
- The connected-start "memory" reflects the start's energy distribution (it is far above the ground state), not slow dynamics: the class weight settles at its diagonal-ensemble value by t ≈ 20.
- [H, Π] ≠ 0 for both classes, so neither class is exactly conserved.
- Gibbs weights in the symmetric sector are in the JSON.
- b F: the two propagators (eigenbasis and expm_multiply) agree to 1.5e-10 in the state, and the norm to 1.3e-10. The energy deviation reaches 2.4e-8 absolute, against a 1e-10 gate; that is ≈ 1e-10 relative to |E0| ~ 10².

**E256 — wall-mode isolation** (16 runs per arm, 8 mirrored seed pairs). a **F**, b T, c both **F**, E as expected.
- a, calibration: |Δu/u| = 0.75 % (C), 1.76 % (D), **2.44 % (E)** and 0.05 % (F). Shape-mode residual after one application is 0.14 % (D) and 0.12 % (E). The sham changes the field by ≤ 9e-16. The 2 % gate fails for E; the design was not retuned.

| arm | Δf_L ± SE | kinks at 400 | E removed by intervention | E removed by sink |
|---|---|---|---|---|
| A none (E232) | 0.387 ± 0.011 | — | — | — |
| B sink (E232) | 0.301 ± 0.022 | — | — | — |
| F sham | 0.301 ± 0.022 | 15.9 | 0 | 4609 |
| D −shape mode | 0.212 ± 0.043 | 8.4 | −25 ± 10 | 4763 |
| C −continuum (keep ψ0, ψ_s) | 0.100 ± 0.018 | 31.4 | 551 | 3752 |
| E −both | 0.043 ± 0.024 | 19.2 | 616 | 3937 |
| D0 −shape mode, no sink | 0.038 ± 0.017 | 31.2 | 1051 | — |

- **Shape-mode necessity:** Δf_D = 0.21 > 0.10, so the shape mode is **not necessary**.
- **Shape-mode sufficiency:** Δf_C = 0.10 < 0.20, so it is **not sufficient**.
- **Reading:** C + D ≈ F, so the near-wall continuum and the shape mode contribute roughly additively.
- **Caveats:**
  - D coarsens faster (8.4 vs 15.9 walls), which confounds f_L.
  - D0 shows that without a sink, shape-mode projection removes far more energy (it catches near-wall continuum that overlaps ψ_s), and selection then vanishes.
- Momentum removed is consistent with zero within SE in every arm.

**E257 — recoil reversal.** a **F**, b **F** (2 of 31), c registered prediction **F**; H37-5 **not supported**.
- a (45 free runs):
  - Balance < 10 % in 27; spectral < 15 % in 36.
  - In 8 large-amplitude runs (A = 3, and η = 0.6 at A = 2) the spectrum shows no propagating peak (band fraction < 0.05), and wall tracking breaks down. Pair production is suspected but was not verified.
  - In the 26 non-broken runs with A = 0.5–2: balance holds in 21, spectral in 25, and **26/26 drift toward heavy**.
  - At A = 0.25 the momentum transfer (≈ 1e-5) is at the noise floor.
  - The independent acceleration check, Mγu (late fit) vs P_w, differs by a median of 32 %. The wall is still being pushed and the fit window is short; this check is reported, not a gate.
- b: of 31 monochromatic runs, 29 agree in sign. The 2 disagreements are the A = 0.25 noise-floor runs (|ΔP| ≤ 3e-5).
- c (30 packets):
  - Momentum balance ≤ 0.7 % in every run, and every displacement is toward heavy (0.66–18.3).
  - Measured ΔP vs the linear prediction (E_in/ω)[(1−R)k_L − (1+R)k_H]: ratio 0.94–1.06 for ω ≤ 2.2. At ω = 3 it degrades (0.54–1.55, one outlier where k_L ≈ k_H) because the measured R is at its noise floor (slightly negative).
  - Light-side packets with m_L < ω < m_H are totally reflected (R ≈ 0.97) and give the largest push toward heavy.

**E258 — 2D discs.** a **F**; b reported.
- Unexcited t_c = 37.44 (light and heavy) vs Nambu–Goto πR0/2 = 39.27.
- Excited (A = 1): light 38.31 (+2.3 %), heavy 37.69 (+0.7 %; a shortening was predicted).
- One phase and one amplitude only.

**E259 — junction across g = 4.** a T, b T, c reported.
- R_* and β_out are closed forms, matching Newton to 3e-16 for g ∈ [1e-4, 100]. β_in = 1.
- The zero of β_out is at g = 4 − 4e-16. f_o(R_*) = β_out² to 1e-12, so the wall always sits in a static region.
- At g = 4: 27 m²χ = 1 (Nariai), r_b = r_c = R_* = 1/4.
- V''(R_*) < 0 everywhere (unstable).
- No unsigned square root was continued.

**E260 — thermal environments.** a T.
- See §1. DNUM lattice values: T = 2.5, dx = 0.5, ΔP = 0.514, ρ_bath ≈ T/dx³ = 20 (classical equipartition, cutoff dependent), ρ/ΔP ≈ 39.

**E261 / E262.** a T / a T.
- Seven mechanisms are classified; none reaches "distinct spacetime".
- The matrix has 121 rows: 14/28/38/8/3/4/16. Potentially original: 11 (+E253, unverified). No "original" label.

## 3. Derivations

**D1 — Laplacian offset (E252).**
- The switch row total of a 2-regular graph with n₃ triangles and n₄ squares is D(G) = N(N − 4) + 3n₃ + 2n₄ (verified on every orbit).
- Hence H_L = (K0/N)(D − A) + H_m = H_A + K0(N − 4) + (K0/N)(3n₃ + 2n₄).
- Because 3n₃ + 4n₄ ≤ N, we have 0 ≤ 3n₃ + 2n₄ ≤ N, so 0 ≤ H_L − K0(N − 4) − H_A ≤ K0 as operators.
- The ground energies therefore obey the same bounds, and the energy density difference is ≤ K0/N.
- Ground *states* differ where the diagonal (3n₃ + 2n₄)/N competes, i.e. near t*.

**D2 — t*_B = t*_A/N.** H_B(t, K0) = H_A(t, K0/N), and t* depends only on t/K.

**D3 — low-density optimum (E253).**
- Since |sin mx| ≤ m sin x, every cycle gives −E(l, m) ≤ 2m.
- Each boson contributes at most −2, attained when it is alone on its cycle. This is possible iff N ≥ 3m.
- Particle–hole symmetry gives the ρ ≥ 2/3 result.
- Counting cycle multisets with m singly-occupied cycles of length ≥ 3, plus empty cycles of length ≥ 3, covering N vertices:
  - one way iff N − 3m ∈ {0, 1};
  - at least two ways otherwise, e.g. sizes (N − 3m + 3, 3, …) vs a balanced split.

**D4 — corrected C36 D3.** E(C_N, 2) − 2E(C_{N/2}, 1) = −4cos(π/N) + 4 = 4 − 4cos(π/N) > 0.

**D5 — packet bookkeeping (E257).**
- For linear waves the momentum per unit energy is k/ω.
- An incident packet of energy E from side s, with reflection R and transmission T = 1 − R, gives:
  - heavy-side incidence: ΔP_w = (E/ω)[(1 − R)k_L − (1 + R)k_H] toward heavy;
  - light-side incidence: ΔP_w = (E/ω)[(1 + R)k_L − (1 − R)k_H].
- Since k_L > k_H at equal ω, light-side incidence always pushes toward heavy. Heavy-side incidence reverses only for R > (k_L − k_H)/(k_L + k_H).

**D6 — junction (E259).**
- Static: X = 1 and X' = 0, which give R_* = 1/(1 + 3g/4) and m = (χ + κ²)R_*³/4.
- Then β_out = 1 − gR_* = (1 − g/4)/(1 + 3g/4).
- f_o(R_*) = β_out² ≥ 0.
- 27 m²χ − 1 vanishes at g = 4, giving degenerate horizons (Nariai).
- V'' = −2X'' = −12m/(gR⁴) < 0.

**D7 — thermal (E260).**
- ä/a = −(4πG/3)(ρ + 3p) < 0 for radiation.
- (H R_c)² = (8πGρ/3)(2σ/ΔP)² = (4/3) g_th (ρ/ΔP).

## 4. Errata and corrections

- **E-CP37-1:** the C36 D3 sign. ΔE = 4 − 4cos(π/N); the C36 text had the opposite sign. The C36 file is unchanged; the correction is recorded here and in the ledgers.
- **E-CP37-2:** C36 §7, "the projected-model optimum is microscopic", holds only for 1/3 < ρ < 2/3. For ρ ≤ 1/3 and ρ ≥ 2/3 the optimum is degenerate (unless N − 3m ∈ {0, 1}) and includes extensive rings.
- **E-CP37-3 (withdrawal):** any implication in CP36 (CL-250 wording) that square suppression at large N means connectivity is withdrawn. At N = 16, t/K = 100, 60 % of the weight is fragmented.
- **E-CP37-4:** the CP37 pre-registration wording of E253b ("ρ ≤ 1/3 degenerate") was too broad. The correct rule is degenerate iff N − 3m ≥ 2. The registered criterion's computed parts (energies) pass.

## 5. Registered failures and invalid designs (kept)

- **E254b F** and all six held-out models F.
- **E255b F:** absolute energy gate.
- **E256a F:** calibration of arm E at 2.44 %; the design was not retuned.
- **E256c:** both necessity and sufficiency F. These are informative outcomes.
- **E257a F**, **E257b F** (2 noise-floor runs) and **E257c registered prediction F**. There are 8 large-amplitude runs with invalid wall tracking.
- **E258a F.**
- **E251 first run killed** by my own 20-minute timeout; dense diagonalisation was replaced by sparse above 500 orbits. Nothing was evaluated before the rerun.
- **E253 first implementation abandoned:** set-valued DP, about 10⁸ operations. It was replaced by an energy DP plus exact enumeration before any verdict was read.

## 6. QGC integration (lineage separate)

QGC CP11–14 were not received (MS 80). E251–E255 use only the E245 orbit code. Nothing was taken from QGC15 coordination.

## 7. Consistency, admissibility and relevance

**Graph model:**
- The large-N "stability of connected geometry" in CP36 was mostly the N² growth of the unnormalised switch term (H37-1 supported).
- Under normalisation the fragmentation threshold looks intensive, about 10.5 K0. At fixed t/K0 above it, large systems fragment (H37-2 not supported at half filling).
- Extensive geometries survive as ground states only:
  - in the low- and high-density degenerate manifolds (E253), with no energetic preference;
  - as finite-size dynamical memory (E255).

**Wall model:**
- Selection is a two-channel near-wall effect (E256).
- It is robust against incident radiation, because a transparent wall converts any transmitted energy into a push toward heavy (E257). This strengthens the selection result rather than reversing it.

## 8. Hypotheses (PRS25)

| H | Verdict |
|---|---|
| H37-1 superextensive normalisation explains large-N stability | **Supported.** t*_B saturates (E252/E254). |
| H37-2 extensive geometries persist under normalised interactions | **Not supported** as equilibrium at half filling (E254). Only degenerate at ρ ≤ 1/3 (E253); finite-size memory only (E255). |
| H37-3 fragmentation suppressed without connectivity | **Supported** (E251c). |
| H37-4 shape modes independently drive selection | **Partially.** They contribute about 1/3 and are neither necessary nor sufficient (E256). |
| H37-5 selection can reverse under admissible radiation | **Not supported** in the linear regime (E257). Reversal needs R above a threshold that this wall never reaches. |
| H37-6 orientation transition changes causal accessibility | **Supported as standard GR:** the g = 4 Nariai degeneracy (E259). Not a DNUM result. |
| H37-7 no complete cosmogenesis | **Stands** (E261). |

## 9. Originality

- No CP37 item is labelled original.
- E253 (low-density degeneracy rule) is "potentially original extension", with originality unverified.
- The remaining items are reproductions, applications or textbook results (E262).
- Radiation-pressure selection is not claimed as original.

## 10. Open questions

- **OQ-149 RESOLVED (CP37):** E256 split the channel; the shape mode contributes about 1/3.
- **OQ-150 narrowed:** under normalisation t*_B saturates near 10.5. Asymptotics beyond N = 20 and the justification of the switch term remain open.
- **OQ-152:** reflection-dominated walls. Is there an admissible potential or bound state with R > (k_L − k_H)/(k_L + k_H)? Also nonlinear packets.
- **OQ-153:** E258 heavy-disc lengthening. Needs a phase and amplitude scan and the 3D counterpart.
- **OQ-154:** E255 beyond the symmetric sector, and finite-size scaling of the connected-start memory.

## 11. Missing inputs

- **MS 80:** PRS25 handoff archive (Principal CP36-A–D, QGC CP11–14). Not received.
- **MS 79:** still open.
- PRS24: never received.
- L105: all sources recalled.
