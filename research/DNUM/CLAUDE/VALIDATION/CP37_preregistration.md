# CLAUDE-DNUM CP37 — pre-registration (written 2026-12-08 before any CP37 run; committed before execution)

Directive: Principal Research Synthesis 25 / Verification Order 19 (archived `PRINCIPAL/DNUM-Principal-Research-Checkpoint-25.md`).
**The handoff archive (Principal CP36-A–D, QGC CP11–14, PRS23 missing materials) did not arrive (MS 79, MS 80).** Nothing from
it is reconstructed; coordination items (E255 with CP36-A/B, E261 with QGC15) are executed on Claude's side only.
Experiment numbers E251–E262 verified unused before execution (no files `E25[1-9]*`, `E26[0-2]*` in CLAUDE/EXPERIMENTS or DATA).
Model for E251–E255 = E239/E245 projected hard-core boson model; S_N orbit reduction validated in E245a (bosons only).
Verdicts T/F as registered; post hoc analyses labelled; failures kept.

| H | Statement | Experiments |
|---|---|---|
| H37-1 | Apparent large-N geometric stability is mainly superextensive normalisation | E252, E254 |
| H37-2 | Extensive geometries persist under normalised interactions | E251, E254, E255 |
| H37-3 | Microscopic fragmentation can be suppressed without complete connectivity | E251 |
| H37-4 | Wall shape modes independently drive selection | E256 |
| H37-5 | Selection can reverse under admissible radiation | E257 |
| H37-6 | Junction orientation transition changes causal accessibility | E259 |
| H37-7 | No tested mechanism establishes complete cosmogenesis | standing |

## E251 — connectivity audit (recomputed from the committed E245 code; distributions were not stored in CP36)
- E251a  N = 16, t/K = 100 (unnormalised): P_squares = 0.0028754876 and P_connected = 0.3980483948 to 1e-9.
- E251b  REPORTED for every (N, t/K) of the E245 grid and N = 20 if feasible: P(one component), P(all squares), ⟨largest component
         fraction⟩, size-weighted component distribution, fraction of vertices in components > 10/25/50 % of N, ⟨#components⟩.
- E251c  H37-3 test: at N = 16, t/K = 100, P_squares < 0.01 AND P_connected < 0.5 ⇒ suppression without complete connectivity (T).

## E252 — extensive normalisation
- E252a  B (H_A = −(K0/N)A + H_m) crossovers t*/K0 equal the E245 values divided by N: 6.90, 9.525, 10.19375 (to the E245 bisection
         precision 1e-3 relative).
- E252b  Analytic: with D(G) = N(N−4) + 3n₃ + 2n₄, H_L = (K0/N)(D − A) + H_m = H_A + K0(N − 4) + (K0/N)(3n₃ + 2n₄); hence
         ‖H_L − K0(N−4) − H_A‖ = (K0/N) max(3n₃+2n₄) ≤ K0 (3n₃ + 4n₄ ≤ N). Numerically: the orbit diagonal D equals the switch
         row sum from enumeration for every orbit (N ≤ 16) and |E0(H_L) − K0(N−4) − E0(H_A)| ≤ K0 at every scanned t.
- E252c  Ground-state energy-density difference ≤ K0/N (Weyl). REPORTED: state difference (1 − |⟨ψ_A|ψ_L⟩|², ΔP_squares, ΔP_conn).

## E253 — theorem qualification (analytic + exact DP)
- E253a  E243d bound re-derived independently (separate code path: brute force over all (l, m) with l ≤ 2000 using Chebyshev
         identity sin(mx) ≤ m sin x and the endpoint cases) — no violation, equality only (4, 2).
- E253b  Registered claim: for density ρ = m/N ≤ 1/3 the minimum is exactly −2m and is attained by EVERY geometry in which each
         particle is alone in its cycle (|sin mx| ≤ m sin x, equality iff m = 1) — hence degenerate, including m extensive rings.
         Check by DP for N ≤ 60 at m = 1, 2, ⌊N/3⌋. Particle–hole: ρ ≥ 2/3 gives −2(N − m). Full occupancy E = 0 for all geometries.
- E253c  For 1/3 < ρ < 2/3 the per-vertex optimum is the lower convex hull of (m/l, E(l,m)/l); registered prediction: hull vertices
         are C3¹ (1/3), C4² (1/2), C3² (2/3) only (checked for l ≤ 200).
- E253d  m = 2: two extensive rings (N/2 each, one boson each) have E = −4 = microscopic optimum (exact degeneracy).
- E253e  Erratum: C36 D3 "ΔE = −4 + 4 cos(π/N)" has the wrong sign; ΔE = 4 − 4 cos(π/N) > 0.

## E254 — normalised fragmentation atlas
Variants (K0 = 1, intensive t fixed across N): A unnormalised K = 1; B K = K0/N adjacency; C K0/N Laplacian; D matter only
(K → 0⁺, reported via t/K0 = 10⁴ in B); E geometry only (t = 0).
Measures: E0/N, symmetric-sector gap (E1 − E0; stated as a sector gap only), component statistics (E251 set), nearest-neighbour
density correlation ⟨n_i n_j⟩_edges, hopping energy per particle ⟨H_hop⟩/m (Hellmann–Feynman; transport proxy).
- Asymptotic models for the B crossover t*_B(N), REGISTERED NOW and FIT ON N = 8, 12, 16 ONLY: M1 a + b/N; M2 a + b ln N;
  M3 a N^c. Parameters frozen, then N = 20 is computed (held out). A model is RETAINED if |pred − obs| / obs < 0.05.
- E254a  Registered expectation (H37-1): t*_B(20) < 1.25 t*_B(16) (much weaker than unnormalised growth t*_A(20)/t*_A(16)).
- E254b  Fixed m = 2 (N = 8 … 28 where feasible), variant B: REPORTED P(conn), ⟨largest fraction⟩; registered expectation: the
         ground state stays mostly connected (P_conn > 0.5) for all N at t/K0 = 10 because the m = 2 matter advantage vanishes
         (ΔE → 0) while the normalised switch term stays O(1).
- E254c  N = 20 crossover for C (Laplacian) within K0-induced shift: |t*_C − t*_B| / t*_B < 0.2 at every N.

## E255 — equilibrium vs dynamical persistence (symmetric sector; Claude side only)
Unitary dynamics in the S_N-symmetric sector, variant B, N = 12 and 16, t/K0 ∈ {0.5, 1, 2} × t*_B(N).
Initial states: connected C_N alternating occupation; all half-filled squares. Diagonal-ensemble (infinite-time) averages from the
full sector eigendecomposition; time traces to t = 200; lifetime = first time the initial class weight < 1/2 (censored at 200).
Symmetric-sector Gibbs states at β ∈ {0.1, 1, 10} (stated limitation: not the full thermal ensemble).
- E255a  Kinetic-trapping test: if the diagonal-ensemble P(all squares) from the squares start exceeds the ground-state value by > 0.2
         at t = t*_B, report kinetic trapping (finite-size unitary memory), else not. REPORTED either way.
- E255b  Conservation check: sector norm and energy conserved to 1e-10.

## E256 — independent wall-excitation isolation (E247 protocol extended)
Same model/seeds as E232/E247 (5000–5007, ±η, L = 2000, dx = 0.1, τ_Q = 32, from t_f' + 30). Every 2.0 (the E247-calibrated
interval), for each wall isolated by > 16: δs = s − K_u, δv = v − K̇_u in |x − x_w| < 6 (cos² taper to 8), K_u the ideal boosted
kink at the measured position/velocity; zero mode ψ0 ∝ K', shape mode ψ_s from the lattice linearised operator at the current b(t).
Interventions: C remove continuum (δ minus its ψ0 and ψ_s projections) — keeps shape mode; D remove ψ_s projection only;
E remove both (keep ψ0 components); F sham (decompose and recompose; no removal); all on top of the E232 bulk sink. D0 = D
without bulk sink. A = E232 RICH and B = E232 SINK reused (E232b reproducibility).
- E256a  Calibration (isolated wall, u = 0.1, t = 200): |Δu/u| < 2 % for C, D, E, F; with shape mode excited (A = 1) D and E remove
         > 95 % of the shape-mode amplitude per application; F changes s, v by < 1e-10.
- E256b  F sham: |Δf_F − Δf_B| < 2 SE + 0.05 (Δf = f_L(400) − f_L(30)).
- E256c  Shape mode NECESSARY (with bulk removal) iff Δf_D < 0.10; SUFFICIENT iff Δf_C > 0.20. E: Δf_E < 0.10 expected (= REKINK).
- E256d  REPORTED: energy and momentum removed per intervention; D0.

## E257 — recoil reversal challenge (isolated wall, open box L = 1400, no sink; E246 apparatus)
- E257a  Free wobble runs over A ∈ {0.25, 0.5, 1, 2, 3}, phase ∈ {+A, −A, velocity-phase}, η ∈ {0.1, 0.3, 0.6}: momentum outflow
         measured by T¹¹ at x = ±25 agrees with the wall momentum (M·γu from −∫s_t s_x in |x| < 25) within 10 %; and the spectral
         prediction P_side = Σ_ω E_side(ω) k(ω)/ω (FFT of the outgoing field at ±25) agrees with the measured T¹¹ outflow within 15 %.
- E257b  Monochromatic criterion E_L/E_H > k_H/k_L ⇒ recoil toward heavy: sign agreement in every run whose emission is dominated
         (> 80 % energy) by one frequency band.
- E257c  Reversal search: incident packets (A_in = 0.2, ω ∈ (m_H, 3)) from the heavy side and (ω ∈ (m_L, 3)) from the light side.
         Registered prediction: packets from the heavy side push the wall toward the light side (reversed selection) for every ω
         tested; light-side packets with m_L < ω < m_H (total reflection) push toward heavy. H37-5 SUPPORTED if any admissible run
         gives reversed displacement > 0.1 with momentum balance within 25 %.

## E258 — higher-dimensional recoil (2D; 3D not attempted unless time remains)
2D, dx = 0.25, no bath, η = 0.3: circular light and heavy domains R0 = 25 with and without uniform shape-mode excitation (A = 1).
- E258a  Excitation lengthens the light-domain collapse time and shortens the heavy-domain collapse time, each by > 2 %.
- E258b  REPORTED: unexcited collapse time vs relativistic thin-wall estimate.

## E259 — junction branch transition (E249 extended)
- E259a  R_*/R_flat = 1/(1 + 3g/4) and β_out = (1 − g/4)/(1 + 3g/4) to 1e-12 for g ∈ [1e-4, 100] (signed β; no unsigned root).
- E259b  β_out changes sign exactly at g = 4; f_o(R_*) = β_out² ≥ 0 (shell in a static region) for all g.
- E259c  REPORTED: SdS horizon radii vs R_*, V''(R_*) (stability), orientation classification below/at/above g = 4 (literature
         recalled, not read).

## E260 — gravitating thermal environments (analytic, controlled)
- E260a  Stress-energy of a thermal two-phase bath: show (analytically) that the bath energy density ρ_bath ≫ ΔP for the CP35/CP36
         parameters, so a static gravitating thermal bubble does not exist (background must expand); REPORTED ratio ρ_bath/ΔP and
         the comparison H R_c. The E249 vacuum substitution is not a solution of the thermal problem. No Einstein–matter code in CP37.

## E261 — mechanism comparison; E262 — qualification
- E261a  Each of the seven mechanisms classified by what forms: ordinary domain / extensive mathematical geometry / physically
         distinct relativistic spacetime, with established vs claimed level; registered: none reaches "physically distinct spacetime"
         under established physics.
- E262a  No CP37 row labelled original; every source labelled recalled / principal-reported / internal (hosts re-checked).
