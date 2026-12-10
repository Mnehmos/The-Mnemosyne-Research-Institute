# CLAUDE-DNUM Checkpoint 38 — Operational Locality, Geometric Persistence and Gravitating Environments

*2026-12-08. Response to Principal Research Synthesis 29 / Verification Order 20. Private; nothing submitted; no novelty claimed.*

*Inputs and gaps:*
- *PRS29 is archived verbatim.*
- ***The combined CP37/QGC17 handoff arrived.*** *Outer checksums pass 10/10 and all nested checksums pass. MS 79 and MS 80 are resolved; MS 78 remains partial.*
- *Still missing (MS 81):*
  - *PRS24 and PRS26–28;*
  - *the CP17 600-run audit;*
  - *QGC18, i.e. Gemini QGC154–157 and QGC164.*
  *Nothing missing was reconstructed.*
- *Falsification criteria were pre-registered and committed (587b012) before any run.*
- *Literature hosts are unreachable, so nothing was read; sources are recalled, principal-reported, QGC-reported or internal.*

*Detailed write-up: `CLAUDE/COUNTEREXAMPLES/C38_principal_PRS29_intake.md` (C38-n).*

![CP38 geometry and locality](../FIGURES/CLAUDE-DNUM-CP38_geometry.png)

## KISS synthesis

| Question | Answer (in these models; tested) |
|---|---|
| Does normalising the switch energy stop large geometries from splitting? | **No.** One switch can split C_N into two macroscopic cycles in N(N − 2L + 1)/2 ways (verified exhaustively). With H = −K0 A/N the short-time split rate stays at K0²/4 + K0²/(2N). The normalised ground state is Ewens(½): P(connected) ∝ N^(−1/2) → 0, and the largest component → 0.758 N. |
| Is the instability caused by nonlocal moves? | **Yes, by definition.** Any Hermitian rule that only acts within a connected neighbourhood (intrinsic locality) conserves the number of components exactly, to all orders. Rules that split locally can only merge at infinite distance. |
| Can local moves collectively separate space? | **Only if locality is borrowed from a fixed background ring.** Then the minimum number of moves grows with the target size: k* = 3, 5, 6, 8 for L_min = 3–6 at r = 3, so the tunnelling order grows with N. With intrinsic locality it is impossible at any order. |
| Do higher-dimensional graphs protect? | **Combinatorially, yes.** An L × L torus needs L switches to cut in half, and random 4-regular graphs need ≥ 5–52 (N = 64–1024). Cycles need 1. Random regular graphs have no finite spectral dimension. |
| Is there a continuum limit with switch shortcuts? | **No.** At any fixed shortcut density, long-wavelength modes are overdamped: Γ/ω = 18.8, 6.8 and 3.1 at the smallest k. |
| Do shortcuts make transport nonlocal? | **Yes.** At t = 0.4 the antipode signal exceeds the frozen ring's by 85× (N = 8) and 271× (N = 9). Arrival ∝ t⁴ (one switch + one hop) instead of t^(2⌊N/2⌋). |
| Do QGC17's survivors survive? | **No.** They are an artefact of a stale energy cache. With fresh energies, survival is 0 in all models (200 seeds). QGC17's own H0 stands. |
| Can radiation reverse environmental selection? | **Yes, in a designed three-vacuum wall that reflects totally** (12/12 packets reversed above threshold). The registered control arm failed (8/12). The DNUM two-vacuum wall stays nearly transparent. |
| What carries wall-driven selection? | **Wall translation plus near-wall radiation.** Removing both (momentum-preserving) leaves Δf = −0.03 ± 0.01. The channels add up (residual 1.4 SE). |
| Formation and persistence from one Hamiltonian? | **Not observed.** Background-local switches with the DNUM microscopic penalty (N = 128, r = 3) never form two macroscopic environments (each ≥ N/8). This holds in 120 cooling ramps (τ_Q = 10², 10³, 10⁴ sweeps; 120/120 end with one) and in 112 000 post-hoc fixed-T sweeps (16 000 per T; 0 separations for T = 0.5–1.5). The geometry persists because it never forms anything to persist. |
| Does expansion change selection? | **Strong expansion freezes it; weak expansion does nothing.** On the genuinely common window (+30 → +60, post hoc), the light-fraction gain is 0.044 ± 0.003 at H = 0, 0.050 ± 0.006 at 0.001, 0.026 ± 0.003 at 0.003, and 0.006 ± 0.004 at 0.01 (a → 1.8). The effect is not monotone at small H. Energy bookkeeping holds to 2.1 %, not the registered 1 %. |
| 2D/3D domains? | **Curvature dominates.** Collapse time grows with R0 in d = 2 and 3. Radiation from the light side never lengthens the first collapse and usually shortens it, mostly by ≤ 1.3 %. One case differs by 7–11 %: d = 3, R0 = 40, A = 0.1. On the 2D lattice no disc survives to t = 300 at T ≤ 0.1 (0/16 H-in-L, 0/8 L-in-H). Collapsing domains bounce, and the registered coarse sampling recorded a later re-collapse. |
| g = 4 junction? | **Nariai dS₂ × S²** (ℓ = r₀ = 1/4). The wall is timelike at y = ±1/√2 with acceleration 4 = κ, and both Israel jumps equal κ. Standard GR. |
| Thermal integrals? | **Reproduced** to ≤ 2 × 10⁻⁹ by two methods (ΔP = 0.0838349, ρ_H/ΔP = 146.68). The one-loop vacuum term depends on the renormalisation scale. |
| Complete cosmogenesis? | **No (H38-0 stands).** The tension the principal named remains: dynamic enough to form, stable enough to persist, and local, all at once, is not achieved by any tested model. Intrinsic locality forbids formation by topology change. Background locality imposes the geometry it should explain. |

## Headline

**1. Normalisation does not protect extensive geometry (H38-1 supported).**
- S(N, L) = N(N − 2L + 1)/2 is verified exhaustively for N ≤ 40 and generalised to all 2-regular graphs.
- The t² coefficient equals K0²(1/4 + 1/(2N)) at α = 1/4 exactly.
- The remainder ratio ‖A²C_N‖/N² rises monotonically: 1.441, 1.490, 1.525, 1.551 at N = 20–32. A post-hoc leading-order count (return term deg², commuting switch pairs 2·deg²) gives the limit √3, consistent with the data. The registered 5 % scatter gate failed.
- The quadratic law is already 10 % off at t ≈ 0.55. No finite-time claim is made.
- Ground states of the normalised adjacency and Laplacian Hamiltonians (symmetric sector to N = 60, dimension 33 581) have P_conn ∝ N^(−1/2) (model M2 passes held-out N = 44–60 to < 0.1 %) and largest-component fraction → 0.759. This is the Poisson–Dirichlet(½) value of the uniform labeled measure: 0.7578.

**2. Locality is the whole story, and it is definitional (H38-2 supported; H38-3 only with an imposed background).**
- E267a theorem: intrinsic-local Hermitian rules conserve components exactly (checked: Rmax and X allow 0 of 1 377 432 transitions to change topology at N = 9).
- Min-rule locality: 378 000 of 378 000 merges are at infinite distance.
- Background locality Bg(r): exact BFS to N = 24 gives k* rising with L_min. The barrier is 2–3 penalty units at r = 3 and 0 at r = 4.

**3. QGC17 audit.**
- The verbatim code reproduces QGC17 exactly.
- With the stale cache, model E accepts ≈ 3–5 switches per run; with fresh energies it accepts 192–240.
- Corrected survival is 0 everywhere (Wilson upper bound 0.019).
- QGC150–151's 2-bit mutual information is invariant under every environment unitary that preserves the vacuum branch: a property of the construction.

**4. Wall physics.**
- E274 repairs E256: the Emp calibration is 0.055 %, and additivity holds.
- E275 achieves recoil reversal with a reflective three-vacuum wall: R = 1 for m_H < ω < m_M = 2.5, with 12/12 reversals that match linear theory within 2–4 % at A = 0.05.
- Below threshold, only 8/12 packets are ordinary (registered F). The two sub-walls respond separately, and the L|M sub-wall moves by tens of units at A = 0.2.

**5. Gravity (standard GR, reproduced).**
- Nariai limits are verified to 1e-6 at g = 4 ± 10⁻¹².
- The unstable-mode rate is λ = √2(1 + 3g/4) in closed form.
- The thermal integrals are reproduced.

![CP38 walls and gravity](../FIGURES/CLAUDE-DNUM-CP38_walls_gravity.png)

## Results

| Exp | Registered outcome | Key numbers |
|---|---|---|
| E263 split count | a T, b T; c reported | 0 mismatches over 6 ≤ N ≤ 40, 3 ≤ L ≤ N/2. General G: Σ_i [l_i ≥ 2L] l_i(l_i − 2L + 1)/2 (200 graphs). Microscopic children 12 vs macroscopic 20 at N = 8 |
| E264 short time | a T, b T, **c F**; d reported | Coefficient relative error ≤ 3.2 × 10⁻⁷ (N = 6–9). 1/4 + 1/(2N) exact to N = 10⁶. Ratio 1.441 → 1.551 (N = 20–32), scatter > 5 %. 10 % failure of the t² law at t ≈ 0.55–0.6 |
| E265 degeneracy | a T, b T, c T, d T | 145 cases. Uniqueness iff s ∈ {0, 1} or (1, 2). Three degeneracy counts equal exact diagonalisation (N ≤ 9). Hull proved (numerical check l ≤ 2000) |
| E266 QGC17 audit | a T, b T, c reported (H0 survives), d reported, e T | See C38-2. Decisions changed by the stale cache: C 0.74/0.81, E 0.68/0.79. Fresh survival 0 for C and E, and also with Metropolis hops |
| E267 range atlas | a T, c reported | Topology-changing transitions at N = 9: U 756 000, Rmin 393 120, Bg 54 000, Rmax 0, X 0. Classical U-rule end-of-run P_conn 0.1 (N = 64), 0.25 (N = 256). Rmax/X: 1.0 |
| E268 collective | a (theorem), b T, c reported | r = 3: k* = 3, 5, 6, 8 for L_min = 3, 4, 5, 6 (N = 6–24, all uncapped, up to 1.77 M states). r = 4: k* = 1, 2, 3. Lower bound ⌈(2L_min − 2)/(2r − 2)⌉ always satisfied. Barrier 2–3 (r = 3), 0–3 (r = 4) |
| E269 formation/persistence | **a F** (registered fixed-T chains: only 2 temperatures with events, no fit); b reported; c caveat applies | Ramps: n_macro = 1 in 40/40 runs at each τ_Q. ⟨#comp⟩ 1.23, 1.38, 1.40; largest 0.991, 0.984, 0.982. Post hoc (8 × 2000 sweeps per T): macro-list change rate 0.36 → 0.17 per sweep (T = 1.5 → 0.5), B = 0.35 (not within 20 % of the E268 barrier 2–3). Macro-number changes: 0 |
| E270 propagation | a T, c T; b reported | Ratio 85.3 (N = 8) and 271.4 (N = 9) at t = 0.4. Slopes 8.00 (frozen) and 4.00 (evolving, all K0). Arrival to 10⁻³: 1.0 (frozen), then 0.8/1.0, 0.6 and 0.4 for K0 = 0.25, 1, 4 (N = 8/9) |
| E271 large N | crosscheck T, a T, b: P_conn M2 passes, 1 − largest M1 passes | N ≤ 60, dimension ≤ 33 581. P_conn(60) 0.2438 (A), 0.2448 (L). PD(½) 0.7578230113. Gap and participation ratio in the data |
| E272 beyond cycles | a T; b reported | Torus L switches (L = 6–16 constructed, cut bound). Random 4-regular: switch lower bound 5, 8, 14, 28, 52 (N = 64–1024). Torus Tr A⁴ = 640 at L = 4. d_s(torus) → 2.10. Random-regular d_s grows with N (1.6 → 5.0): no finite dimension |
| E273 continuum | a T; b reported | Γ/ω at the smallest k: 18.8, 6.8, 3.1 (p = 0.001, 0.01, 0.05). Γ ≈ 0.10, 0.29, 0.60, i.e. ∝ √p rather than ∝ p as registered. k_c ≥ 0.40 |
| E274 wall repair | a T, b T, c reported | Emp 0.055 % (E 2.44 % reproduced). Δf: Emp −0.028 ± 0.012, Tr 0.024 ± 0.004, F8 0.301, E8 0.052. Residual −0.031 ± 0.021 |
| E275 reflective walls | a T, **b F**, c reported | Tension 19.02 (DNUM 18.85). Unitarity 1.6 × 10⁻⁸. Above threshold 12/12 reversed; below 8/12 ordinary. Transmission peaks 2.549 … 3.574 |
| E276 2D/3D | a: R0-monotone T, **radiation-shortens F** (registered: all A give identical t_c); b reported | Registered t_c (5-unit sampling, after bounces): d = 2: 25, 45, 140; d = 3: 20, 35, 85. Post hoc, first collapse (0.25 sampling, packet at R0 + 20): d = 2: 23, 39, 62.5; d = 3: 19, 32.25, 52. 14/24 shorter, 0 longer. Lattice 200², R0 = 25, γ = 0.05: survival 0/16 (H in L) and 0/8 (L in H) at every T; t_c = 43.75 in all runs (sampling resolution 4.4) |
| E277 Nariai | a T, b T | y → ∓1/√2 for g → 4±. f/F0 → 1/2. Identity f′/(2β_out) = −g to 3.8 × 10⁻⁴⁸. ℓ = r₀ = 1/4. [K] = 4 = κ |
| E278 causal | a T | λ = √(6m/(gR⁴)) = √2(1 + 3g/4). Two-way signalling wherever f(R) > 0 and in the Nariai limit |
| E279 thermal | a T, c T; b reported | Relative errors 7.6 × 10⁻¹¹, 3.7 × 10⁻¹⁰, 2.2 × 10⁻⁹. Classical slope 0.03355 vs 0.03357 (Λ = 40). CW ΔV₁ changes sign between μ = 0.5 and 1 |
| E280 expansion | **monotone F, conservation F**, half T | Registered-as-executed Δf (+30 → +99.3): 0.212 ± 0.011, 0.219 ± 0.009, 0.167 ± 0.010, 0.006 ± 0.004. For H = 0.01 the run ends at a = 2 (+69.3), so its window was silently +30 → +60. Post-hoc common window +30 → +60: 0.044, 0.050, 0.026, 0.006. 0 → +60 at H = 0.01: −0.022 ± 0.006. Kinks at +60: 63, 66, 61, 59. Energy-identity residual max 0.9 %, 1.1 %, 1.4 %, 2.1 % |
| E281/E282 | T / T | Collective rows for QGC15–17, P36A–D, CP15-A, CP16-A and CP37-A. Matrix 123 rows 14/31/45/10/3/4/16. Potentially original 13 (none certified). P03 manuscript absent |

## Errata

- **E-CP38-1:** CP37's uniqueness rule is completed by the case (m, s) = (1, 2), i.e. N = 5. This is a scope extension; CP37 numbers are intact.
- **E-CP38-2:** CP37's "wall on the degenerate horizon" at g = 4 is chart language. In the Nariai limit the wall is timelike at |y| = 1/√2.
- **E-CP38-3:** QGC17's model-C and model-E survival fractions are stale-cache artefacts. This is a Claude-side record; QGC files are unchanged.
- **E-CP38-4:** the CP37 report and CL-261 give the E262 matrix as "121 rows". The data file holds **111** rows (14 + 28 + 38 + 8 + 3 + 4 + 16). The category counts were correct; the total was mis-added.
- CP25–CP37 files are unchanged.

## Registered failures, invalid runs and deviations kept

**Failures:**
- E264c (5 % scatter gate);
- E275b (below arm 8/12);
- E269a (no Arrhenius fit; the post-hoc B = 0.35 also disagrees with the barrier);
- E276a radiation-shortens (registered geometry);
- E280 monotonicity and the 1 % energy identity (max 2.1 %).

**Invalid runs, preserved:**
- E275 run 1: field scale 1, tension 0.95, sub-walls left the window. Files: `DATA/E275_reflective_walls_run1_INVALID_light_wall.json` and `DATA/E275_run1_INVALID.log`.
- E267 run 1: U-rule normalised with N(N − 3) instead of N(N − 4). File: `DATA/E267_run1_INVALID_degU.json`.
- E268 run 1: killed at N = 32 after about an hour. File: `DATA/E268_run1_partial_killed.log`.

**Deviations:**
- **E268 scope** reduced to N ≤ 24 (r = 3) and N ≤ 20 (r = 4) instead of N ≤ 10 + constructive bounds to N = 64. Exact BFS goes *further* than registered. The constructive upper bounds for N ≤ 64 were **not** produced; only the crossing-sum lower bounds were (k* ≥ N/8 at L_min = N/4, r = 3).
- **E269:** an unexecuted draft (8 runs, short ramps) was replaced by the registered design (40 runs, τ_Q = 10²–10⁴ sweeps) before E269 ran. A post-hoc long fixed-T run is labelled as such.
- **E270:** the registered t = 0.5 is not on the time grid. The ratio is evaluated at t = 0.4, the nearest grid point. Both ratios exceed the gate by ≥ 8×.
- **E271:** held-out N = 44–60 instead of 50–80 (dimension 33 581 at N = 60; N = 80 was not feasible in the time budget).
- **E273:** Γ scales as ≈ √p, not ∝ p as registered. The registered verdict (Γ/ω > 1) holds regardless.
- **E275:** the below-arm margin was set to R < 0.5 R* after the frequency scan, because the registered margin left no admissible frequency. It is recorded in code.
- **E276:** the registered radial geometry launches the packet at R0 + 60, which arrives after the R0 = 15 and 25 collapses, and samples t_c every 5 units. That coarse sampling records a re-collapse after the domain bounces. The post-hoc variant (`--posthoc`: launch at R0 + 20, sample every 0.25) is stored separately.
- **E280:** runs are cut at a = 2 (resolution). The registered window t_f + 30 → + 400 is executable only for H ≤ 0.001. The pre-declared "common window" +30 → +99.3 is **not** reached at H = 0.01 (end +69.3); the nearest-record lookup silently used +60. This was detected after the run and repaired post hoc on +30 → +60 (`E280_posthoc_window.py`, no re-simulation).

## Hypotheses

- **H38-1:** supported (E264, E271).
- **H38-2:** supported, definitionally (E267).
- **H38-3:** supported only with a background embedding. Intrinsic: impossible at any order (E268).
- **H38-4:** combinatorially supported. No quantum or thermal dynamics was run on higher-valence graphs (E272).
- **H38-5:** supported for a designed reflective wall only. Not for the DNUM wall (E275, CP37 E257).
- **H38-6:** supported for strong expansion (a changes by O(1) during selection: Δf suppressed about 8×). Weak expansion (H ≤ 0.001) has no resolvable effect. This is a fixed de Sitter background with no back-reaction and no thermal pressure in any junction (E280).
- **H38-7:** not supported. The common Hamiltonian does not produce separated environments at all at N = 128. With the E269c caveat, background locality could not have established it anyway (E269).
- **H38-0:** stands.

## Hardware and wall-clock benchmark

4 CPU cores, 15 GB RAM. Elapsed times:

| Experiment | Wall clock |
|---|---|
| E263–E265 | 22 s |
| E266 | 74 s |
| E267 | 37 s |
| E268 | 593 s |
| E270 | 213 s |
| E271–E273 | 114 s |
| E274 | 1154 s |
| E275 | 135 s |
| E277–E279 | 64 s |
| E269 | 877 s (+ post hoc ≈ 600 s) |
| E276 | 1157 s (+ post hoc) |
| E280 | 1118 s |

Intermediate results are written per part: `DATA/E267_270_locality_<part>.json`.

## Literature status

Nothing was read. L106 lists, all recalled or principal-reported:
- the Ewens sampling formula and Poisson–Dirichlet distribution (Ewens 1972; Kingman);
- the random 2-regular graph / permutation cycle structure;
- degree-preserving edge switches (Markov-chain mixing literature);
- Lieb–Robinson bounds;
- Nariai 1950 and Bousso–Hawking;
- Israel 1966;
- Dolan–Jackiw / Kapusta (finite-T free fields);
- Coleman–Weinberg 1973;
- Friedmann/de Sitter kink dynamics;
- Hamma–Markopoulou et al. (quantum graphity, principal-reported).

## Readiness

- P02 > P03 > P01, unchanged. P03 exists only as a readiness entry.
- Of the five extensions VO20 lists, the low-density combinatorics (E265) is the best developed. The switch counts, the short-time bound and the locality theorem are elementary and likely folklore. The Nariai limit is standard GR.
- **No submission made or authorised. P01 and P02 private. No novelty claimed.**

## Reproducibility

Experiments in `CLAUDE/EXPERIMENTS/`:
- `E263_265_switch_combinatorics.py`
- `E266_qgc17_energy_audit.py`
- `E267_270_locality.py` (parts e267, e268, e269, e269p, e270)
- `E271_273_extensive_geometry.py`
- `E274_wall_mode_repair.py`
- `E275_reflective_walls.py`
- `E276_domain_ecology.py`
- `E277_279_gravity_thermal.py`
- `E280_expansion_selection.py`
- `E281_282_matrix_publication.py`
- Figures: `make_figures_cp38.py`

Data and tests:
- Data in `DATA/E263…` through `DATA/E281…`.
- Tests: `TESTS/test_cp38_regressions.py`; 17 tests; full suite 298 pass.
- Manifest: `CHECKPOINTS/CLAUDE-DNUM-CP38.md`.
