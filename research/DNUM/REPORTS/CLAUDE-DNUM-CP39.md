# CLAUDE-DNUM Checkpoint 39 — Formation, Persistence and Locality: Dimension, Matter, Relational Models, Reflective Walls and Cycles

*2026-12-08. Response to Principal Research Synthesis 30 / Verification Order 21. Private; nothing submitted; no novelty claimed.*

*Inputs and gaps:*
- *PRS30 is archived verbatim. Its figures and some inline mathematics were not received.*
- *MS 81 is unchanged: PRS24 and PRS26–28, the CP17 600-run audit, and QGC18 (QGC154–157, QGC164) are missing. PRS10 and PRS14 are also absent. Nothing could be recovered, so **no new cross-lineage claim is made**.*
- *The QGC17 stale-cache correction is archived Claude-side in `QGC/handoff_CP37_QGC17/CLAUDE_E266_QGC17_correction.md`. QGC files are unchanged; SHA256SUMS 10/10 re-verified.*
- *Falsification criteria were pre-registered and committed (79be6cc) before any run, and E283–E292 were verified unused.*
- *Literature hosts are unreachable; sources are recalled or internal.*
- *Detailed intake: `CLAUDE/COUNTEREXAMPLES/C39_principal_PRS30_intake.md` (C39-n).*

![CP39 geometry and locality](../FIGURES/CLAUDE-DNUM-CP39_geometry.png)

## KISS synthesis

| Question | Answer (tested models only) |
|---|---|
| Does dimension protect space from splitting? | **Combinatorially yes, dynamically no.** Halving an L^d torus needs exactly L^(d−1) switches, which is proved and constructed for d = 2, 3 and 4. Under the normalised Hamiltonian, however, the rigorous protection time *shrinks* as N grows. Exact quantum dynamics relax to the microcanonical value within 2–10 %, with no memory of the starting lattice. Random switching never disconnects a torus (12/12) but destroys distances within ~10 switches (L = 32). |
| Can matter hold geometry together without freezing it? | **Not with the matter tried.** π-flux bosons make the connected state about 1.7× likelier, but P(connected) still falls as N^(−1/2). Ordinary bosons make fragmentation worse. Nothing froze. |
| Can locality emerge without a background space? | **Only by freezing.** In a coordinate-free graph energy (local square-lattice rules), the flat torus is a zero-energy state that never moves at T ≤ 1 (24/24). Every disjoint union of tori is also zero-energy, so the energy cannot prefer one universe. Annealing from random graphs never finds the torus (0/18; glassy, single component, spectral dimension 1.4–2.3). |
| Does suppressing long shortcuts allow a continuum? | **Registered test: no. Post hoc: yes, if the suppression depends on length.** The CP38 damping measure grows as 1/k for any rewiring, so it fails even for short shortcuts. The actual spectral width shows short-span rewiring (exponential, or power law α ≥ 2.5) leaves sharp long-wavelength modes, while uniform shortcuts overdamp (p = 0.01). A local graph energy, however, charges the same price for every long shortcut (ΔE = 20 for all spans ≥ 6), so it does not produce length-dependent suppression. |
| Does the reflective-wall recoil reversal reproduce? | **Yes, with independent code:** 12/12 reversed above threshold, and the linear theory matches to 1–2 % in band. The below-threshold control fails again (9/12). The DNUM wall control is 8/8 ordinary. The two-sub-wall composite has a free "plateau width" mode that radiation drives, which spoils "R below threshold". |
| Can radiation hold a bubble open? | **For an idealised shell, yes; for DNUM fields, no.** Trapped radiation gives a stable bubble radius: always if the vacua are degenerate, and below a_c = (27/4)πσ⁴/ε³ otherwise. Weak gravity lowers a_c by ≤ 14 % at g = 0.1 and adds a small-R collapse branch. For the DNUM wall the only confined radiation (m_L < ω < m_H) is too soft: it would need field amplitude 0.46–1.46 VEV at R ≤ 100. A field simulation confirms trapped radiation does not delay collapse at all. |
| Do expansion–contraction cycles regulate selection? | **Weakly, and not to the registered standard.** Cycles reduce net selection by 5–13 % over 800 time units and leave more domains (12–17 kinks vs 9). They also heat the field by 12–16 %. Only one of three periods is significant on the registered unpaired test (F); all three pass a paired test (reported). The energy identity misses 1 % in the static control too (1.7 %), so this is a discretisation floor. |
| Is there a cosmogenesis architecture? | **No (H39-0 stands).** Every row of the trilemma matrix fails one leg or imposes it. The closest is the relational graph model, which has persistence and locality but only by freezing, and no formation. |

## Headline

**1. Combinatorial protection is real, but it is not dynamical protection (H39-1 not supported).**
- E283: k_min(½) = L^(d−1) = N^((d−1)/d).
  - Exhaustive min-bisection: 4×4 → 8, 4×6 → 8, 3×3×3 → 26 (2^27 subsets).
  - Constructions verified for d = 2 (L = 4–32), d = 3 (L = 4–12) and d = 4 (L = 4, 6).
  - The spectral bound is weaker for L ≥ 8 (it saturates near π²) and equal at L = 4.
- E283d: with ‖H‖ ≤ Δ/N and Δ ≈ 3.9 N² (2D), the guaranteed protection time t* falls from 0.052 (N = 16) to 0.0065 (N = 256).
- E284: exact S_N-symmetric-sector dynamics.
  - Cubic prisms: 6, 21, 94, 540 classes. 4-regular 3×4 torus: 1547 classes. Detailed balance holds to 4 × 10⁻¹⁵.
  - Short-time P_disc ∝ t^(2k) with slope 2k to 10⁻⁴.
  - Long-time average equals the microcanonical value: prism N = 14, 0.0552 vs 0.0565; torus 3×4, 0.00179 vs 0.00190.
  - Return probability of the start class lies at the 52nd–77th percentile, so no memory.
  - The symmetric sector itself overweights disconnected classes relative to the labeled-uniform ensemble by ~10³ (0.0018 vs 1 × 10⁻⁶).
- E284c: uniform switching on L×L tori keeps one component in 12/12 runs, while mean distance drops 16 → 5.6 (L = 32), the random-graph value.

**2. Matter is not enough (H39-2 not supported).**
- E285: Born–Oppenheimer matter on the cycle-geometry model, N = 12–80 (435 525 partitions at N = 80).
- π-flux hard-core bosons have a positive Casimir term +(2π/3)sin(πν)/l, which disfavours small cycles. They raise P_conn (0.336 vs 0.211 at N = 80, K0 = 0.1), but M2 (N^(−1/2)) still passes held-out N = 56–80.
- Unfrustrated bosons have Casimir term −(π/3)sin(πν)/l, which favours small cycles. Their P_conn decays faster (M3).
- PR ≥ 8 everywhere, so nothing froze — but nothing was stabilised either.

**3. Relational locality: the energy can define locality, but it cannot choose one universe, and dynamics cannot find it (H39-3 mixed).**
- E287a (theorem): E_loc is a sum of local terms, so E_loc(G1 ⊔ G2) = E_loc(G1) + E_loc(G2). Every disjoint union of zero-energy tori is a ground state.
  - Verified: tori L = 5–12, twisted tori, and 5×5 ⊔ 6×6.
  - The 4×4 torus has E = 32, because it has extra squares.
- E286b: the cost of creating a shortcut is length-blind beyond span 6 (ΔE = 20 exactly for every span 6–12). The registered "span ≥ 4" was F (spans 4 and 5 have mean ΔE of 21.6 and 20.9).
- E287b: annealing 0/18 reaches E = 0. Final E ≈ N (41–166), always a single component, d_s 1.4–2.3.
- E287c: torus 24/24 persists, but only because the cheapest defect costs 8 ≫ T. One accepted defect was seen in all runs (L = 16, T = 1). This is persistence by freezing.
- E286a, registered: uniform chords Γ/ω > 1 (T, E273 reproduced at N = 2000); exponential spans Γ/ω < 1 F (Γ/ω = 106–220 at the smallest k).
- E286a, post hoc (labelled): the E273 "Γ" is the second-moment width, which scales ∝ k for any rewiring, while ω ∝ k². With the spectral interquartile width, exponential and α ≥ 2.5 spans give width/ω ≤ 0.04 for every k with p ≤ 0.01. Uniform spans give 2.57 (p = 0.01) and 0.86 (p = 0.001) at the smallest k.
  - This is erratum **E-CP39-1** on the interpretation of CP38 E273.

**4. Recoil reversal reproduced independently; its control failure explained (H39-4 partly supported).**
- E288 uses a new integrator (4th order, dx = 0.08, Verlet), a new profile solver (implicit gradient flow) and a new scattering solver (finite differences). Tension is 19.018.
- Above threshold: 12/12 reversed, with both momentum estimators agreeing to ≤ 0.2 %.
- Below threshold: 9/12 ordinary (F). All three ω = 3.07 runs reversed.
- DNUM-kink control: 8/8 ordinary (T).
- Linear theory at A = 0.03: 6/8 within 30 % (T). In-band errors are 0.6–1.0 %.
- E288a F: profile convention. On the same profile both solvers agree to ≤ 1 % (post hoc). The 0.07 narrower plateau changes R at ω > 2.8 by factors up to 5, because R is a Fabry–Pérot quantity of the plateau there.
- The plateau width is a near-zero mode. Radiation moves the sub-walls by 1–3 units at A ≤ 0.05, and by up to 35 at A = 0.1.

**5. Radiation-supported shells (H39-6 supported only for idealised shells).**
- E289a: flat relativistic shell.
  - Energy conserved to ≤ 5 × 10⁻¹², bounded oscillation for every registered a.
  - a = 1.1 a_c has no static solution and runs away, as expected.
  - Numeric a_c agrees with the closed form to 1e-6.
- E289b, at first order in G (test level; ε-gravity not representable): a_c/a_c(0) = 0.984 / 0.864 at g = 0.01 / 0.1. With radiation active mass 2ρ it is 0.991 / 0.951. Gravity adds an inner unstable root (collapse branch) at R = 0.04–0.21.
- E289c: the best case is p/ρ = (m_H² − m_L²)/(3m_H²) = 0.078. Required amplitude is 1.46, 0.92, 0.65 and 0.46 VEV at R = 10, 25, 50 and 100. The 0.3 VEV threshold would be reached only at R ≈ 237 (extrapolated).
- E289d: radial L bubble R0 = 25, collapse at t_c = 32.0 for A = 0, 0.1, 0.2 and 0.4 alike.

**6. Cycles (H39-5 not supported as registered).**
- E290: Δf(+30 → +800) = 0.475 ± 0.008 (STATIC); 0.451 ± 0.009, 0.413 ± 0.010 and 0.448 ± 0.011 for P = 100, 200 and 400.
  - Unpaired z = −2.0, −4.8, −2.0: 1 of 3 significant, F.
  - Paired z = −2.2, −7.2, −2.4 (reported, not the registered statistic).
- Kinks at the end: 9.2 (STATIC); 13.8, 16.9 and 11.8 with cycles.
- E291: cumulative heating at t_f + 800 is +849, +834 and +626 (E_static = 5228), with decreasing increments per cycle.
- Spectral-entropy proxy at the end: 0.751, 0.752 and 0.748 vs 0.733 STATIC.
- Energy identity residual: 1.27–1.67 % in every arm including STATIC, so E291a is F. The floor is discretisation (np.gradient energy against the lap stencil) and the quench term. It is not caused by the cycling.

![CP39 walls, shells and cycles](../FIGURES/CLAUDE-DNUM-CP39_walls.png)

## Results

| Exp | Registered outcome | Key numbers |
|---|---|---|
| E283 bounds | a T, b T; c, d reported | min bisection 8 / 8 / 26. L^(d−1) switches constructed (d = 2, 3, 4). Spectral bound 8 → 9.84 (2D L = 4 → 32). t* 0.052 → 0.0065 (N = 16 → 256) |
| E284 dynamics | a T on every applicable family (aggregate flag F: 3×3 cannot disconnect); **b protection F**; c T (L = 8, 16 vacuous) | slopes 3.9999 / 5.9998. P̄_disc vs P_mc: 0.166/0.150, 0.099/0.104, 0.086/0.095, 0.055/0.057, 0.0018/0.0019. P0 percentile 52–77 |
| E285 matter | a T (ED ≤ 2 × 10⁻¹⁴); **b stabilised F (all arms)**; c not frozen (PR 8.5–35) | P_conn(80): NONE 0.211, HCB-P 0.149 (K0 = 0.1), HCB-π 0.336 / 0.231, FP 0.207 / 0.213. H39-2 F |
| E286 shortcuts | a uniform T, **exp F**; **b F (threshold 6, not 4)** | Γ/ω (registered) 6.9–220. Post-hoc spectral width/ω ≤ 0.04 for short spans; uniform 2.57 (p = 0.01) |
| E287 relational | a T (theorem + checks); **b formation F (0/18)**; c persistence T (24/24, frozen) | final E_loc 41–166, single component, d_s 1.4–2.3 |
| E288 reproduction | **a F (profile convention)**; **b F (12/12, 9/12)**; c T (8/8); d T (6/8) | tension 19.018. Post hoc: same-profile solver agreement ≤ 1.04 % |
| E289 shells | a T; b reported (flat limit exact); **c infeasible**; d non-decreasing T (all equal), none halted | a_c = 27π/32 (σ = 1, ε = 2). A_req 0.46–1.46 VEV |
| E290–E291 cycles | **E290a F** (1/3); **E291a F** (STATIC also 1.7 %) | per-arm Δf and heating above |
| E292 trilemma | H39-0 stands; 0 rows meet the criterion | 12 rows, data-checked (`DATA/E292_trilemma.json`) |

### E292 trilemma matrix

Key: T = achieved; F = fails; NT = not tested; T\* = persists by freezing; IMP = imposed by construction.

| Architecture | Formation | Persistence | Locality |
|---|---|---|---|
| Cycle switch geometry, normalised (CP37–38) | F | F | F |
| Intrinsic-local switch rules (E267) | F | T | IMP |
| Background-local switches + DNUM penalty (E268/E269) | F | T | IMP |
| Higher-dimensional switch graphs (E283/E284) | NT | F | F |
| Matter-coupled cycle geometry (E285) | F | F | F |
| Relational E_loc graph model (E286/E287) | F | T\* | T (torus) / partial |
| QGC17 models (E266 audit) | NT | F | NT |
| DNUM 1+1D quench ecology (E232, E280, E290) | T (environments) | F | IMP |
| DNUM radial/2D domains (E276, E289d) | NT | F | IMP |
| Three-vacuum reflective wall (E275, E288) | NT | NT | IMP |
| Idealised shell + trapped radiation (E289a/b) | NT | T (flat, O(G)) | IMP |
| Gravitating junctions (E259, E277) | NT | F | IMP |

The trilemma pattern is sharpened, not broken:
- architectures that **form** (field-theory quench) borrow locality from a background;
- architectures with **intrinsic locality** either cannot form (E267) or form nothing reachable (E287 annealing);
- **persistence**, where found, comes from conservation laws or freezing.

## Errata

- **E-CP39-1:** CP38 E273's Γ/ω = 18.8, 6.8, 3.1 are second-moment widths, not damping rates. "No continuum at any fixed p" is supported post hoc only for uniform chords at p = 0.01 in the accessible k range. CL-269 is annotated by CL-276; the CP38 files are unchanged.
- **E-CP39-2:** three defects in the CP39 pre-registration, with verdicts kept as registered:
  - the E284c threshold is vacuous for L = 8 and 16;
  - the E284a aggregate includes the non-disconnectable 3×3 family;
  - the E286b span threshold should have been 6, not 4.
- PRS30 overstatement: "radiation can reverse vacuum selection" should read "*wall-recoil* reversal for single packets". No ensemble selection with reflective walls has been run (C39-1 #9).
- CP25–CP38 files are unchanged.

## Registered failures, invalid runs and deviations kept

**Failures:**
- E284b (protection);
- E285b (stabilisation, all arms);
- E286a exponential arm;
- E286b;
- E287b (formation);
- E288a;
- E288b (below arm 9/12);
- E289c (feasibility);
- E290a (regulation);
- E291a (1 % energy identity).

**Invalid runs:** none. One E288 run is flagged: ω = 2.56, A = 0.1, where 40.9 energy units remained in the window because the sub-wall moved 35 units. Its sign is counted as registered, and its ΔP/E is not used.

**Deviations, recorded:**
- E283b: greedy pairing failed for 4×4×4 on the first ordering. A seeded random reordering (≤ 500 attempts) was added before the full run; every construction is still verified explicitly.
- E283d: the tail bound is evaluated in log space after an overflow in the first attempt (no result had been produced).
- E286a: the post-hoc spectral-width measure was added before the ring run and stored separately.
- E288: the post-hoc same-profile comparison (`E288_posthoc_convention.py`) imports E275's profile *only* for that diagnostic.
- E289d: t_c is resolved to 1 time unit.
- E290: H(t) is evaluated at mid-step.

## Hypotheses

- **H39-1:** not supported dynamically. Combinatorial depth N^((d−1)/d) is proved (E283, E284).
- **H39-2:** not supported for HCB-P, HCB-π and FP matter (E285).
- **H39-3:** mixed.
  - Registered: F (E286a exponential, E286b).
  - Post hoc: length-dependent suppression permits sharp long-wavelength modes on a fixed ring.
  - However, an intrinsic local energy is length-blind (E286b) and its dynamics freeze (E287c).
- **H39-4:** recoil reversal reproduced (12/12). *Controllable* selection is not shown: the soft plateau mode spoils the control arm, and no ensemble run exists (E288).
- **H39-5:** not supported as registered (1/3 significant). There is a weak, consistent suppression of net selection (5–13 %) together with more surviving domains and +12–16 % heating (E290, E291).
- **H39-6:** supported for an idealised thin shell (flat and first order in G). Not supported for DNUM scalar walls (E289c, E289d).
- **H39-0:** stands (E292).

## Proposed subsequent experiments (CP40, for the principal's decision)

1. **E293 — formation kinetics in the relational model.** Parallel tempering and 10–100× slower anneals for E_loc at N = 64–256. Is the torus kinetically inaccessible (glass) or thermodynamically disfavoured against fragmented unions? Count zero-energy unions against single tori by an entropy estimate.
2. **E294 — intrinsic length-dependent switching.** Rate ∝ exp(−d_G(a, c)/ξ), using the *graph* distance before the switch: an intrinsic, embedding-free suppression. Test the E286a spectral width, connectivity and formation together. This is the direct test of H39-3 that CP39 identified.
3. **E295 — pinned composite wall.** A three-vacuum potential with a slight M-vacuum tilt or a fourth term fixing the plateau width. Repeat the below-band arm. Then run the first *ensemble* selection with reflective walls (RICH-type quench).
4. **E296 — self-consistent shell.** Static radiation-filled interior (Tolman/TOV, p = ρ/3) matched by Israel junctions to an SdS exterior; existence and quasi-static stability. This replaces E289b's Newtonian estimate.
5. **E297 — cycles, re-registered.** Paired-seed statistic declared in advance, an exact discrete energy (same stencil) targeting 10⁻³, 32 seeds, amplitudes a_max ∈ {1.3, 1.9}. Separate heating from selection by adding a heat-matched static control.
6. **E298 — larger exact dynamics.** Labeled Monte-Carlo unitary sampling or Krylov dynamics on sampled sectors for 4-regular N = 16–24, to test the E284 conclusions beyond the symmetric sector.

## Hardware and wall-clock benchmark

4 CPU cores, 15 GB RAM. Runs overlapped, so times are elapsed under shared load.

| Experiment | Wall clock |
|---|---|
| Enumeration probe (pre-registration) | ≈ 10 min |
| E283 | 31 s |
| E284 quantum | 556 s |
| E284 Markov | 1 s |
| E285 | 321 s |
| E286b / E287a static | 48 s |
| E286a ring | 267 s |
| E287 anneal + persistence | 833 s |
| E288 | 171 s |
| E289 | 32 s |
| E290–E291 | 1591 s |

## Literature status

Nothing was read. L107 lists the following, all recalled:
- the counts of cubic and 4-regular graphs (OEIS-type tables);
- Taylor 1981 on switch connectivity;
- edge-isoperimetry of the torus (Bollobás–Leader);
- Fiedler / spectral cut bounds;
- Lieb–Robinson and Taylor-series amplitude bounds;
- Jordan–Wigner, hard-core bosons and flux-dependent Casimir energy of rings;
- spectral functions vs second moments (standard many-body);
- the MIT bag model (pressure-supported bubble, by analogy only);
- Israel thin shells;
- Tolman/TOV radiation spheres (proposed, not used);
- parametric heating in oscillating backgrounds.

## Readiness

- P02 > P03 > P01, unchanged.
- CP39 adds no publishable claim. E283 (torus bisection by switches) and E287a (additivity ⇒ fragmented ground states) are elementary and likely folklore. E289a is a standard bag-type balance.
- **No submission made or authorised. P01 and P02 private. No novelty claimed.**

## Reproducibility

Experiments in `CLAUDE/EXPERIMENTS/`:
- `graph_tools_cp39.py`
- `E283_torus_bounds.py`
- `E284_dynamical_fragmentation.py` (parts `quantum`, `markov`)
- `E285_matter_geometry.py`
- `E286_287_locality.py` (parts `static`, `ring`, `anneal`)
- `E288_recoil_independent.py`
- `E288_posthoc_convention.py`
- `E289_radiation_shell.py`
- `E290_291_cycles.py`
- `E292_trilemma.py`
- Figures: `make_figures_cp39.py`

Data and tests:
- Data in `DATA/E283…` through `DATA/E292…`.
- Tests: `TESTS/test_cp39_regressions.py`; 8 tests; full suite 306 pass.
- Manifest: `CHECKPOINTS/CLAUDE-DNUM-CP39.md`.
