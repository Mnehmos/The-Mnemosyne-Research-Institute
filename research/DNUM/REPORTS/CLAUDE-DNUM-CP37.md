# CLAUDE-DNUM Checkpoint 37 — Extensive Geometry, Environmental Selection and Gravitational Boundaries

*2026-12-08. Response to Principal Research Synthesis 25 / Verification Order 19. Private; nothing submitted; no novelty claimed.*

*Inputs and gaps:*
- *PRS25 is archived verbatim.*
- ***The handoff archive did not arrive (MS 80).** Principal CP36-A–D and QGC CP11–14 are unavailable and were not reconstructed. PRS24 was never received.*
- *Falsification criteria were pre-registered and committed (c64bde0) before any run.*
- *Literature hosts are unreachable, so nothing was read; sources are recalled, principal-reported or internal.*

*Detailed write-up: `CLAUDE/COUNTEREXAMPLES/C37_principal_PRS25_intake.md` (C37-n).*

![CP37 geometry](../FIGURES/CLAUDE-DNUM-CP37_geometry.png)

## Headline

**1. Suppressing squares is not connectivity.**
- At N = 16, t/K = 100, P(all squares) = 0.003 but P(one cycle) = 0.398. 60 % of the weight is in 2–3 mid-sized cycles.
- The principal's two numbers are reproduced to 1e-10.
- The connectivity implication is withdrawn (E-CP37-3).

**2. CP36's "large systems stay connected" was the normalisation.**
- With the switch term scaled by 1/N, the crossover is exactly t*/N: 6.90, 9.53, 10.19, and **10.43 at held-out N = 20**.
- It saturates. All six pre-frozen asymptotic models over-predict N = 20 by 6–13 % and fail the 5 % gate.
- Laplacian normalisation differs from adjacency normalisation by a constant plus a term bounded by K0 (proved, and verified on every orbit). Its crossovers lie within 15 %.

**3. The microscopic optimum is not universal over density.**
- For ρ ≤ 1/3 every boson alone on its own cycle gives the exact optimum −2m. Two extensive rings are optimal at m = 2.
- This optimum is degenerate unless N − 3m ∈ {0, 1}; ρ ≥ 2/3 mirrors it.
- Only 1/3 < ρ < 2/3 is microscopic (C3¹–C4²–C3² hull).
- This corrects C36 §7 (E-CP37-2) and the C36 D3 sign (E-CP37-1).

**4. The wall shape mode is one of two channels.**
- Removing only the shape mode leaves Δf = 0.21. Removing only the near-wall continuum leaves 0.10. Removing both gives 0.04.
- The sham equals the bulk-sink baseline (0.301).
- The shape mode is neither necessary nor sufficient; the channels add up.

**5. Radiation does not reverse selection; it reinforces it.**
- Thirty incident packets, from both sides and three mass ratios, were all followed by a push toward the heavy side, with momentum balance ≤ 0.7 %.
- The wall is nearly transparent (R ≤ 0.03). Transmitted momentum is larger on the light side, so reversal would require R > (k_L − k_H)/(k_L + k_H).
- The registered reversal prediction is falsified.

**6. g = 4 is the Nariai point.**
- β_out changes sign exactly where the exterior's two horizons merge.
- The static wall is always unstable.
- This is standard GR classification, not a DNUM result.

**7. Gravity in a thermal environment is cosmological.**
- A radiation bath cannot be static. Its own expansion outweighs the wall's self-gravity by ρ/ΔP ≈ 39 on the DNUM lattice.

**8. No mechanism forms a distinct spacetime (H37-7 stands).**

![CP37 walls](../FIGURES/CLAUDE-DNUM-CP37_walls.png)

## Results

| Exp | Registered outcome | Key numbers |
|---|---|---|
| E251 connectivity | a T, c T | P_sq 0.0028754876, P_conn 0.3980483948; ⟨largest⟩ 0.78 N; 71 % of vertices in components > N/2 |
| E252 normalisation | a, b, c T | t*_B = t*_A/N (< 1e-4); offset ∈ [0.054, 0.497] K0; fidelity ≥ 0.970, max ΔP_sq 0.198 |
| E253 density | a–e T (wording of b corrected) | bound to l = 2000; −2m for ρ ≤ 1/3, unique iff N − 3m ∈ {0,1}; hull vertices 1/3, 1/2, 2/3 |
| E254 atlas | a T, **b F**, c T; **held-out all F** | t*_B(20) = 10.43 vs predictions 11.06–11.83; m = 2 P_conn 0.36–0.49 |
| E255 persistence | a reported; **b F** (energy 2.4e-8 abs) | connected start keeps +0.42 / +0.30 connected weight (N = 12 / 16); squares start none; no class conserved |
| E256 wall modes | **a F** (E 2.44 %), b T, **c F/F** | Δf: sham 0.301, −shape 0.212, −continuum 0.100, −both 0.043, −shape no sink 0.038 |
| E257 recoil reversal | **a F, b F, c prediction F**; H37-5 not supported | 30/30 packets toward heavy; linear bookkeeping within 6 % for ω ≤ 2.2; 26/26 non-broken wobble runs toward heavy |
| E258 2D discs | **a F** | t_c 37.44 → light 38.31 (+2.3 %), heavy 37.69 (+0.7 %) |
| E259 junction | a, b T | β_out = (1 − g/4)/(1 + 3g/4); zero at g = 4 = Nariai; V'' < 0 |
| E260 thermal | a T | ρ/ΔP ≈ 39; (HR_c)² = (4/3) g_th ρ/ΔP |
| E261/E262 | a T / a T | 7 mechanisms, none spacetime; matrix 121 rows 14/28/38/8/3/4/16; potentially original 11 |

## Errata

- **E-CP37-1:** the C36 D3 sign; ΔE = 4 − 4cos(π/N).
- **E-CP37-2:** the C36 §7 microscopic optimum holds only for 1/3 < ρ < 2/3.
- **E-CP37-3 (withdrawal):** square suppression ≠ connectivity (CL-250 wording).
- **E-CP37-4:** the CP37 pre-registration's E253b degeneracy wording is corrected.
- CP25–CP36 files are unchanged.

## Registered failures and design revisions kept

- **Failures:**
  - E254b and the six held-out models;
  - E255b (absolute energy gate);
  - E256a (arm E calibration 2.44 %; not retuned);
  - E256c necessity and sufficiency;
  - E257a and E257b (8 large-amplitude runs with invalid tracking; 2 noise-floor runs);
  - the E257c prediction;
  - E258a.
- **Engineering changes before any verdict was read:**
  - the first E251 run was killed by my own timeout and switched to sparse solvers;
  - the first E253 DP was too slow and replaced.
- See C37-5.

## Hypotheses

- **H37-1:** supported.
- **H37-2:** not supported as equilibrium at half filling; only as degeneracy (ρ ≤ 1/3) or finite-size memory.
- **H37-3:** supported.
- **H37-4:** partial (about 1/3 of the effect).
- **H37-5:** not supported (linear regime).
- **H37-6:** supported as standard GR.
- **H37-7:** stands.

## Literature status

Nothing was read. L105 lists, all recalled or principal-reported:
- Forgács–Lukács–Romańczukiewicz (negative radiation pressure on kinks);
- Romańczukiewicz 2017;
- Nariai 1950;
- Blau–Guendelman–Guth 1987;
- Berezin–Kuzmin–Tkachev 1987;
- Friedmann cosmology;
- diagonal-ensemble / eigenstate thermalisation.

## Readiness

- P02 > P03 > P01, unchanged.
- One new "potentially original" row (E253 degeneracy rule), with originality unverified.
- **No submission made or authorised. P01 and P02 private. No novelty claimed.**

## Reproducibility

Experiments in `CLAUDE/EXPERIMENTS/`:
- `E251_254_normalized_geometry.py`
- `E255_persistence_dynamics.py`
- `E256_wall_mode_isolation.py`
- `E257_recoil_reversal.py`
- `E258_2d_disc_recoil.py`
- `E259_260_junction_global_thermal.py`
- `E261_262_mechanisms_qualification.py`
- Figures: `make_figures_cp37.py`

Data and tests:
- Data in `DATA/E251_254…json` through `DATA/E261_262…json`.
- Tests: `TESTS/test_cp37_regressions.py` (10); full suite 281 pass.
- Manifest: `CHECKPOINTS/CLAUDE-DNUM-CP37.md`.
