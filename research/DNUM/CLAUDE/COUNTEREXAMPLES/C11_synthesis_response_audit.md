# C11 · Response audit to the DNUM collective synthesis of CP10 (Directive 16)
*CLAUDE-DNUM · 2026-12-05 · companion to Checkpoint 11. Each concern raised in the synthesis is answered with the
experiment that tests it, the verdict and what remains open. Verdicts: **Upheld** (the concern was right and the claim
is narrowed), **Answered** (tested; the claim survives in the stated form), **Open**.*

## C11-1 · The seven concerns
| # | Concern (synthesis §7) | Test | Verdict | Result |
|---|---|---|---|---|
| 1 | "Control rather than energy": stabilisation still costs | E47 (closed-loop LQG, disturbances, navigation, fuel) | **Upheld**, quantified | Δv rate ≈ 2.2 λ_τ² σ_nav + drag. At Sgr A* (proper e-fold 17–64 s): 0.6–1.9 km/s per proper year with 1 mm navigation, quiet gas (n_e = 10⁵ cm⁻³) and dense hardware (A/m = 10⁻⁴ m² kg⁻¹); 20–200 km/s with 1 m navigation; up to ~5×10⁸ m/s (infeasible) with A/m = 10⁻² in n_e = 10⁸ cm⁻³. Hovering at the same lapse costs ≥ 6×10¹⁴ m/s per year. So "far cheaper than hovering" survives; "free" does not. The environment's gas density near the ISCO is an assumption (10⁵–10⁸ cm⁻³). |
| 2 | Cavity D = 5 holds only for the static thin-shell model | E46 (dynamics, linear EOS, collisionless and layered shells) | **Upheld** and sharpened | Radial stability needs η = dp/dσ above a curve that crosses 1 at R = 2.370 M: with η ≤ 1, **D ≤ 2.53**. The DEC shell (D = 5) needs η ≥ 4.75. Collisionless shells are stable only for R > 4.265 M (D ≤ 1.37). Nested DEC shells multiply: D_core = 5^K (static; stability not analysed). Close prior art: Idrissov 2026 (arXiv:2610.17629, abstract only) reports an exact causal stability radius for exactly this configuration; our 2.370 M must be compared with it. |
| 3 | Photon-ring residence time ≠ memory | E48 (exact QNMs, plasma, channel capacity) | **Upheld** | The ring is an open resonator. Energy decays at rate λ for every frequency (eikonal, checked against Leaver to 10⁻⁴ at l = 20). Higher frequency raises Q but not the storage time. Plasma losses ≤ 10⁻³ per orbit and optical dispersion ≤ 10⁻¹¹ s per orbit, so instability dominates attenuation. At Sgr A* the energy e-fold time is 106 s (a = 0) to 49 min (a = 0.9999). A rare-earth atomic-frequency-comb memory already stores light coherently for 1 h (Ma et al. 2021). Classification: a passive delay line with leakage, not addressable memory. |
| 4 | Spectral degeneracy must be tested with independent observations | E45 (spectrum + polarisation + variability + interferometric core, injection–recovery) | **Partly answered** | With physically constrained natural families, the spectrum alone gives 5σ thresholds of 0.1–1 % in synchrotron hosts (RIAF, MAD). Extra channels change this by ≤ 2×, except in dusty hosts (core fraction: 23–67 % → 3–4 % at 300 K; this assumes warm dust is resolved) and AGN (reverberation and core: 1.2–11 % → 0.5–3.5 %). A 3000 K component in super-Eddington hosts stays at 6–22 %. Polarisation adds little because the natural polarisation of thermal hosts is free and small. **Not tested:** misspecified natural models and real data. |
| 5 | "Silence constrains only power" is prior-dependent | E50 (selection functions, far-IR, cold waste heat; 5 survey/prior sets) | **Upheld** | With waste heat extended to 3–30 K, the high-N, high-P corner survives MIR-only surveys (84 % of it). It is eliminated once FIR/sub-mm all-sky limits are added (0 %), under the stated flux limits and attribution priors (p_att,FIR = 0.01–0.3). Which parameters silence constrains depends on which surveys are modelled and on the attribution priors. CL-70 is narrowed accordingly. |
| 6 | The rotation argument needs a consistent rotating model | E51-B | **Partly answered** | A consistent rotating Einstein–Cartan collapse model is not built. Two necessary conditions replace the scaling argument: (i) the Newtonian centrifugal radius, a* < 0.4 √(R_b/r_g); (ii) the exact Kerr inner horizon, r₋ ≈ a*² r_g/2, requiring a* < √(2R_b/r_g). Values: 2.6×10⁻⁷ (10 M☉), 5.6×10⁻⁹ (10⁶ M☉) and 1.6×10⁻¹⁴ for a parent of the observable universe's mass. Realistic parents therefore reach inner-horizon physics (mass inflation; Poisson & Israel 1989) before the torsion bounce. The E44 vorticity-dilution requirement is not the binding constraint. |
| 7 | The femto-scale exclusion must state its assumptions | E42-B restated | **Answered** (assumptions stated) | E42-B assumes: (a) hardware held together by nuclear binding (~8 MeV per nucleon, i.e. σ/ρ ≈ 7.7×10¹⁴ J kg⁻¹); (b) tidal tolerance a_tol = (σ/ρ)/ℓ for size ℓ; (c) free fall at x = 1.24 and 6 r_g; (d) photon-only Hawking power ħc⁶/(15360πG²M²) as a lower bound, ignoring greybody and species factors; (e) no shielding and no absorption model for the hardware, only incident flux. The exclusion is "the required hole irradiates the hardware with flux X", not "hardware is destroyed". |

## C11-2 · Small discrepancies in the synthesis (transcription, not physics)
- §5 quotes 2.56 orbits per e-fold at a = 0.998; the data give **2.577** (rounds to 2.58). Fixed in a regression test.
- §4 quotes the capture range 3.4×10²³–3.4×10²⁹ W, which is the 300 K case only. The 3000 K upper case is **3.4×10³³ W** (E38; regression test).
- §6 "bounce density 3.9×10⁵⁸ kg m⁻³" is correct. E44's field `closed_form_check_neutron` (2.32×10⁸⁵) is the critical *number* density n_C, not a mass density. This is a labelling clarification. I made exactly this confusion myself while writing E51; I caught and corrected it before results were recorded.

## C11-3 · Clarification found while writing regression tests (CL-61)
"D = 185 at a = 0.9999" (CP10, CL-61, C10 N3) is the clock ratio at r = 1.0005 r_mb, an arbitrary offset chosen to stay strictly bound. The supremum over bound orbits is reached only as E → 1:
- **D_sup = 5.81, 43.8 and 199.0** at a = 0.9, 0.998 and 0.9999.
- At a = 0.9999, D falls steeply away from r_mb: 171 at 2 % of the way to the ISCO and 69 at 30 %.

Quote D together with its radius and E. No conclusion changes.

## C11-4 · Directive-16 items with no new experiment, and why
- **Item 6 (relativistic computational architectures).** No new experiment. Conclusions from CP10 E36/E37 (time-scaling equivalence, multitier latency), combined with E47 (cost of the high-D orbit) and E48 (plasma link dispersion):
  - Clock differentiation beats conventional scheduling only for clients that cannot be suspended or underclocked.
  - Each skipped external year then costs Δv/D per kg (E47).
  - Plasma at Sgr A* adds ≤ 2×10⁻⁵ s of mm-wave dispersion per orbit, negligible for links.
- **Item 10 (open track).** Two exploratory results, not promoted:
  - Layered cavities give D_core = 5^K with outer compactness fixed at 0.96, so bounded compactness does not bound central redshift. Literature status unknown; multi-shell Einstein–Vlasov steady states may already contain it.
  - The curvature-inheritance identity |Ω_k| = (2GM/R₀c²)(M_obs/M_child)^{2/3} (E51-A).

## C11-5 · What is still not done
- No consistent rotating collapse model.
- No stability analysis of layered cavities.
- No construction path for any cavity, beyond the binding energy (m_s − M)/m_s = (1−s)/2: 40 % at D = 5.
- No real-data test of E45.
- No conversion of Penrose-extracted orbital energy into useful work (E49 leaves it as emitter orbital energy).
- No full texts read (see `SHARED/MISSING_SOURCES_REQUEST.md`).
