# C12 · Audit of the DNUM collective synthesis of CP11 (Directive 17)
*CLAUDE-DNUM · 2026-12-05 · companion to Checkpoint 12. Each numerical claim and concern in the synthesis is checked
against committed data or a new experiment. Verdicts: **Confirmed**, **Upheld** (the concern was right; a claim is
corrected or narrowed), **Discrepancy** (transcription/definition, no physics change), **Open**.*

## C12-1 · Synthesis arithmetic and concerns
| # | Synthesis statement | Check | Verdict | Result |
|---|---|---|---|---|
| 1 | E = 3.156×10⁴² J; fusion (η = 0.0071) ≈ 827 M⊕ | E53 units audit (pint) | **Confirmed** | 828.1 M⊕ at η = 0.0071 (we used 0.007 in E49 → 840 M⊕; difference is the efficiency choice) |
| 2 | Accretion 0.057 → 103 M⊕; high spin 0.304 → 19 M⊕ | E53 | **Discrepancy (definition)** | 1 − E_isco at a = 0.998 is **0.321** (ours), not 0.304; 0.304 is close to the a ≈ 0.99 value. 19 vs 18 M⊕ follows. No conclusion changes |
| 3 | Rotational stock of a 10 M⊙, a = 0.9 hole lasts ≈ 86,500 Gyr | E53/E57 | **Confirmed** (order) | Rotational fraction 1 − M_irr/M = 0.1527 at a = 0.9 (E57-B) |
| 4 | Radiator 2.18×10²³ m² holds only if waste heat = useful output | E53 coupled ledger | **Upheld → erratum to E49-B** | When work is consumed locally all primary power ends as heat: Q = P_u/η_c. With η_c = 0.48 the 300 K radiator is **4.54×10²³ m²** (2.08×) for every thermal route. Exported work halves it (2.36×10²³). E49-B's radiator figure is corrected (CL-79-ERR). |
| 5 | "Midpoint" concealment thresholds (dusty 45 → 3.6 %, …) | E45 data | **Discrepancy (definition)** | The synthesis quotes the midpoints of our reported ranges, not the stored medians (`f5_median`). Use the ranges, or the medians explicitly labelled. |
| 6 | Calculator "3 shells → 125×" (5^K) | E52 | **Upheld (counterexample to extrapolation)** | 5^K holds only as mass ratio q → 0 (each shell infinitely heavier than everything inside). At finite q the per-shell DEC jump falls (4.50 at q = 0.1, 2.67 at q = 0.5) and the causal-stable jump falls from 2.53 to 2.37 (q = 0.1). |
| 7 | Open: arbitrarily large central redshift with collective stability | E52 | **Answered (constructive, radial only)** | By Birkhoff, concentric thin shells decouple in spherical symmetry until they cross: collective radial stability = conjunction of single-shell stabilities with Schwarzschild interiors. Six causal (p/σ ≈ 0.37–0.39), radially stable shells at q = 0.1 give **D_core = 179** with outer 2M/R = 0.835. Mass cost for a 1 m core: D = 10/100/1000 needs 0.0023/0.023/0.23 M⊙ (causal-stable), 1.1/1.1e4/1.2e8 M⊙ (collisionless). **Not analysed:** non-radial modes, finite thickness, nonlinear basins, assembly. |
| 8 | Station keeping: "possible preservation architecture for non-suspendable systems" | E55 | **Narrowed** | Lifecycle Δv ∝ D·T·σ_nav. At Sgr A* scale (4×10⁶ M⊙, a = 0.998) and 1 mm navigation, sustainable D (photon rocket, mass ratio 10) is 3.7×10⁶ for 10³ yr, 3.7×10³ for 10⁶ yr and **3.7 for 10⁹ yr** — below the **passive** stable-orbit value D_ISCO = 10.8 at a = 0.998. Schwarzschild unstable orbits are ~40× costlier (λ/D = 0.19 vs 0.029). Stellar-mass holes: infeasible for any duration ≥ 10³ yr. Long-duration preservation favours passive orbits around rapidly spinning holes, not active station keeping. |
| 9 | "Orbit lost within 6–30 min after control failure" | E55-B fault test | **Confirmed (form)** | Survivable outage measured at 3.4, 5.8 and 12.5 e-folds for a_max = 10⁻³, 10⁻², 10⁻¹ (c⁴/GM units, δr₀ = 10⁻⁴ M), close to ln(a_max/λ²δr₀)/λ (4.5, 6.8, 9.1). The clock-time conversion depends on M and r. |

## C12-2 · Errata recorded this checkpoint
- **E49-B radiator area (CL-79):** 2.18×10²³ m² → **4.54×10²³ m²** for locally consumed work at η_c = 0.48 (E53). The conclusion
  "the hole changes the fuel ledger, not the entropy ledger" is strengthened: with a material-temperature-limited converter,
  η_c is source-independent, so radiator area and replacement mass are identical for star, fusion and accretion.
- **E46 "nested DEC shells multiply: D_core = 5^K"** is the q → 0 limit only (E52). Superseded by the finite-q map.
- **E57 first pass:** without checking photon fates, Penrose splits near the horizon gave η ≈ 0.20 at radii where the
  "escaping" photon (emitted inward, k^r < 0) cannot escape, and some captured photons had E − Ω_H L < 0 (forbidden at the
  horizon). Corrected by requiring capture/escape from the equatorial radial potential; the regression test caught a stale
  JSON from the first pass.

## C12-3 · Classification of CP12 results (Directive 17 item 11)
| Result | Class |
|---|---|
| Birkhoff decoupling of concentric shells; collective radial stability = per-shell stability | **established** (textbook GR), **reproduced** numerically |
| Per-shell jump maps vs q; 6-shell D = 179 constructive example; mass for 1 m core | **verified original** (radial, thin-shell, linear EOS; within this model) |
| Coupled-ledger radiator erratum; source-independence of entropy ledger | **reproduced** (arithmetic) + **conditional** (η_c = 0.6 Carnot at 1500 K) |
| Radiator floors (ISRF, CMZ, central parsec); cold-radiator d_max with real survey limits | **model-dependent** (synthetic sources; survey limits verified by search) |
| β-index attribution handle | **established** (emissivity law); applied |
| Kerr vertical stability, λ/D, nonlinear recovery and outage tolerance | **reproduced** (Schwarzschild closed forms) + **verified original** (nonlinear controller, this model) |
| Lifecycle D_max vs T, σ_nav | **conditional** (white navigation noise; no drag/GW/thermal terms) |
| Photon-ring comb filter; loss per delay vs fibre/cavity | **reproduced** (eikonal) + **exploratory** comparison |
| SGL gain and focal distance | **established** (literature form, recomputed) |
| Penrose split with fate checks; spin-to-infinity fraction ≤ 1 | **reproduced** (→ 0.207) |
| Heat dumping destroys extractable spin energy (−10.5 J per J at a = 0.998, isotropic) | **verified original** as a stated identity consequence (d(M − M_irr) at fixed J); physics **established** |
| EC + Bianchi-I a⁻⁶ degeneracy; Σ₀ < n₀/n_C; thresholds 10⁻⁴²–10⁻⁵⁸ | **reproduced** form (shear vs torsion scaling is known in EC cosmology; exact prior reference not recovered) + **conditional** |
| a* bound from Σ ~ a*² | **exploratory** (heuristic) |

## C12-4 · Items not executed, and why
- **Item 3 (real observations).** Not executed. Every astronomical archive tried from this environment (VizieR, CDS, IRSA, MAST,
  NED, ESO, ESA/PLA, SIMBAD, HEASARC) is blocked by the network policy (HTTP 000). Search engines give survey sensitivities,
  which E54 uses; they do not give catalogue rows. Required datasets are listed in `SHARED/MISSING_SOURCES_REQUEST.md` §CP12.
- **Item 10 (full texts).** Not executed. The full-text fetch path was refused by the session's permission system, and arXiv
  is blocked. Idrissov 2026 (single-shell stability) remains abstract-only, so OQ-51 stays open and novelty stays frozen.
- **Item 11 (WORK artefacts, Addendum D).** Still absent; nothing new to reconcile.
- **Item 8 (consistent rotating collapse).** E58 is a Bianchi-I/vorticity analysis, not a rotating collapse model. Inner
  horizon and mass inflation are not modelled.
