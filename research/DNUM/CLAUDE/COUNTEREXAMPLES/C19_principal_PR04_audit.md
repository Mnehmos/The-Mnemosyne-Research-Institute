# C19 — Audit of DNUM Principal Research Checkpoint 04 (2026-12-06)

Input: `PRINCIPAL/DNUM-Principal-Research-Checkpoint-04.md` (Verification Order 04). Experiments E86–E92 (`CLAUDE/EXPERIMENTS/`, data in `DATA/`). Standalone proof: `MATH/CL127_proof.md`. Regression tests: `TESTS/test_cp19_regressions.py`. Geometrized units unless stated.

## C19-1 Theorem consolidation (item 1, E86)

| Check | Result | Evidence |
|---|---|---|
| Structure equations and both integral identities rederived from the Einstein tensor of the metric (independent of E83 code) | **Confirmed**, symbolic residuals 0 | E86 A |
| Certificate decomposition: v-coefficient −√2/(2√(1−x)), u-slope exactly 1 | **Confirmed** (exact) | E86 B |
| β cubic positive on (0,1] | **Confirmed**: exact root isolation; interval-arithmetic lower bound 0.174 | E86 B |
| disc₊ = σ²(1−σ²)(√2σ−1)²/(2σ⁶) ≥ 0 | **Confirmed** (factored; the unfactored interval bound is loose, −8.8×10⁻⁵, so the factored form is the certificate) | E86 B |
| disc₋ ≥ 0 on σ ≤ 0.37075, B₋ ≥ 0 on σ ≥ 0.29644 (overlapping cover) | **Confirmed**, interval lower bound 5×10⁻¹³ | E86 B |
| Closed form b(x) with b(0) = 0 | **Confirmed** | E86 C |
| **Embedded thin shells (OQ-90)** | **Closed analytically**: across a layer with u → ∞, v = νu, the certificate rate is c(x,ν)u with c = 1 + (√2/2)(1−ν)/√(1−x) ≥ 1, independent of z, so the jump margin ≥ Δx > 0. 400 random embedded layers: min margin 0.016, margin − Δx ≥ −4.6×10⁻⁵ (O(thickness)) | E86 D, proof §6 |
| Sharp construction | Causal isotropic EOS p = ρ − ρ_s; ratio ln D/(2√2K_p) → 1 (0.968 at ρ_c/ρ_s = 10¹⁵) | E86 E |
| Novelty | **Not established.** arXiv/ADS unreachable (DNS blocked by the network policy); prior art at snippet level only | proof §8 |

## C19-2 Cavity-radius coefficient (item 2, OQ-89, E87)
κ := inf M_p/(R_c ln D) (geometrized). Proved κ ≥ 1/(2√2) = 0.354.
- **Weak field (ln D → 0):** linear programme (HiGHS), convergent in N: 0.90531 → 0.90447; Richardson limit **0.90442**; optimal matter extends to 1.81 R_c.
- **Full GR (smooth spline-parameterised configurations, exact quadrature, DEC re-checked at 16 000 points):** admissible ratios 1.012 (ln D = 0.017), 0.816 (0.484), 0.668 (1.149), **0.570 (1.558)**, 1.194 (3.19; search weaker there), none found for ln D 6–8. Hence **0.354 ≤ κ ≤ 0.570**. The ln D dependence is not monotone in the search results, which reflects optimiser reach, not physics; κ remains open.
- **Failed method (reported):** coarse trapezoidal collocation (N = 60, SLSQP) reported 0.523/0.370/0.418; accurate re-integration showed DEC violations 0.48/0.37/0.10 and z_end ≠ 0. Artifact, same class as the E83 HJB failure.

## C19-3 Resource–access inequality (item 3, E88 A)

| Statement | Verdict |
|---|---|
| D ≤ min[exp(2√2GM_p/(c²R_c)), c t_RTT/(2R_c)] | **Confirmed as necessary**: the first from CL-127, the second from the flat-cavity round trip (CL-129). Not sufficient (no construction attains both) |
| Widget (5 M_J, 1 s, 1 m) | **Reproduced**: binding = latency, D_latency = 1.499×10⁸ |
| Distributed nodes / finite operational volume | Inner radius of an operational volume V_op at the cavity wall: δ_min = R_c − (R_c³ − 3V_op/4π)^{1/3}; all node-to-node latency scales by D (constant lapse) |
| Envelope transit (OQ-88) | **Not proved.** Carried |

## C19-4 Volume and material bounds (item 4, E88 B, C)
- V_p ≥ c²R_c ln D/(2√2Gρ_max) confirmed (proper volume ≥ M_p/ρ_max). At R_c = 1 m, D = 10¹⁰: water 1.1×10²⁵ m³, iron 1.4×10²⁴, osmium 4.9×10²³, white-dwarf matter 1.1×10¹⁹, nuclear 4.8×10¹⁰ m³.
- **Strength bound (|p| ≤ ερc²):** ln D ≤ (1+ε)K_p/√(1−x_max); maximal compactness of closed configurations found: x_max ≈ 8ε for small ε (0.008, 0.074, 0.199, 0.417, 0.545, 0.860 for ε = 10⁻³ … 1); compatible with an Andréasson-type 1 − 1/(1+6ε)². Weak materials therefore need radial extent ln(R_out/R_c) ≳ 2 ln D/((1+ε)x_max) − 1, exponentially large in ln D/ε.

## C19-5 Stability (item 5, OQ-91, E88 D)
- Stiff family p = ρ − ρ_s: first mass maximum at ρ_c/ρ_s = 2.02 (ln D = 1.42, ratio 0.636, compactness 0.708); 5 mass extrema to 10¹⁵. Radial zero-mode node counts 0, 0, 0, 1, 4 at ρ_c/ρ_s = 0.20, 1.52, 2.70, 64.5, 10⁶. The 2.70 point (just past the maximum) shows no node — **inconclusive**, the node lies too close to the surface to resolve.
- **Consequence:** the near-sharp CL-127 configurations are radially unstable; on the stable branch the realised ratio ≤ 0.636 for this EOS. The DEC was not used to infer stability.
- **Not advanced:** non-radial modes, anisotropic, elastic, collisionless and tension-supported stability; formation.

## C19-6 Industrial optimizer audit (item 6, E89, 20 000 Monte Carlo draws)

| PR04 / CP18 statement | Verdict |
|---|---|
| E85 central latency 6.7 ns | **Erratum (E85-LAT):** geometry was omitted. Corrected central latency (radiator/collector scale): fusion 304 s, black-hole designs 245 s, hybrid 1302 s, multi-star 2.9×10⁸ s |
| Accretion efficiency (thin disc) | **Revised:** at the Bondi-limited supply the flow is an ADAF; effective efficiency median 0.012 (0.004–0.040). Acquired accretion fuel 5.8×10¹⁸ kg/yr (thin-assumed 1.7×10¹⁷) |
| "Distributed spin 181× lower fuel than distributed fusion" | **Superseded**: acquired-fuel ratio fusion/hybrid-spin ≈ 1.0×10³ (central spin ≈ 1.9×10³); but ≈48 % of spin draws are fully supplied by natural Bondi accretion, so "fuel" there is not manufactured supply |
| "Distributed vs central spin 17.5× lower infrastructure" | **Revised to ≈ 7×** (manufactured mass 3.2×10²³ vs 4.4×10²² kg); central spin is dominated by shielding and its replacement (1.1×10⁴ M⊕/Gyr) |
| PR04.3 lifecycle (25.3/43.5/3349/4588 M⊕) | **Superseded** (medians over 1 Gyr, acquired fuel): spin 4.1, hybrid spin 7.8, accretion (ADAF) 962, thin-assumed 28.6, fusion 7840; stellar 0 acquired but 3870 natural burn. Replacement 600–780 M⊕ for most architectures — **replacement, not fuel, dominates** for black-hole designs |
| Separation of natural host mass from manufactured mass | Done: host mass 2 M☉ (stellar), 12.2 M☉ (black hole) reported separately |
| Sensitivities | Accretion fuel ← m_crit (+0.76), ISM density/f_Bondi (−0.25); spin ← ISM density/f_Bondi (−0.47), η_jet (−0.30); fusion ← burnup (−0.93) |

Probabilities: spin < fusion acquired fuel 1.00; accretion < fusion 0.977. Model caveats as in E85 (parameterised, not a design).

## C19-7 Industrial observability (item 7, primary, E90)
- **Physical capture:** shadow fraction of a black hole seen by a radiator at r: 0.5 at 3 r_g (forces 6×10⁵ K emission for 10²⁶ W), 1.2×10⁻¹⁰ at 2.4×10⁵ r_g (2200 K). Capture is ineffective for stellar-mass hosts.
- **Attribution** (14 bands, 10 % errors, 5 continuous natural classes with luminosity constraints, with/without known distance): single-temperature radiators at 300 K, 60 K, 20 K are **not fitted by any natural class** for any architecture; 1000 K and protostar-like multi-temperature designs fit an **embedded protostar envelope** for fusion, spin and hybrid (not for stellar swarms or accretion hosts, whose extra components break the fit). The camouflage costs ≈ 380× the 300 K radiator area and remains a context anomaly outside star-forming regions.
- Variability, polarisation, spectroscopic and context discriminants recorded qualitatively; **no real-survey validation** (not authorised / sources blocked).
- Detectability at 2.75×10²⁶ W, W3 1 mJy: 8.2 kpc (300 K), 3.6 kpc (1000 K), 69 pc (60 K).
- Verdict: economic advantage (E89) and low attributability coincide only for engineered camouflage at extra mass in environments rich in natural analogues. Synthetic templates.

## C19-8 Relativistic computing beyond equilibrium (item 8, E91)
Refrigeration from a deep facility costs ≥ kT_CMB ln 2 per bit at infinity (rows 1.05×). Directional radiation and shielding do not evade the Tolman/Killing bound T_hw ≥ D T_sky for passive rejection. Ceilings for 300 K hardware: D ≤ 110 (CMB), 1.08 (1 AU), <1 near a 600 K hub. Deep storage worsens Arrhenius degradation in external time; cosmic-ray dose ∝ D per external time. **No intrinsic advantage found.**

## C19-9 Cosmological perturbations (item 9, E92)
Specified bounce: effective LQC bounce sourced by a massless scalar, a(t) = (1+t²)^{1/6} (max a″/a = 1/3 in bounce units; asymptotic check −0.9997 → −1). Tensor modes μ = ah obey μ″ + (k² − a″/a)μ = 0; with V = 0 the dressed-metric scalar potential takes the same form (literature, snippet level — **model assumption**), so scalar and tensor transfer coincide in this model. Bogoliubov |β_k|²: 5.3 (k = 0.03), 1.93 (0.13), 0.84 (0.25), 0.22 (0.5), 0.020 (1), 2×10⁻⁴ (2), ≤ 3×10⁻⁸ above k = 4; Wronskian norm preserved to ≤ 6×10⁻¹⁰. Adiabatic threshold k ≈ 2 k_b.
- **Inherited information:** a pre-bounce Gaussian feature at k₀ = 10 passes unchanged (distortion 1.00); at k₀ = 0.3 it is amplified and distorted (n_out/n_in peak 3.37). Pre-bounce features are recoverable only if the transfer function — i.e. the bounce model — is known, and the bounce imprints its own feature at k ~ k_b.
- **Bounce vs parent–child:** a single-universe bounce of an effective theory; it says nothing about parent–child formation, causal contact or inheritance through a black-hole interior.
- **Erratum (pre-publication):** the first run carried an extra factor of a in a″/a (asymptotic check −57.7); discarded.

## C19-10 Publication (item 10)
Private outline `PREPRINTS/P02/P02_outline_PRIVATE.md`; proof document `MATH/CL127_proof.md`; HJB and collocation failures preserved as methodological warnings. Full-text prior art still not recovered (network). **No submission.**

## C19-11 Errata
- **E85-LAT**: central latency 6.7 ns → 245–304 s (E89).
- **E85 accretion efficiency**: thin-disc assumption replaced by ADAF scaling (E89).
- **PR04.3 lifecycle figures** superseded (C19-6).
- **E92 first run** (a″/a factor) discarded before publication (see C19-9).
