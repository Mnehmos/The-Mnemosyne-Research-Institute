# C04 — Audit of the NEON-CP03 collective synthesis and Directive 06 hypotheses (2026-12-05)

Evidence: `DATA/E17`–`E21`, `E18b`, plus the CP03 data. Source: `NEON/DIRECTIVES/DNUM-Collective-Synthesis-NEON-CP03_and_Directive-06.md`.

## C04-1 · "(1−β)/(1+β) … approaches unity for highly relativistic infall" (synthesis §5) — wrong
The identity (1−β)/(1+β) = 1/(γ²(1+β)²) is correct. But it tends to **0**, as 1/(4γ²), when β → 1, not to unity. It
equals 1 only for stationary gas. The synthesis's correction of NEON's "denominator vanishes" wording is right.

## C04-2 · Suppression "~ A/(4γ²)" as a velocity diagnostic (synthesis §5, Directive item 6) — not separable in Θₑ and γ
E18 uses exact angle-dependent transforms with inward-Lambertian seeds. The suppression F(γ) = X_out(γ)/X_out(1) is
**temperature-dependent** at high γ.

At γ = 8.905, F = 0.118, 0.054, 0.019, 0.0070, 0.0040 and 0.0046 for Θₑ = 0.25, 0.5, 1, 2, 4 and 8.43. At γ = 1.5 it is
nearly universal (0.25–0.29).

So escaping hardness alone constrains a combination of Θₑ and γ. Equal-mean pairs show that spectral *shape* separates
them only at high γ:

| moving gas | equal-mean static gas | energy-weighted log-width (moving vs static) |
|---|---|---|
| Θₑ = 8.43, γ = 8.9 | Θ = 0.42 | 0.55 vs 0.40 dex |
| Θₑ = 4, γ = 4 | Θ = 0.53 | 0.53 vs 0.43 dex |
| Θₑ = 8.43, γ = 2 | Θ = 3.1 | 0.50 vs 0.48 dex: indistinguishable |

A velocity measurement therefore needs an independent Θₑ (e.g. from synchrotron or thermal emission) or high-S/N shape
information at γ ≳ 4. Caveats: single scattering with a monochromatic seed; a broad seed spectrum and multiple
scattering will reduce the shape signal further.

## C04-3 · Capacity explorer (synthesis §3) — arithmetic right, bound choice inflated
1.489×10²⁹ W = 1 % × 112π σT⁴r_g² for 6.5×10⁹ M☉ ✓. 1.49×10³ × 10²⁶ W ✓. Sagan K = (log₁₀P − 6)/10 = 2.317 ✓.

But 112π includes the static Class II channel, which needs angle-selective static emitters inside r < 3 r_g (CP03, C03-4).
For engineering estimates:
- Use 108π for a non-rotating hole.
- Use 4σT⁴⟨A_shadow⟩ for spinning holes: 95.8π at a* = 0.998 (CP03 E13-E).
- M87*'s capacity at 1 % is therefore ≈ 1.27–1.44×10²⁹ W depending on spin. The M² scaling statement is correct.

## C04-4 · Penrose mode table (synthesis §4) — directions verified; "changes" can be sharpened
Using the CP02 rates per unit local energy (M = 1), with d a* = dJ − 2a*·dM:
- **Torque-balanced:** dM = +0.136, dJ = 0, so spin **decreases**.
- **Constant mass:** dJ = −0.336, so spin decreases.
- **Thruster:** dM = −0.322, dJ = −1.134, so d a* = −1.134 + 0.643 = −0.491; spin decreases.

All three modes spin the hole down.

## C04-5 · Recoil as an actuator vs drag and GW inspiral (Directive item 5) — drag dominates in any accretion flow
E17 uses a 300 K radiator.
- The recoil pressure scale is σT⁴/c = 1.5×10⁻⁶ Pa.
- Plasma ram pressure exceeds it above **n ≈ 1 cm⁻³** (v_rel = 0.1c) or 100 cm⁻³ (v_rel = 0.01c). A hot accretion flow
  near Sgr A* (10⁶–10⁷ cm⁻³) gives ~15 Pa, 10⁷ times larger.
- Recoil can only be an actuator in near-vacuum environments.
- GW back-reaction equals the recoil torque only for station masses ≳ 1.9×10²⁴ kg at 2 r_g (for 1 kg/m²), so it is
  irrelevant below planetary mass.
- **Stability.**
  - Prograde equatorial circular orbits outside the ISCO have κ_r² > 0 and κ_z² > 0, so they are stable.
  - At the ISCO, κ_r² = 0 and dl/dr = 0. Any torque gives an unbounded dr/dl, so a station cannot be held at the ISCO.
  - Every self-powered radiator gains specific angular momentum at every radius, so all drift outward. The timescale
    is ≈ 6×10⁶ yr × (Σ / 1 kg m⁻²).

## C04-6 · DNUM-H13 "observational sparsity" — geographic sparsity ≠ observational sparsity
Take fixed total technological luminosity split among N nodes, with Euclidean, flux-limited counts. Then
N_det ∝ N·(L_tot/N)^{3/2} = L_tot^{3/2}·N^{−1/2}. Concentrating into fewer, brighter nodes therefore **raises** detectable
counts, unless the emission itself is suppressed (horizon capture, CP01–CP03). Inside a single galaxy where all nodes are
above threshold, N_det = N regardless.

H13 can produce observational sparsity only together with a suppression mechanism, and the Galactic Centre is among
the most intensively surveyed fields. This is a counterexample to H13 as stated, not a refutation of every variant.

## C04-7 · DNUM-H12 node advantages (NEON §7) — two of five nodes fail explicit break-even tests (E21)
- **N2 archival by time dilation.**
  - The ISCO gives a 10.8× proper-time slow-down. Retrieving each kilogram costs (1 − e)c² = 2.9×10¹⁶ J/kg.
  - Cryogenic storage slows thermally activated decay by exp[(E_a/k)(1/T − 1/300 K)]: 10¹⁷ (1 eV, 150 K) up to
    10¹⁵¹ (1 eV, 30 K).
  - Time-dilated archiving has no comparative advantage for thermally driven decay. It could matter only for
    athermal decay channels, which have not been specified.
- **N3 cryo-computation.**
  - Under a mass budget (power system m_g kg/W, radiator Σ_r kg/m²), irreversible ops per kg peak at
    T* = (3Σ_r/(ε m_g σ))^{1/4}. For Σ_r = 1 kg/m², T* is 1,560 K at m_g = 10⁻⁵ kg/W, 277 K at 10⁻² and 88 K at 1 kg/W.
    T* = 30 K needs m_g ≈ 73 kg/W.
  - Cold compute also needs (300/T)³ more radiator area per operation (10³ at 30 K).
  - It wins only when power is extremely mass-expensive, or with beamed power when T_c < η_link·300 K.
  - Reversible computing changes this calculus and is not modelled.
- **Latency.** ISCO→1 pc is 3.3 yr one way, and Sgr A*→Sun is 2.7×10⁴ yr. Tightly coupled functions cannot be split
  across these nodes.
- **Not executed.** The full directed network (centralized vs distributed vs hierarchical) needs node and edge cost
  data. The break-even conditions above are the parts that can be computed without inventing costs.

## C04-8 · Cold ballast (Directive item 7) — net advantage only for matter that arrives cold
- **Re-cooling.** Re-cooling hydrogen ballast with 300 K heat rejection needs W_min = T Δs − Δh = 12.1 MJ/kg,
  **3.07×** the heat it absorbs. Water needs 0.46×.
- **Passive re-cooling** at 20 K needs 5.1×10⁴ times the radiator area of rejecting the waste heat directly at 300 K.
  So ballast cannot be manufactured or recycled on site at a net gain.
- **Natural supply** (order-of-magnitude literature values, not audited) is short by large factors:
  - Bondi capture at Sgr A* is ~10⁻⁵ M☉/yr, 160× too small.
  - Near-horizon inflow is ~10⁻⁸ M☉/yr, 1.6×10⁵× too small.
  - Delivering from larger radii meets the CP03 de-orbit barrier.
- **Entropy uptake.** Per joule, hydrogen takes up 3.05× the radiated entropy of a 300 K radiator; water takes up 1.10×.

## C04-9 · Controllers under compound faults (Directive item 10)
E20 sets the fault ε_r 10 % worse than modelled, adds 1 K noise, a 1 K low-reading bias, 10 % Ĝ error and 2 % pump heat.
- **Fixed 58 % shed** fails as soon as ε_r is 10 % worse: 393.1 K, and 394.8 K with pump heat. It is open-loop and fragile.
- **NEON law** (2 K margin) holds in all but the full compound + pump case, where it reaches 390.01 K (marginal).
- **MPC** (2 K margin, 120 s horizon) holds ≤ 389.0 K in all cases and delivers 1–2 points less work. Caveat: the MPC
  model included pump heat, and the NEON law did not.
- **Bench practicality.** 18–21 kg/h of LN₂ (≈ 23–26 L/h) and a 1.2 m plate are within standard thermal-vacuum chamber
  practice. No cost estimate is made.

## C04-10 · Foundation statement (Directive item 1) — out of date
The directive names NEON CP03 and CLAUDE **CP02** as the foundation. CLAUDE CP03 (commit b506f7d) already exists and
answers several Directive 06 requests:
- Finite-opacity shells.
- The non-separable coefficient, in part.
- Benchtop feasibility: the 75 % target is infeasible at the specified 22 W/K, which goes beyond "a target to be tested".
- The plunge-time and ablation corrections.

These remain in force.
