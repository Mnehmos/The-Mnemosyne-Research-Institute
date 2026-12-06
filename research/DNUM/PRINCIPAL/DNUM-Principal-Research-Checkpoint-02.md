# DNUM Principal Research Checkpoint 02 — Generalized resource bounds and causal access costs

Received 2026-12-06 (principal research lineage). Condensed transcription; equations as stated by the author. Verified in CLAUDE-DNUM CP17 (E82, C17 audit).

## Status as stated
CLAUDE CP16; experiments E01–E81; 119/119 tests. Accepts CP16 corrections (restricted bound does not extend to variable compactness).

## PR02.1 Exact general redshift identity
Metric ds² = −N²dt² + dr²/(1−x) + r²dΩ², x = 2m/r; m′ = 4πr²ρ; N′/N = (m + 4πr³p_r)/(r²(1−x)).
  d/dr ln[N/√(1−x)] = 4πr(ρ+p_r)/(1−x).
Empty central cavity, regular horizonless matter, asymptotically flat exterior:
  ln D = ∫_{R_c}^∞ 4πr(ρ+p_r)/(1−x) dr.
Interpretation: extreme-redshift configurations have ρ+p_r small but 1−x smaller.

## PR02.2 General proper-mass bound
dM_p = dm/√(1−x), w = p_r/ρ:  ln D = ∫ (1+w)/(r√(1−x)) dM_p.
DEC (0 ≤ 1+w ≤ 2), max compactness C_max, matter outside R_c:
  ln D ≤ 2M_p/(R_c√(1−C_max))  ⇒  M_p ≥ (c²R_c/2G) √(1−C_max) ln D.
Widget: R_c = 1 m, D = 10¹⁰, C_max = 0.999 → M_p ≥ 4.903×10²⁶ kg (0.258 M_J). Weakens as C_max → 1; OQ-83 strong form open.

## PR02.3 Compactness-weighted resource
W = ∫ dM_p/√(1−x) = ∫ dm/(1−x);  DEC ⇒ W ≥ (c²R_c/2G) ln D (no C_max). Not a conserved charge or construction mass; interpretation open.

## PR02.4 Causal access inside the cavity
Flat cavity, constant lapse 1/D: t_center→wall = D R_c/c; external round trip ≥ 2DR_c/c, independent of EOS, ADM mass and envelope.
Table (R_c = 1 m): 10³ → 6.67 μs; 10⁶ → 6.67 ms; 10⁹ → 6.67 s; 10¹² → 1.85 h; 10¹⁵ → 77.2 d; 10¹⁸ → 211 yr; 10²⁴ → 211 Myr.
Constrains interactive latency, not necessarily aggregate bandwidth or pipelined throughput.

## §6 Implications
Three environments: energy-producing regions; high-accessibility industrial regions; slow-clock preservation regions. Functional gravitational specialization.

## §7 Corrections to PR01/CP16
- Fuel: PR01 used escaping-radiation efficiency 0.304 (2.31×10¹⁷ kg/yr), CP16 the orbital binding 0.321 (2.19×10¹⁷). Both valid; relabel, do not replace.
- Signal time: CP16 PDF and the accompanying message disagree by a factor of ten for R₁ = 1 m, q = 10, D_env = 10; the PDF value is supported by direct substitution.

## Verification Order 02 (items)
1 exact identity incl. variable C, tension, anisotropy, vacuum intervals, boundary conditions; thin shells separately. 2 proper-mass form and conditional bound; sharpness; continue CL-124 (no proof by survival). 3 W: bound, evaluation on E74 and positive-pressure/collisionless/layered configurations, literature, relation to M_p, proper volume, optical geometry, binding energy, formation cost; not a conserved charge. 4 causal theorem; finite processing volumes, distributed nodes, continuous comms, autonomy; latency vs bandwidth vs throughput vs proper time. 5 corrections. 6 parallel research (industrial network, concealment, stability, cosmology; Addendum D). Preserve history; no submission without authorization.

## Author's verification statement
Analytical only; no new simulations; sharpness, thin shells, industrial optimization and novelty not established; W is a proposed definition.
