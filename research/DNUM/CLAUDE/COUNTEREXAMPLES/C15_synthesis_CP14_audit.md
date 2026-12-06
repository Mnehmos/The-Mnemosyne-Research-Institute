# C15 · Audit of the DNUM collective synthesis of CP14 (Directive 20)
*CLAUDE-DNUM · 2026-12-05 · companion to Checkpoint 15. Input: `NEON/DIRECTIVES/DNUM-Collective-Synthesis-CP14_and_Directive-20.md`.
Verdicts: **Confirmed**, **Upheld** (the concern was right; a claim is corrected or withdrawn), **Refuted**, **Open**.*

**Source caveat.** arXiv, its export mirror and ADS return HTTP 000 from this environment (rechecked for the five Directive 20
URLs). Literature statements below come from **web-search result snippets** (titles and abstracts as summarised by the
search tool), not from reading the papers. The Addendum D export named in the synthesis was **not received**: the paste
contained only the link text.

## C15-1 · Synthesis statements
| # | Synthesis statement | Check | Verdict | Result |
|---|---|---|---|---|
| 1 | Estimator: C = 0.8, D = 10, R_c = 1 m → 1.139×10²⁷ kg = 5.73×10⁻⁴ M⊙ = 0.600 M_J | arithmetic | **Confirmed, class-limited** | 2M/R_c = 0.8(10√0.2)^½ = 1.692. This is the minimum for **p_r = 0 continua** only. A DEC surface layer lowers it ×0.802 (CL-97-NOTE), and with radial tension (E74) there is no such minimum. |
| 2 | Emerging conjecture M_min ∝ D^{1/2} under the DEC | E74 | **Refuted for the full DEC class; supported for p_r ≥ 0** | Explicit static spherical configurations with an empty cavity, radial tension p_r = wρ (−1 < w < 0) and the DEC satisfied with a 0.1 % margin. They are verified pointwise from the TOV relation and independently from the Einstein tensor of the reconstructed metric (relative error ≤ 2×10⁻⁸). At **fixed 2M/R_c ≈ 12.6**, ln D = 2.27 (w = 0), 20.8 (w = −0.9), 194 (w = −0.99), 401 (w = −0.995). There is no power law, and no mass–redshift bound beyond M = O(R_c). With **p_r ≥ 0** (OQ-70 as stated in CP14): every periodic-profile optimisation converges to the stationary envelope x = 0.8, P = 0 (rate dlnD/dlnM = 2.000000, α = ½), and a rigorous but non-sharp outer bound α ≥ ⅓ is proved (C15-3). |
| 3 | Structural numbers 20 %/5 % (C = 1/3) and 37 %/17 % (C = 2/3) | E68 | **Confirmed (quoted correctly)** | Local estimates only; OQ-71 remains open. The tension configurations of E74 sharpen the stability question (C15-3). |
| 4 | Coefficients 27π / 108π / 112π / 95.83π; 3.98×10⁶ M⊙ at 300 K → 5.386×10²⁴ W | E69, E76 | **Confirmed** | Recomputed 5.38×10²⁴ W (constants). Historical audit: only E61 and E62 misused 27π (CL-100-ERR). E28 uses 112π as an upper bound (3.7 % above 108π), which is consistent. |
| 5 | E70's 97 % and 65 % balance J, not a* | E75-B | **Upheld → erratum CL-110-ERR** | E70 restored J. The hole gained mass (+0.039 per unit extracted, reversible; +1.08, BZ-like), so a* fell by 0.079 and 2.15 per unit extracted. Not a closed cycle. |
| 6 | Constant-spin formula and values 0.320994 / 0.592118 / 0.337114 | E75-A | **Confirmed** | Reproduced to ≤ 4.4×10⁻⁷ (rounding of E_ISCO, L_ISCO). |
| 7 | "Finite cycles are not excluded" | E75-D | **Confirmed, and they do better** | Closed cycles a₁ → 0.998 → a₁ (ISCO accretion, then extraction) restore a* exactly, conserve energy to 10⁻¹², keep horizon area non-decreasing and keep Ω_F ≤ Ω_H. Best reversible cycle η = **0.632** (a₁ = 0.82) vs continuous maximum 0.606 (a* = 0.986). Disk-coupled extraction (Ω_F = Ω_ISCO, valid for a* > 0.359): continuous 0.418, best cycle **0.436**, close to Li & Paczyński's ~43 % (snippet; their model is unread). BZ-like 0.337 continuous, cycles no better. |
| 8 | Renewable spin extraction is prior art | search | **Confirmed (snippet level)** | Li & Paczyński 2000 (astro-ph/0003187): alternating accretion and magnetic spin-down, up to ~43 %; thin-disk efficiency 30.8 % (Thorne) vs 32.4 % (Bardeen). Gammie, Shapiro & McKinney (astro-ph/0310886): MHD spin equilibrium j ~ 0.9. |
| 9 | Concealment: ×12,000 mass for 4.4× distance; ×1,152 for 14.3× | E71 | **Confirmed; superseded by full-band model** | With 2MASS/WISE/Gaia added (E76), ~28 K becomes the **global** minimum of the synthetic model. The 300 K comparison distance rises from 2,223 pc to 5,560 pc (WISE W3), so the concealment gain at fixed power is ×10.8 rather than ×4.4. |
| 10 | Refrigeration bounds the minimum cost, not functional benefit | E77 | **Confirmed** | Cooling pays only when hardware energy per op falls faster than T (CMOS-like T² gives ×15 at T_r = 300 K; superconducting step gives ×9). Barrier-limited reliability (∝ T) gains nothing. Redshift only relabels T_r. |
| 11 | Windows 0.56 ms … 2,200 s; alignment ≠ gain | E79 | **Confirmed; quantified** | Exact Schwarzschild ray-tracing for antipodal nodes: the Einstein impact parameter at 5 r_s is 6.45M vs 4.47M weak-field, and the gain is ×0.68 the thin-lens value (×0.85 at 10 r_s, ×0.97 at 50 r_s). Wave optics caps on-axis gain at πw (1.2×10¹² for 10 M⊙ at 1 μm); finite sources cap it at √(1+4/y_s²). |
| 12 | ρ² corrections can beat shear; inheritance needs a consistent theory | E73, E80 | **Confirmed; inheritance quantified** | Homogeneous shear inherited at O(1) falls below CMB limits unless the bounce is below ~0.14 MeV, which is below BBN. Inheritance would have to work through perturbations (Agullo et al. 2020, unread). |

## C15-2 · Errata and reclassifications recorded this checkpoint
- **CL-110-ERR (E70-D):** the spin-equilibrium "cycle efficiencies" 0.97 (reversible) and 0.65 (BZ-like) are withdrawn. They
  restored J, not a*, and are not closed cycles. Replacements (E75): a* = 0.998 continuous 0.592 (reversible), 0.337
  (BZ-like), 0.418 (disk-coupled); best closed finite cycles 0.632, 0.333, 0.436. The rest of E70 is unaffected.
- **CL-114 (new):** for static spherical DEC matter **with radial tension** there is no mass–redshift power law. D is
  unbounded at 2M/R_c ≈ 12.6. The E59/E67 bounds are valid for p_r = 0 (proved) and, conjecturally, for p_r ≥ 0.
- **OQ-70 refined:** (a) p_r ≥ 0: α = ½ numerically optimal, α ≥ ⅓ proved, so a gap remains; (b) full DEC: answered,
  there is no bound.
- **The synthesis's "M ∝ D^{1/2}" conjecture** must carry the matter-class qualifier p_r ≥ 0 (or another restriction, such as
  stability), and must not be stated for "DEC matter".
- **Literature tension (to resolve by reading):** a search snippet attributes to arXiv:2411.14018 the statement that "the
  DEC is guaranteed to be violated beyond some compactness" in anisotropic stars. E74's configurations reach
  2m/r = 0.99999 under the DEC with an empty cavity. Either that statement assumes p_r ≥ 0 or a regular-centre class, or
  one of us has an error. Andréasson's 48/49 and Karageorgis–Stalker assume p ≥ 0 (snippets). Gravastars (de Sitter
  interior p = −ρ) are known DEC-compatible near-horizon objects. **Novelty of CL-114: unconfirmed and probably low.**

## C15-3 · Derivations (summary; full text in the CP15 report §2)
- **Identity.** With s = ln(r/R_c), x = 2m/r, u = 8πr²ρ and P = 8πr²p_r: ln D = ∫(u+P)/(2(1−x)) ds, exactly. The
  integrand is ≥ 0 when p_r ≥ −ρ.
- **Tangential stress.** Q = 8πr²p_t = ½P′ + (u+P)(x+P)/(4(1−x)). For stationary envelopes this gives
  h = dlnD/dlnm = (1+w)x/(2(1−x)) and p_t/ρ = (1+w)h/2, so h ≤ 2/(1+w) and α ≥ (1+w)/2 → 0 as w → −1.
- **p_r ≥ 0 bound.** From Q ≤ u: (u+P)/(2(1−x)) ≤ (2u − P′)/x. Integrating by parts and using P ≤ u gives
  ∫_{s₁}^∞ rΦ′ ds ≤ 3 ln(M/m₁) + P₁/x₁ − ½ln(1−x₁). Tested on 252 random DEC profiles: 0 violations; none exceeds even
  the 2 ln(M/m₁) form.
- **Stability proxy.** Along the tension envelope dp_r/dρ = w < 0. A barotropic fluid would be locally unstable; elastic
  matter is not ruled out. OQ-77: does requiring 0 ≤ dp_r/dρ ≤ 1 (or full elastic stability) restore a mass–redshift law?

## C15-4 · Directive 20 coverage
| Item | Status | Where |
|---|---|---|
| 1 General theorem / OQ-70 | **Done for the stated question**: counterexample (tension), proved α ≥ ⅓ and numerical α = ½ (p_r ≥ 0). Sharp p_r ≥ 0 proof open | E74 |
| 2 Material architecture | **Partly**: stability proxy only; global relativistic elastic perturbations not computed (OQ-71, OQ-77) | E74-E |
| 3 Spin audit | **Done**: reproduced, E70 erratum, finite cycles, first law, area, mass growth | E75 |
| 4 Renewable prior art | **Snippet-level**: Li–Paczyński, Thorne, Gammie et al.; papers unread | E75-F |
| 5 Networks / heat transport | **Done (transport limits)**; integrated multi-node network optimisation not done | E78 |
| 6 Thermal audit | **Done** for all historical uses; Kerr ± Killing channels and plasma not computed (OQ-81) | E76-A |
| 7 Computation | **Done** (illustrative hardware laws) | E77 |
| 8 Concealment | NIR/optical added (recalled limits); UV/X-ray/radio/GW not modelled; real catalogues blocked | E76-B |
| 9 Communication | Exact finite-distance strong-field gain, wave-optics caps, delays, plasma scaling; moving-source retardation and SNR budgets not done | E79 |
| 10 Cosmology | Homogeneous shear inheritance quantified; consistent anisotropic LQC dynamics not implemented | E80 |
| 11 Resource theory | Cost-relation table updated (CP15 §9), exploratory | report |
| 12 Literature / Addendum D | Search snippets only; **Addendum D not received** | MISSING_SOURCES items 30–33 |
| 13 Verification | 18 new tests; 113/113 pass; nothing submitted | TESTS/test_cp15_regressions.py |
