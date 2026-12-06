# C16 · Audit of DNUM Principal Research Checkpoint 01 (PR01)
*CLAUDE-DNUM · 2026-12-05 · companion to Checkpoint 16. Input: `PRINCIPAL/DNUM-Principal-Research-Checkpoint-01.md`.
Experiment: E81. Literature: one web search (snippet level); arXiv still HTTP 000.*

## C16-1 · Statements
| # | PR01 statement | Check | Verdict | Result |
|---|---|---|---|---|
| 1 | M_proper = ∫dm/√(1−C); constant C → M_env/√(1−C); 316.2× at C = 0.99999 | E81-A (TOV quadrature) | **Confirmed** | Exact to 10⁻⁹. Proper mass here is ∫ρ dV_proper (rest energy without gravitational binding). |
| 2 | ρ = C/(8πr²), k = C(1+w)/[2(1−C)], p_t/ρ = C(1+w)²/[4(1−C)] | E81-A, E74 | **Confirmed** | Same relation as E74-B/CL-114 (independent derivations agree). |
| 3 | DEC ⇒ k ≤ √(C/(1−C)); M_p/M_env ≥ √(1+(ln D_env/ln q)²) | E81-A | **Confirmed (restricted class)** | Equality holds exactly at DEC saturation (C = 16/17, k = 4: both sides 4.1231). |
| 4 | Bound supports "proper mass grows at least logarithmically in D" | E81-C | **Confirmed in scaling; not verbatim** | For the E74 non-constant-C tension configurations (CL-114), M_p/M_ADM grows linearly in ln D (×143 at ln D = 401). Evaluated with their matter extent (ln q = 1.79), however, they fall **below** the restricted bound (×0.67 at ln D = 194, ×0.64 at 401). The outer vacuum redshift −½ln(1−x) and the ADM contribution of the entry and tail layers are not covered. The bound does not transfer verbatim to non-constant compactness. |
| 5 | Signal time t = R₂/(cN₂√(1−C))·(q^{k−1}−1)/(k−1) | E81-B | **Confirmed** | Numerical quadrature agrees to 10⁻¹². |
| 6 | Widget: "clock ratio 10×", 0.000189 s, 4.12×, C = 0.941176, 4.580e-9 s | E81-B | **Discrepancy (label)** | The numbers are reproduced exactly with k = 4, i.e. an envelope clock ratio **10⁴** (4.12×10⁴ relative to infinity), not 10×. For D_env = 10 at q = 10, k = 1: the DEC-saturating envelope has C = ½, multiplier √2 = 1.414 and t = 1.54×10⁻⁷ s. |
| 7 | Fuel per year at 2×10²⁶ W primary: 9.86e18 / 2.31e17 / 1.61e17 / 1.11e17 kg; radiator 4.354e23 m², 1.24 AU | E81-E | **Confirmed except one row** | Fusion, disk-coupled, reversible, area and radius reproduce. High-spin accretion: CP15's η = 0.321 gives **2.19×10¹⁷** kg/yr. PR01's 2.31×10¹⁷ implies η = 0.304, which is neither the bare 0.321 nor Thorne's 0.308. |
| 8 | Fuel efficiency does not reduce heat at matched primary power | E70, E78 | **Confirmed** | This is energy conservation at matched primary power. Specialisation pays only if transport is cheap (E78 break-even). |
| 9 | Prior art: Lemos & Zaslavskii 2020 (pits, maximal mass defects, radial strings) | search | **Confirmed (snippet)** | arXiv:2004.06117, PRD 102, 044060 (2020). Pits with zero ADM mass and maximal mass defect, built from the Zel'dovich–Letelier–Schwarzschild star (string fluid) in the quasiblack-hole limit. **This is the prior art for CL-114**: radial-string (p_r = −ρ) matter near 2m/r → 1. CL-114 is reclassified as reproduced or closely related prior work (CL-114-RECLASS). |
| 10 | Four-stage observable ledger; resource vector 𝓡 | — | **Adopted (framework)** | Consistent with CP15 §9 ("every law is an extremum over a declared class"). 𝓡 makes the declared class explicit. |

## C16-2 · New result from the challenge PR01 requested (non-constant compactness)
- Candidate general inequality (E81-D): **ln D ≤ ∫√(x/(1−x)) d ln m − ½ ln(1−x_max)**, where x = 2m/r. Its bulk integrand
  is PR01's local k_max, so it is saturated by DEC-saturated stationary envelopes. The boundary term covers surface and
  vacuum redshift.
  - Tested on 200 random DEC profiles with tension allowed and on all E74 configurations: 0 violations.
  - Not proved.
- Because √(x/(1−x)) ≤ 1/√(1−x), it implies the **proper-resource form ln D ≤ ∫ dM_proper/m − ½ ln(1−x_max)**. Redshift
  is bounded by proper mass weighted by 1/m(r), plus a surface term. If it holds, ADM mass can stay bounded (CL-114), but
  proper resources cannot (OQ-83).

## C16-3 · Classification
| Result | Class |
|---|---|
| Proper-mass identity, envelope stresses, restricted bound, signal time | verified (restricted geometry); internal/external distinction is prior art (Lemos & Zaslavskii; quasiblack holes) |
| CL-114 (no ADM bound with tension) | reclassified: closely related prior art (string-fluid pits) |
| Extent-free inequality ln D ≤ I₁ | conjecture with numerical support (OQ-83) |
| Industrial comparison | verified arithmetic; accretion row corrected |

## Erratum (2026-12-06, CP17)
The CP16 chat summary stated 1.54×10⁻⁸ s for the D_env = 10, q = 10, R₁ = 1 m signal time. The correct value is 1.536×10⁻⁷ s, as in the CP16 PDF and E81 JSON (CP16-MSG-ERR). The accretion fuel row is relabelled, not replaced: 2.31×10¹⁷ kg/yr at η = 0.304 (escaping radiation) and 2.19×10¹⁷ at η = 0.321 (ISCO binding) (CL-125-RELABEL).
