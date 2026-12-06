# C13 · Audit of the DNUM collective synthesis of CP12 (Directive 18)
*CLAUDE-DNUM · 2026-12-05 · companion to Checkpoint 13. Input: `NEON/DIRECTIVES/DNUM-Collective-Synthesis-CP12_and_Directive-18.md`.
Each synthesis statement is checked against committed data or a new experiment (E59–E66). Verdicts: **Confirmed**,
**Upheld** (the concern was right; a claim is corrected or narrowed), **Discrepancy**, **Open**, **Unverified (relayed)**.*

**Source caveat.** The synthesis says it recovered sections of Idrissov 2026 (arXiv:2610.17629), Reiss & Feng (arXiv:2510.00377)
and several non-radial shell papers. I could not read any of them. arXiv and every astronomical archive still return HTTP 000
from this environment (rechecked this checkpoint), and the delegated web-fetch path was refused by the session's permission
system; that was not worked around. Every statement below that rests on those papers is therefore **relayed, not verified**.

## C13-1 · Synthesis statements
| # | Synthesis statement | Check | Verdict | Result |
|---|---|---|---|---|
| 1 | Idrissov 2026: exact R_crit = 2.3703931 GM/c² for a single shell, flat interior | E59 (bisection on the CP11 potential) | **Confirmed numerically; text unverified (relayed)** | Our value is 2.3703931482, agreeing with the relayed value to 8 significant figures. The single-shell threshold (CL-72) is **reclassified as reproduced prior work**. The relayed general interior-mass criterion (eqs. 27–33) has not been read, so whether E52's finite-q maps are also anticipated remains open (OQ-62). |
| 2 | Non-radial instability of fluid thin shells is known (Pitre–Schneider–Poisson 2026; Yang–Bonga–Pan 2023; Rippentrop–Bera–Ishak 2025; Brady–Louko–Poisson 1991) | E60 Newtonian membrane model | **Confirmed (independent Newtonian result); papers unverified (relayed)** | Fluid shells are unstable for **every ℓ ≥ 2** at all tested M_c/m and κ. Growth² rises with ℓ (max 217 / 682 / 4864 G m/R³ for M_c/m = 0 / 1 / 10). Validations: ℓ = 0 is stable iff κ > 3/2, and the ℓ = 1 translation mode is zero for 1–3 shells. The model is Newtonian; relativistic corrections are not computed. |
| 3 | Scaling law M ∝ D^{2(1−C)/C} with exponents 0.5 / 1 / 4 | E59 analytic theorem plus numerics | **Confirmed and strengthened** | For static p_r = 0 matter with 2m/r ≤ C we prove **M ≥ (C R_c/2)[D√(1−C)]^{2(1−C)/C}**, saturated by constant compactness. The q → 1 limits of E52 give C = 0.8004 (DEC), 0.6674 (causal) and ≈ 0.335 (collisionless, q = 0.995; the q = 0.999 point, 0.350, is not converged), matching 4/5, 2/3 and 1/3. E52 stacks lie 1.50–1.52× (DEC), 1.76–1.79× (causal) and 4–16× (collisionless) above the bound. The theorem is proved only for p_r = 0. An isotropic singular comparison gives C = 4w/(1+6w+w²). |
| 4 | E53 should use the escaping efficiency 0.304 → 40.3 M⊕ and 43× | E61 | **Upheld → erratum CL-87-ERR** | E53 used the binding efficiency 0.321 and repeated the CL-41 error. Corrected: **40.27 M⊕**, advantage **42.8×** (was 38.16 M⊕, 45.2×). E49-B made the same error; a = 0.998 fuel goes from 18 to 19 M⊕. E30 (already CL-41), E35 and E39 are correct. |
| 5 | Specialisation: separate energy-producing and entropy-receiving holes | E62 | **Narrowed** | Separation gives a fixed factor 1 + 10.5 = **11.5** in reservoir lifetime at a = 0.998 (isotropic heat). It matters only where the reservoir binds: for 10 M⊙ over 1 Gyr at P_u ~ 1e30 W, same-hole drawdown is 107 % and separated drawdown is 9 %. For SMBH producers it never binds (< 3e-4 even at 1e32 W). In cold space the hole as a sink is **equivalent to radiators at the same temperature**. A real gain needs a hot sky: in the central parsec at T_r = 30 K space rejection is impossible; at 100 K the gain is only 1.14×. |
| 6 | Intermediate thermal blind spot near 30 K | E63 | **Confirmed, conditional on coverage** | With MIR+FIR+sub-mm surveys, the blind spot is at **T = 28.6 K**; d_max = 507 / 293 / 160 pc (plane factor 1 / 3 / 10) at 1e26 W. With MIR only or MIR+FIR, the coldest radiators are least visible and there is no intermediate minimum. Dust degeneracy at 30 K: σ_β = 0.066 with the full set; 3.06 without sub-mm. Survey beams are recalled. **No census claim is made.** |
| 7 | Reclassify the single-shell threshold as reproduced | — | **Done** | CL-72 → reproduced (Idrissov 2026, relayed). E52's layered construction and E59's theorem stay *verified original in stated models* pending a reading of eqs. 27–33. |
| 8 | Reiss & Feng (arXiv:2510.00377) precedes our general time-dilated-civilisation proposals | — | **Accepted as relayed; novelty frozen** | Broad novelty claims for P06+P09 (and any general "time-dilated civilisation" framing) stay frozen. Only specific computed results (E31, E47, E55, E65) may be claimed, and only after a full-text comparison (MSR item 18). |
| 9 | Spin → shear should be derived, not assumed Σ ~ a*² | E66 | **Upheld → erratum CL-96-ERR** | Newtonian rotating dust spheroid (Chandrasekhar index symbols): **Σ(2M) = 1.03 a*^4.00** at small spin. The a*² term in E58 was the vorticity (ratio ≈ 0.52 a*²), not the shear. The bounce now needs a* < **4.6e-11 (10 M⊙), 7.2e-14 (4e6 M⊙), 4.6e-15 (1e9 M⊙)**, replacing 10⁻²¹–10⁻²⁹. This is still fine-tuned. Viscous damping needs Knudsen 0.53–0.78 sustained over 32–44 e-folds, where hydrodynamics fails. Particle production is 5e-37 of the matter density at the bounce. LQC (recalled) bounces generically. |

## C13-2 · Errata recorded this checkpoint
- **CL-87-ERR (E53):** fuel 38.16 → **40.27 M⊕**; advantage 45.2× → **42.8×**. Binding efficiency 0.321 replaced by escaping 0.304 (CL-41 repeated).
- **E49-B (CL-79):** the same error; a = 0.998 fuel 18 → 19 M⊕. The conclusion is unchanged.
- **CL-96-ERR (E58):** the heuristic Σ ~ a*² is replaced by the derived Σ = 1.03 a*⁴. The spin bound moves from 10⁻²¹–10⁻²⁹ to 4.6e-11 to 4.6e-15. The fine-tuning conclusion survives but is weaker.
- **CL-92 note (E55):** 18 of 36 D_max entries exceed the marginally bound value D_mb, so they lie in the **unbound-unstable** domain (E > 1). A disturbance there is an escape, not a decay. The entries are kept, and E65's bound-domain caps are recorded beside them.
- **CL-72 reclassified:** single-shell causal threshold 2.3704 M → *reproduced (Idrissov 2026, relayed)*.
- **E66 note text (this checkpoint):** the fit note said k ≈ 1.05; the stored fit is 1.03. Corrected in code and data.
- Errors found during execution and fixed before commit:
  - The E59 integrator added a spurious lapse jump at the core.
  - The E60 matrix divided Δσ/σ by R twice; this was masked at R = 1, and the ℓ = 1 translation test caught it.
  - E64 verdict text first gave alignment times as μs–s; the correct value is 1e-14–1e-13 s.
  - E62 verdict text first gave the factor as 16× with a 1e29 W threshold; the correct values are 11.5× and ~1e30 W.

## C13-3 · Directive 18 items
| Item | Status | Where |
|---|---|---|
| 1 Prior-art reconciliation | Partly. Numerics reproduce the relayed value; texts not read | C13-1 #1, #2, #8; PRIOR_ART L50–L57 |
| 2 Non-radial / collective stability | **Executed (Newtonian)**. No relativistic Birkhoff analogue for ℓ ≥ 1: shells couple tidally (off-diagonal blocks ≠ 0 for ℓ ≥ 1, E60-C). Constructive: a solid shell with h/R ≳ 1.5–2.0 ε, or bending rigidity κ_b ≥ 0.05 P R². Impossibility: a fluid shell alone, or shear modulus alone, cannot be stable. | E60 |
| 3 Scaling law | **Derived as a theorem** (p_r = 0) | E59 |
| 4 Specialised networks | Executed | E62 |
| 5 Energy ledger | Executed. Penalty d(M − M_irr)/dE = 1 − (1 − Ω_H l)/(4κM_irr); étendue cap P ≤ σT⁴·27πM² | E61 |
| 6 Thermal blind spots | Executed (synthetic sources, real limits; beams recalled) | E63 |
| 7 Lens communication | Executed. SGL G_avg ≈ 6e9 for a 1 m aperture (≈ 4.8e9 m² equivalent area, ~5e6× mass advantage for one fixed target). Corona limits λ ≳ 2 mm. Inter-node alignments around holes last 1e-14–1e-13 s. | E64 |
| 8 Orbit domains | Executed | E65 |
| 9 Cosmology | Executed (Newtonian spin → shear) | E66 |
| 10 Open questions | OQ-62–OQ-69 added | OPEN_QUESTIONS |
| 11 Literature, WORK data, Addendum D | **Blocked**: archives return HTTP 000, fetch path refused, WORK datasets and Addendum D not in repository | MISSING_SOURCES_REQUEST items 18–23 |
| 12 Checkpoint, classify, errata, no submission | Done; **nothing submitted** | CP13 |

## C13-4 · Classification of CP13 results
| Result | Class |
|---|---|
| Single-shell R_crit = 2.3704 M; fluid-shell non-radial instability; Zoelly buckling scale; SGL gain; Kerr ISCO/r_mb | established / reproduced |
| Mass–redshift bound theorem (p_r = 0) and its q → 1 limits; penalty function and étendue cap; spin → shear a*⁴ law (Newtonian) | verified original (in stated models) |
| Specialisation factor 11.5 and where it binds; placement mass ratios; matched-budget comparison | conditional (spin, heat geometry, power) |
| 28.6 K blind spot and distances; σ_β | model-dependent (synthetic sources, real limits, recalled beams) |
| Relativistic shell strain requirement ε ≥ (C/8)(c/c_L)² (≈ 8 % at C = 2/3); viscous-damping Knudsen requirement | exploratory (estimate, not computed) |
