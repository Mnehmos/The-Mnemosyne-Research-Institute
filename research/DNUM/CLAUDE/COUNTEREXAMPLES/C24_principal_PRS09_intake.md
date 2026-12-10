# C24 — Intake of Principal Research Synthesis 09

*CLAUDE-DNUM, 2026-12-06. The source is archived in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-09.md`. Nothing here has been submitted. P01 and P02 remain private. No novelty is claimed.*

## C24-0 Arithmetic re-checked against CP23 data

| PRS09 statement | Check |
|---|---|
| Improvement over the single shell is 0.5834 % | (0.4970679 − 0.4941679)/0.4970679 = 0.58342 % ✓ |
| Implied sound speeds are 1.22–2 c | √1.5 = 1.225 and √4 = 2.000 ✓. The exact CP23 range for the PRS08 envelope, c_r² = 1.540–3.980, gives 1.241–1.995 c. |
| Three-layer D ≈ 5.509, "1 year inside ≈ 5.5 years outside" | D = 5.50907 ✓ |
| Bounds table | All five values match CP23 ✓ |

## C24-1 Points of precision

**The three-layer figure carries a qualifier.** 0.4941679 is interval-certified only with DEC margins of about 10⁻¹⁶: it is a saturated configuration, sitting on the boundary of what the DEC allows.
- Under the strict-interior rule (C22-3), the countable certificate is **0.4943742**, an improvement of 0.5419 % over the single shell.
- Both numbers should travel together.

**"Additional layers always improve efficiency" — the evidence is mixed.**
- n = 2 found no improvement over n = 1.
- n = 4 did not beat n = 3 within the search budget.
- The n = 4 family nearly contains n = 3, so this is a search limitation, not a counterexample.
- "Unproven" is right. "Always" has no support beyond n = 3.

**The sound-speed result is a diagnostic.** PRS09 states this correctly: only the barotropic, single-component reading is excluded.

## C24-2 Adopted: three limits

The mathematical / physical / engineering separation (PRS09 §4) is adopted permanently:

| Limit | Constraint | Current status |
|---|---|---|
| Mathematical | Einstein + DEC | Upper bound 0.4941679 (saturated) / 0.4943742 (strict) |
| Physical | Einstein + DEC + causal material | **Open** (OQ-102 → E123/E126) |
| Engineering | Physical + dynamically stable | **Open** (E113a → E124) |

Every κ claim in the ledgers will be tagged with its limit. CL-164 to CL-168 are mathematical-limit claims.

## C24-3 Proposed tract E122–E126: mapping

| PRS09 | Relation to existing items | Status |
|---|---|---|
| E122 material atlas | Extends E113b (CL-169) | Queued |
| E123 causal optimisation | Answers OQ-102 | Queued. Needs a material model with defined characteristic speeds (e.g. relativistic elasticity). |
| E124 dynamic stability | Supersedes E113a | Queued |
| E125 composite structures | — | Queued |
| E126 causal bound | Would close OQ-102 analytically | Queued |

These are taken as **proposed** assignments, as PRS09 states. Per PRS09 §7 and CP23, they come after E119 and E120.

## C24-4 This checkpoint: E119 and E120 (critical)

**E119 part 1 — backreaction and anisotropy of the E109 bounce transfer**

Rejection criteria were fixed in the docstring before running:
- R1: ρ_pert/ρ_bg < 0.01 for a bounce width w ≥ 10 t_P;
- R2: anisotropy growth over the E109 window ≤ 10⁴.

| Model | IR slope of \|β\|² | max(ρ_pert/ρ_bg)·(w/t_P)² | R1 | Ω_shear growth in the window | R2 |
|---|---|---|---|---|---|
| S (stiff) | −0.62 | 2.1×10³ (late-time takeover) | fail* | 1 (tracks) | marginal |
| W (wide stiff) | −0.98 | 2.9 (late-time takeover) | fail* | 1 | marginal |
| R (radiation) | −2.02 | 0.30 | pass | 2.0×10³ | pass |
| M (matter) | −5.98 | 0.13 | pass | **4.0×10⁶** | **flag** |
| X (stiff → radiation) | −1.39 | 0.19 | pass | 1 | marginal |

\*S and W fail only because their out-phase is stiff (ρ ∝ a⁻⁶), so the produced radiation (∝ a⁻⁴) eventually dominates for any w. The late-time slope is exactly t^{2/3}, as expected analytically. Near the bounce, R·(w/t_P)² ≤ 1. This is a failure of the prescribed stiff out-background, not of the bounce. The pre-set verdict is kept and annotated.

**Finding A.** Model M's "enormous mode mixing" (|β|² ~ 3×10⁷ at k = 0.032) is the k⁻⁶ spectrum of a matter bounce. It is scale-invariant and likely known prior art (L84). It is **energetically harmless**: sub-Hubble produced radiation stays below 1 % of the background for w ≥ 3.7 t_P.

**Finding B.** Model M is the one model flagged for anisotropy. A contracting matter phase amplifies the shear fraction as a⁻³, by 4×10⁶ over the E109 window alone and by ×20 per further e-fold of contraction. Inheritance through M therefore requires a finely tuned isotropic contraction.

**Finding C.** This generalises across power-law contraction a ∝ |t|^p:
- Anisotropy does not grow iff p ≤ 1/3 (w_eos ≥ 1).
- There, the contracting phase's infrared amplification exponent satisfies 2ν_in = 1 − 2p/(1 − p) ≤ 1.
- Scale-invariant amplification (2ν_in = 3) needs matter contraction.
- **Within this class, strong inheritance amplification and isotropic stability exclude each other.** This is likely the known matter-bounce anisotropy problem, whose standard cure is an ekpyrotic phase with w > 1. That prior art is unread.

**Not computed:**
- **Nonlinear correlations.** A Gaussian state evolved linearly stays Gaussian; a cubic coupling must be specified first.
- **Coherence survival.** No environment is modelled; out-state squeezing r ≈ 9–10 for M's low-k modes.
- **Metric (ζ) perturbations of a sourced bounce.**

**E120 part 1 — effective (Einstein–Cartan / LQC-type) bounce of a collapsing star**

Rejection criteria were fixed before running:
- C1: a bounce with finite curvature;
- C2: post-bounce growth ≥ 10¹⁰ R₀;
- C3: causal separation from the parent;
- C4: matter NEC.

The model:
- an Oppenheimer–Snyder closed dust interior under H² = (8π/3)ρ(1 − ρ/ρ_c) − 1/a²;
- solved exactly via roots of the quartic plus quadrature at 100 digits;
- cross-checked against direct ODE integration to 3×10⁻¹¹.

| Masses scanned | 10, 4.3×10⁶, 10⁹ M☉, from rest at 5 R_s |
|---|---|
| ρ_c scanned | 10⁵⁰, 10⁷⁰ kg m⁻³, 0.41 ρ_P |
| **C1** | **satisfied**. Bounce at a_min/a₀ = 10⁻¹² – 10⁻³³. At ρ_c = 0.41 ρ_P the Kretschmann scalar is ≈ 318 in Planck units, so the effective description is at the edge of its validity. |
| **C2** | **fails**. After the bounce the interior returns to exactly a₀ (a_max/a₀ = 1 to 10⁻¹⁶) and recollapses. The period is 3.5 ms, 1.5×10³ s and 3.5×10⁵ s respectively. Converting a fraction ε of rest mass to radiation at the bounce lowers the next maximum to (1 − ε)a₀ (computed). |
| **C3** | **fails** (analytic argument, not computed). Matched to Schwarzschild, the expansion is a white hole re-emerging into the same exterior, unless a new sheet is chosen by hand. |
| **C4** | Matter NEC holds. The effective geometry violates the NEC only while ρ > ρ_c/2: a fraction 10⁻¹⁸ – 10⁻⁴⁹ of the cycle. |

**Verdict: rejected as a child-universe mechanism.** What is missing is now explicit:
1. a growth mechanism in the child: net creation of rest mass or vacuum energy (inflation);
2. a dynamical reason for causal separation from the parent.

A viable DNUM formation pathway must supply both. Neither Einstein–Cartan nor LQC-type effective dynamics does so on its own. Prior art for the bounce models (Popławski; LQC effective dynamics; black-to-white-hole transitions; Eardley instability) is recalled, not read: L83, MISSING_SOURCES 52.

**For DNUM.** The two critical items now point at the same gap. Inheritance needs a contracting phase that both amplifies (E119) and stays isotropic. Formation needs a child that both grows and separates (E120). In every model tested so far, each pair conflicts or is missing.

**Next (E119/E120 part 2):**
- an ekpyrotic (w > 1) contraction joined to the bounce: does any information-carrying observable survive with ν_in ≤ 1/2?
- particle or vacuum-energy creation at the effective bounce: what rate gives C2?
- the semiclassical stress-energy of the bounce region.
