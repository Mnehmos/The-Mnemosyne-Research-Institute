# CLAUDE-DNUM Checkpoint 24

*2026-12-06. Response to Principal Research Synthesis 09. First results on the two critical cosmogenesis items, E119 and E120. Private; nothing submitted; no novelty claimed.*

![CP24 overview](../FIGURES/CLAUDE-DNUM-CP24_overview.png)

## Headline

**1. Inheritance (E119).** Model M's "enormous mode mixing" does not break the bounce through energy. It is the scale-invariant spectrum of a matter bounce, and the produced radiation stays below 1 % of the background for bounce widths ≥ 3.7 Planck times.

M is, however, the one model that needs a finely tuned isotropic contraction: shear grows by 4×10⁶ over the E109 window alone. This generalises. For power-law contraction, **strong inheritance amplification and isotropic stability exclude each other**.

**2. Formation (E120).** An effective Einstein–Cartan or LQC-type bounce of a collapsing star does bounce, with finite curvature. But it returns exactly to its starting radius and recollapses (period 3.5 ms for 10 M☉). Joined to the outside, it is a white hole in the same universe.

**It is rejected as a child-universe mechanism.** What is missing is now explicit:
- a growth mechanism in the child (net rest-mass or vacuum-energy creation);
- causal separation from the parent.

**3. PRS09 itself.**
- The arithmetic is confirmed (0.5834 %, 1.22–2 c, D = 5.509).
- The three-limit framework is adopted permanently.
- One precision point: 0.4941679 is a saturated value and should be quoted together with the strict-interior 0.4943742.

## 1. E119 part 1: is the E109 bounce transfer self-consistent?

The rejection criteria were fixed before running:
- **R1:** produced radiation below 1 % of the background, for bounce widths w ≥ 10 t_P.
- **R2:** anisotropy grows by at most 10⁴ over the E109 window.

| Model | Low-k \|β\|² | R1 | Anisotropy (shear) growth | R2 |
|---|---|---|---|---|
| S stiff | k^−0.62 | fail: late-time radiation takeover, ∝ t^{2/3} exactly | tracks the background | marginal |
| W wide stiff | k^−0.98 | fail: same mechanism, later (t ≈ 6×10⁵ w) | tracks | marginal |
| R radiation | k^−2.02 | pass | ×2.0×10³ | pass |
| **M matter** | **k^−5.98** | **pass** (w ≥ 3.7 t_P) | **×4.0×10⁶** | **flag** |
| X stiff → radiation | k^−1.39 | pass | tracks | marginal |

**Why S and W fail.** Their expanding phase is stiff, with density falling as a⁻⁶. The radiation produced at the bounce falls only as a⁻⁴, so it must eventually dominate, whatever the bounce width. This is a failure of the assumed background, not of the bounce. Model X, which hands over to radiation, does not fail.

**Amplification versus isotropy (panel b).** For contraction a ∝ |t|^p:
- the contracting phase amplifies long-wavelength modes with exponent 2ν_in = 2|p/(1−p) − ½|;
- the shear fraction scales as a^−(6−2/p);
- isotropy is stable only for p ≤ 1/3, i.e. equation of state w ≥ 1, and there 2ν_in ≤ 1;
- the scale-invariant case, 2ν_in = 3, requires matter contraction (p = 2/3), where shear grows as a⁻³.

This is likely the known anisotropy problem of matter bounces, whose standard cure is an ekpyrotic phase (PRIOR_ART L84, unread).

**Not computed:**
- Non-Gaussian correlations. A cubic coupling must be specified first; linear transfer of a Gaussian state stays Gaussian.
- Coherence survival. No environment is modelled.
- Metric perturbations of a sourced bounce.

These are queued for part 2 (OQ-103).

## 2. E120 part 1: does an effective bounce form a child universe?

The model is an Oppenheimer–Snyder dust star starting from rest at 5 R_s, under the effective Friedmann equation H² = (8π/3)ρ(1 − ρ/ρ_c) − 1/a².
- Scanned: masses 10, 4.3×10⁶ and 10⁹ M☉; ρ_c = 10⁵⁰ kg m⁻³, 10⁷⁰ kg m⁻³ and 0.41 ρ_Planck.
- Solved exactly by quartic roots plus 100-digit quadrature.
- Cross-checked against direct integration to 3×10⁻¹¹.

| Criterion (pre-set) | Result |
|---|---|
| C1 bounce, finite curvature | **satisfied**. a_min/a₀ = 10⁻¹² to 10⁻³³. At ρ_c = 0.41 ρ_P the bounce curvature is ≈ 318 in Planck units, so the effective description is marginal there. |
| C2 child grows ≥ 10¹⁰ R₀ | **fails**. a_max/a₀ = 1 to 10⁻¹⁶. The period is 3.5 ms, 25 min and 4 days for the three masses. Converting a fraction ε of the mass to radiation at the bounce lowers the next maximum to (1 − ε)a₀. |
| C3 causally separated from the parent | **fails** (analytic argument). The expansion is a white hole re-entering the same exterior. Choosing a new sheet is put in by hand, and white holes are unstable (Eardley, recalled). |
| C4 matter NEC | Holds for the matter. The effective geometry violates the NEC only while ρ > ρ_c/2, a fraction of 10⁻¹⁸ to 10⁻⁴⁹ of the cycle. |

## 3. What this means for DNUM

The two critical items point to the same structural gap:
- **Inheritance** needs a contracting phase that both amplifies and stays isotropic (E119).
- **Formation** needs a child that both grows and separates from the parent (E120).

In every model tested so far, each pair is either in tension or missing. These are the conditions a viable DNUM cosmogenesis must meet:
- OQ-103: an ekpyrotic-phase inheritance observable;
- OQ-104: the creation rate needed for growth, plus a separation mechanism.

Neither has been shown impossible. Neither has a working model.

## 4. PRS09 tract (E122–E126)

Accepted as proposed and queued after E119 and E120 part 2:
- E122 (material atlas) builds on E113b.
- E123 and E126 address OQ-102.
- E124 supersedes E113a.

From now on, every κ claim is tagged with its limit (mathematical, physical or engineering). All existing κ results are **mathematical-limit** claims.

## Integrity

- **Tests.** `TESTS/test_cp24_regressions.py`, 4 tests:
  - the matter-bounce k⁻⁶ spectrum and verdicts;
  - the exclusion map;
  - the E120 return to a₀ with the ODE cross-check and conversion test;
  - a recomputed E120 case.
  - Full suite: **181 pass**.
- **Failed methods (kept):**
  - The first E120 integration failed to find any bounce; the density spans up to about 80 orders of magnitude.
  - The first quadrature returned complex values from root cancellation. It was replaced by exact factorisation.
  - Verdict strings had been written before the results. They were removed, and verdicts are now computed.
  - The pre-set R1 verdict for S and W is kept and annotated rather than reclassified.
- **Ledgers:**
  - claims CL-168-QUAL and CL-170 to CL-172;
  - OQ-103, OQ-104;
  - PRIOR_ART L83, L84; MISSING_SOURCES 52–53;
  - registry entries E119 p1, E120 p1 and T-CP24.
- Nothing submitted. No novelty claimed. P01 and P02 are private.
