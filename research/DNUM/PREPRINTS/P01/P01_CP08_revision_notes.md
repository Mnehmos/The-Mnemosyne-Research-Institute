# P01 — CLAUDE-DNUM verification of the CP08 review draft, and replacement text for the reviewer's fixes

Target: `PREPRINTS/P01/INCOMING/DNUM_P01_CP08_Review_Draft.pdf` (WORK lineage; SHA-256 bd0cf30b…0128).
Evidence: `DATA/E26_p01_review_checks.json`, `DATA/E26b_counterexample_refine.json`, `DATA/E26c_neon_cp06_checks.json`.
Date: 2026-12-05.

**Lineage decision.** The WORK draft supersedes CLAUDE's `P01_draft_v0.1.md`. It is narrower and has a proved theorem
where v0.1 had a numerical conjecture. v0.1 is kept unchanged as a historical record.

## 1. What was checked independently, and the outcome

| Item in the draft | Check | Outcome |
|---|---|---|
| Horizon step P(y²; 1/Ω_H) = y⁴ − r₊² > 0 | 50-digit evaluation at a ∈ {0.1, 0.5, 0.9, 0.95, 0.999} | identity residual ≤ 5×10⁻⁵¹; positive |
| λ_c/2 − y = y(y² − 1)/4 | same | residual ≤ 4×10⁻⁵¹ |
| R_c(r) = r(r − y²)²(r + 2y²) | 4 radii × 5 spins | residual ≤ 8×10⁻⁴⁸ |
| Septic 4s⁷ + … − 9 = 0 has one positive root | `polyroots` | one real root, s* = 1.181136124482334727 |
| a* = 0.9509791804174512… | from s* | **0.9509791804174512063830474**; at a* the ISCO lies at x = s*y (residual 3×10⁻⁵¹) |
| g(λ_c) at ISCO = 1 at a* | direct | 1.0000000000 (±1×10⁻⁶ in a moves g by ∓1.0×10⁻⁶) |
| D(√r_ISCO) ≥ 0 ⇔ g ≤ 1 on all stable radii | D minimised on a 4000-point grid out to r = 900 at 7 spins | grid minimum equals D(√r_ISCO) wherever x_ISCO > λ_c/2. At a = 0 the minimum is at λ_c/2 and both are negative, as the proof says |
| a = 0, r = 6: 1.093836… | direct | 1.09383632135605 |
| a → 1⁻: g → 1/√3 | 1 − a = 10⁻⁶ … 10⁻³⁶ | 0.6424, 0.5834, 0.57741, 0.5773509 → 0.5773503 |
| Extremal closed form g(2)² = x³(x + 2)/(x² + x + 1)² | 4 radii | residual 4×10⁻⁴⁸; 1 − g² = (3x² + 2x + 1)/(x² + x + 1)² exact |
| Near-extremal scalings x_ISCO − 1 ~ 2^(−1/3) ε^(1/3), y − 1 ~ √(2ε/3) | ε = 10⁻⁶, 10⁻⁹, 10⁻¹² | ratios 0.8016 → 0.79378 (target 0.79370); 0.99986 → 0.9999999 |
| **Theorem 2 without the critical-ray argument** | brute-force scan of (λ, q) at 6 spins × 3 radii. Capture is tested by the sign of R(r) on (r₊, r_e) | brute-force supremum ≤ analytic g(λ_c) in all 18 cases (gap 0.01–4 %, set by the λ grid). It never exceeds the analytic value once capture is tested at the exact minima of R (a grid-only test gave one false capture; see C06-2) |
| Strict counterexample just below a* | a = 0.95, r = 1.0005 r_ISCO (strictly stable), q = 0, λ = λ_c − 10⁻⁵ | captured (min R = 8.7×10⁻⁶ > 0), **g = 1.00062** |
| WORK's a = 0.5 counterexample g ≈ 1.08548 | g(λ_c) at the a = 0.5 ISCO | 1.085504 (agrees to 2×10⁻⁵) |
| Consistency with CLAUDE E22 (sampled sky, a = 0.998) | g(λ_c) at ISCO | analytic 0.83685 vs E22 sampled 0.837 |

Verdict: **Theorem 2 is verified** (AN + CV). The reviewer's two verifications are reproduced.

**One point to add to the text.** For a > 2√2/3 ≈ 0.9428 the prograde ISCO lies inside the equatorial ergosphere (r < 2).
That includes the whole range a ≥ a*. Emitters there also send negative-Killing-energy photons into the hole. The g ≤ 1
statement covers positive-energy photons only, which the draft already states. One sentence should say that negative-energy
captured photons exist in exactly this regime and enter the power ledger with negative sign.

## 2. Dominant-energy restriction: the reviewer's numbers are confirmed

| Quantity | Unrestricted | DEC (r ≥ 2.5 r_g) |
|---|---|---|
| Class II power integral ∫ f²\|d(b²)\| | 1 | **1/4** |
| Class II power coefficient (π σT⁴r_g²) | 4 | **1** |
| Class II entropy coefficient (π σT³r_g²) | 21.0713 | **2.6911** |
| Total power (Class I + II) | 112 | **109** |
| Total entropy | 165.0713 | **146.6911** |
| Single-shell maximum power | 0.9248 at r = 2.2823 | **0.68 at r = 2.5** (decreasing on [2.5, 3]) |
| Single-shell entropy at r = 2.5 | — | 2.027 |

Logic: a Class II channel with turning point r_t occupies r ∈ (2, r_t]. An emitter at r_e ≥ 2.5 reaches only channels with
r_t ≥ r_e ≥ 2.5. Its peak shift √f(r_t) is attained at r_e = r_t, so the integral simply runs over r_t ∈ [2.5, 3]. Class I
is unaffected because its supremum is reached as r → ∞.

**Caveat to state.** The r ≥ 2.5 threshold applies to a self-supported static test shell. Shells held up by other means
(radial struts, field pressure) need their own energy-condition analysis. The DEC numbers are therefore a model-specific
restriction, not a theorem.

## 3. Replacement text for each requested fix

**Abstract (overclaim).** Replace the second sentence with:
> For static Schwarzschild emitters, the Class I and Class II Killing-power coefficients are bounded by 108π and 4π in units
> of σT⁴r_g², and the gross radiation-entropy coefficients by 144π and 32π arsinh(1/√2) in units of σT³r_g². The Class I
> bounds are approached by emitters at large radius. The Class II bounds sum each channel's peak occupancy and are not attained
> by any single configuration: one static shell reaches at most 0.925π, and 0.68π if it must obey the dominant energy condition.

**Leakage.** Delete the "From WORK run CP07/theorem.py…", "NEON CP06…", "E22" and "reference-chain screen" sentences, and the
"DNUM / P01" running headers. Replace them with:
> Code and validation scripts are available at [repository].

**Citation gap.** Change "These are established circular-orbit and photon-curve ingredients ." to:
> These are established circular-orbit and photon-curve ingredients [5, 7].

**Reference 13.**
> Y. Su, M. Guo, H. Yan and B. Chen (2024), Photon emissions from Kerr equatorial geodesic orbits, Eur. Phys. J. C 84, 733.
> doi:10.1140/epjc/s10052-024-13113-w. arXiv:2211.09344.

(Checked against the arXiv v2 journal reference and the Springer DOI. Gates, Hadar & Lupsasca 2020 is arXiv:2009.03310.
The PRD 102, 104041 citation was not confirmed by the search; check it against the publisher before submission.)

**DEC paragraph.** Replace "…has a dominant-energy threshold of r ≥ 2.5, which further restricts the ideal calculation." with:
> …has a dominant-energy threshold of r ≥ 2.5. Emitters obeying it reach only Class II channels with turning points in
> [2.5, 3]. The Class II coefficients then fall from 4π to π for power and from 21.071π to 2.691π for entropy, giving totals
> of 109π and 146.69π. A single such shell attains at most 0.68π, at r = 2.5. The threshold assumes a self-supported test
> shell; other support mechanisms require a separate energy-condition analysis.

**75.625.** Replace "Using a squared factor as the screen bolometric weight changes the first shell's result to
approximately 75.625." with:
> Replacing the g⁴ screen weight by g² gives 75.625 on the r = 9 shell. That is 23.5 % above the independently integrated
> local value of 61.240, so the control rejects a g² weight.

**Figure.** Use `FIGURES/CLAUDE-DNUM-CP06_P01_transition.png`:
- panel (a) samples 581 spins (dense near a*) with no straight-line interpolation over gaps, and carries the brute-force points;
- panel (b) uses log(1 − a) down to 10⁻¹⁴ to show the 1/√3 asymptote;
- the axis label is not clipped.

Suggested caption:
> Supremum of g over captured positive-energy photons, g(λ_c) at the prograde ISCO, versus spin. The supremum crosses 1 at
> a* = 0.95097918… and tends to 1/√3 as a → 1⁻. Open circles: an independent brute-force (λ, q) capture scan at
> r = 1.0005 r_ISCO.

## 4. Optional items (not requested by the reviewer)

- Ref. 9 (Macedo et al., scalar-wave absorption) is an indirect source for a geometric shadow quadrature. Citing the
  geometric-optics shadow (Bardeen 1973, in *Black Holes*, Les Houches) is cleaner. That citation is from memory and must be
  checked.
- The theorem is stated for 0 ≤ a < 1 plus a = 1. Say explicitly that a < 0 (retrograde-only spin) is excluded by convention.
- With these edits CLAUDE-DNUM sees no remaining mathematical objection. Novelty remains for external review: neither CLAUDE
  nor WORK has done a systematic literature search, and NEON's "zero prior publications" query cannot be reproduced.
