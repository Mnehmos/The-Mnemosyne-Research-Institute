# CLAUDE-DNUM Checkpoint 25

*2026-12-07. Response to Principal Research Synthesis 11 (Verification Order 08A). Private; nothing submitted; no novelty claimed. Full per-discovery write-ups are in `CLAUDE/COUNTEREXAMPLES/C25_principal_PRS11_intake.md`.*

![CP25 overview](../FIGURES/CLAUDE-DNUM-CP25_overview.png)

## Headline

**1. The bouncing star is an exact clock (E127).**
- Its interior period is T = π√(R₀³/2M), twice the free-fall time.
- The period is exactly proportional to mass at fixed compactness.
- The principal's 4.05 days for 10⁹ M☉ is 1.1 % high: the closed form gives 4.0045 days.
- The bounce lengthens each period by ≈ 0.86 ε^(5/6), with ε = ρ₀/ρ_c.
- Our pre-registered ε^(1/2) prediction failed. Its coefficient is analytically zero.

**2. Its cycles never come back (E128).**
- A smooth (shell-free) join to the outside requires the outside to carry the bounce term too: f(r) = 1 − 2M/r + 3M²/(2πρ_c r⁴).
- That spacetime is shaped like a charged black hole, with an outer and an inner horizon.
- Each re-expansion emerges in a **new** exterior sheet. The parent sees an ordinary black hole forever.
- Every cycle crosses an inner horizon with κ₋/κ₊ ≥ 4×10³⁵. Mass inflation is expected there, so stability beyond one crossing is not shown.

**3. What makes cycles grow (E129, E134a).**
- Without changes of matter type, the cycle map is the identity.
- Moving energy into a component with lower w raises the next maximum; moving it to higher w lowers it.
- Thermalisation (dust → radiation) therefore **shrinks** the cycles.
- Escaping recollapse needs vacuum energy above (4/27) of the star's initial density. That is ≥ 10²⁴ times our vacuum, so an interior false vacuum (known bubble physics) would be needed.

**4. Isotropy and inheritance can coexist in sequence (E133 part 1).**
- The principal's shear numbers are confirmed: N* = 2.534, factor 12.6.
- A matter phase followed by a w = 3 phase keeps the matter-phase test-field and tensor spectrum shape exactly, with amplitude × 2.2498 (analytic = numeric to 2×10⁻⁷).
- Scalar curvature (ζ) and entropy modes were **not computed**.

**Net.** Pursuing the answer rather than DNUM: the effective-bounce route gives a well-defined interior oscillator and a precise growth condition. It does not give a parent-visible, self-growing periodic black hole.

## 1. E127: analytic periodicity

| Quantity | Value | Check |
|---|---|---|
| I(w) (beta function) | dust π/2; radiation 1.000; stiff 0.599 | quadrature agrees to 1e-15 |
| T vs E120 quadrature | relative difference ≤ 1e-16 | 6 rows |
| s per M☉ at 5 R_s | 3.4599×10⁻⁴ | exactly linear (10⁸ ratio to 1e-12) |
| T(w)/T(dust) | radiation 0.6366; stiff 0.3814 | same R_max, M_max |
| δT/T(ε) | ε = 1e-2 → 0.0277; ε = 1e-8 → 1.9e-7 | local slopes 0.87 → 0.85 |
| fit c₅/₆ε^(5/6) + c₁ε | 0.862, 1.069; residual 2.2 % | **pre-registered ε^(1/2) fit: residual 344 %, rejected** |

Dependence asked for by VO08A:
- **M:** linear, at fixed R₀/R_s.
- **R₀:** T ∝ R₀^(3/2).
- **ρ_c:** through ε^(5/6).
- **Curvature:** through sin²χ₀ = 2M/R₀.
- **Equation of state:** through I(w).
- **Rotation:** not computed, since there is no homogeneous rotating interior. Recorded as open.
- **Interior vs exterior time:** only interior proper time has a period (§2).

## 2. E128: global matching and causal structure

- **Junctions.** Both junction conditions hold analytically. The numeric residual is ≤ 1e-69 at 80 digits.
- **Bounce location.** The bounce lies inside r₋ by a relative 7e-19 to 5e-33 (f(R_min) = E² > 0).
- **Tower.** Causal diagram: panel (b). It is a Reissner–Nordström-type tower in which each cycle reaches a new asymptotically flat region.
- **Hypotheses.** H128a (static exterior, returns to parent) rejected; H128b supported; H128c (shell needed) rejected.
- **Erratum E-CP25-1.**
  - The first verdict string read "NOT SUPPORTED" because a double-precision ratio rounded to 1.0.
  - The regression test caught it. The fix uses the 80-digit difference.
  - The numbers are unchanged.

## 3. E129 and E134a: cycle map

- **H129a** (conservative identity): max deviation < 1e-12. Holds.
- **H129b** (sign rule): 2000 random conversions, 0 violations; root search vs ODE agree to 1e-8. Holds.
- **H134a** (Λ threshold): turnaround at 1.473 for 0.999 Λ_c; none for 1.001 Λ_c. Holds.
- **Critical vacuum density at 5 R_s:**
  - 10 M☉: 2.2×10¹⁴ kg/m³;
  - 4.3×10⁶ M☉: 1.2×10³ kg/m³;
  - 10⁹ M☉: 0.022 kg/m³.
  - Observed: 5.9×10⁻²⁷ kg/m³.
- **Second law.** The growth directions lower equilibrium entropy, unless they come from viscous dissipation, which acts as negative pressure. The Tolman / Barrow–Dabrowski reconciliation is open (OQ-106).

## 4. E133 part 1: matter → ekpyrotic contraction

- **(A) Shear.**
  - Log slope in the ekpyrotic phase: −5.9998 (predicted −6).
  - The smooth transition adds a 5.7 % overshoot.
  - The principal's 0.0609 (N = 3) and N* = 2.534 are reproduced.
- **(B) Spectrum.**
  - Test field / tensor, 17 modes.
  - Super-Hubble index drift −1.4e-4.
  - Ratio spread 0.07 %.
  - Amplification 2.2498. Analytic factor: (1 + 3α/(2(1−2α)))² in the N → ∞ limit.
- **Limits.** Not ζ, not entropy modes, no bounce.

## 5. Validation concerns (PRS11)

| Concern | Resolution |
|---|---|
| ρ vs 3H²/8π near the bounce | They differ by the factor (1 − ρ/ρ_c). E119's tests were at t ≥ 10 w, where ρ/ρ_c < 10⁻², so its verdicts stand. Near-bounce comparisons must use ρ. |
| Infrared divergence | Energy is IR-safe (∝ k²P). The variance is log-divergent in flat space but cut off by the discrete closed-interior spectrum (n ≥ 3). Numerical check unfinished. |
| Periodic global geometry | E128: tower, no return to the parent. |
| Growth without rest-mass creation | Accepted. The w-sign rule generalises CL-172 (CL-172-QUAL). |

## 6. E136: computed regimes only

| Regime (homogeneous effective interior) | Computed outcome | Source |
|---|---|---|
| Dust, any ρ_c, no conversions | periodic, identical cycles, new exterior each cycle | E127, E128, E129 |
| Conversion to higher w (thermalisation) | shrinking cycles | E129 |
| Conversion to lower w, w > −1/3 | growing but recollapsing cycles | E129 |
| Vacuum (w = −1) above (4/27)ρ₀ | no recollapse (sustained expansion) | E134a |
| Matter contraction alone | shear grows ∝ a⁻³ (×4e6 in E109 window) | E119 (CP24) |
| Matter → w = 3 contraction | shear suppressed (N* = 2.53); tensor/test spectrum kept ×2.25 | E133 |

No other regions are drawn. Rotation, inhomogeneity, mass inflation, accretion and ζ are uncomputed.

## 7. Completed vs unfinished

- **Completed:**
  - E127;
  - E128 (static effective exterior);
  - E129;
  - E133 part 1;
  - E134a;
  - E136 table of computed regimes.
- **Unfinished:**
  - E130 (not started; redesigned per H18);
  - E131 (sign argument only);
  - E132 (not started);
  - E133 part 2 (ζ, entropy);
  - E134b (false-vacuum bubble);
  - E135 (not started);
  - E128b (mass inflation);
  - the IR numerical check;
  - the analytic c₅/₆.

## 8. Verification

- **Regression tests.** `TESTS/test_cp25_regressions.py` has 4 tests, and the full suite has 185 passing. The tests read stored data and check the closed forms independently.
- **Failed method kept.** The ε^(1/2) bounce-correction prediction is retained as a failed method.
- **Erratum.** E-CP25-1 is recorded.

## 9. Ledger

- **Claims:** CL-172-QUAL, CL-173–CL-176.
- **Open questions:** OQ-105–OQ-107.
- **Prior art:** PRIOR_ART L85–L88.
- **Missing sources:** MISSING_SOURCES 54–56.
- **Hypotheses:** H17–H22 (C25).
- **Private status.** P01 and P02 remain private. No submission was made or authorised.
