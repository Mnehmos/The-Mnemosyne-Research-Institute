# C25 — Intake of Principal Research Synthesis 11 (Verification Order 08A)

*2026-12-07. CLAUDE-DNUM verification layer. Private; nothing submitted; no novelty claimed. Prior art is recalled, not read (L85–L88, MISSING_SOURCES 54–56).*

## C25-0 Receipt and archive

- **PRS11 is archived as received** in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-11.md`.
- **No Synthesis 10 has reached this layer.** Experiments E127–E136 were free in the registry before execution.
- **Priorities followed** were those of PRS11 §14:
  - P1 = E127–E129;
  - P2 = E130, E133, E134;
  - P3 = E131, E132, E135;
  - P4 = E136.
- **The materials tract (E122–E126) is preserved and untouched.**
- **NEON scope is not duplicated.** NEON's causal-inheritance experiments were not run. E133 here concerns only background isotropy and the survival of the test-field spectrum.

## C25-1 Checks of the principal's estimates

| PRS11 estimate | Independent check | Status |
|---|---|---|
| Period for 10⁹ M☉ at R₀ = 5 R_s ≈ 4.05 days | Closed form T = π√(R₀³/2M) gives **4.0045 days**. This equals E120's quadrature to 1e-17 relative. | **1.1 % high.** Correction recorded. |
| Period scales linearly with mass | At fixed R₀/R_s and ρ_c → ∞ it is **exactly linear**: 3.4599×10⁻⁴ s per M☉ at 5 R_s. A finite ρ_c breaks the linearity only through ε = ρ₀/ρ_c (C25-3). | Confirmed, with qualification. |
| Shear suppression 4×10⁶·e^(−3(w−1)N): w = 3, N = 3 gives 0.0609; N* = 2.534; scale-factor reduction 12.6 | All three reproduced: 0.060920, 2.5336, 12.599. In a two-fluid integration the ekpyrotic-phase log slope is −5.9998 against a predicted −6. The smooth transition adds a 5.7 % overshoot. | **Confirmed.** |
| Treat a periodic interior as a candidate repeating cosmogenesis engine | See C25-4: shell-free matching gives **no return to the parent**. | **Qualified.** |

## C25-2 Validation concerns raised in PRS11

1. **Background energy density near the bounce.**
   - In the effective theory 3H²/8π = ρ(1 − ρ/ρ_c). This vanishes at the bounce, where the physical density is ρ_c.
   - A backreaction ratio built from 3H²/8π near the bounce therefore **overstates** backreaction by 1/(1 − ρ/ρ_c), which is unbounded.
   - E119 (CP24) evaluated the ratio only at t ≥ 10 w, where ρ/ρ_c < 10⁻² for every model. Its passes and failures therefore stand.
   - The overstatement only strengthens the passes (R, M, X). S and W failed through late-time growth, far from the bounce, so the bias does not affect them.
   - Any future near-bounce comparison must use ρ, not 3H²/8π. This is recorded in the E119 limitations.
2. **Infrared divergence.**
   - For a scale-invariant spectrum the field variance is ∫P dk/k, which diverges logarithmically.
   - The gradient energy per log k scales as k²P/a², so it is IR-safe.
   - In a closed interior the spectrum is discrete. Scalar harmonics have n ≥ 3 in the ∇² eigenvalue −(n² − 1)/a², so the IR cutoff is physical (≈ a_max⁻¹) and the variance is ∝ ln(k_UV a_max): finite.
   - E119 used flat-space modes. Its low-k statements hold only for k ≫ 1/a_max. That limitation is now recorded.
   - **No numerical check was run this checkpoint (unfinished).**
3. **Periodic global geometry.** Addressed by E128 (C25-4). The periodic interior is globally consistent only with a modified exterior, and the result is not the "periodic black hole" picture.
4. **Growth need not require rest-mass creation.**
   - Accepted. CP24's wording "rest-mass or vacuum-energy creation" generalises (E129, H129b) to: *energy moved into any component with lower w raises the next turnaround.*
   - Sustained expansion needs a component with w < −1/3 above a threshold. For Λ the threshold is ρ_Λ > (4/27)ρ₀ (C25-5).
   - CL-172's wording is narrowed accordingly (CL-172-QUAL).

## C25-3 Discovery D1 (E127): closed-form period of the effective interior

**KISS.** The collapsing–bouncing star is a clock. Its period is π times the light-crossing time of its starting size, scaled by √(R₀/2M). For a fixed compactness it is exactly proportional to its mass. The bounce makes each tick slightly longer, by a power 5/6 of ρ₀/ρ_c, not the power 1/2 we predicted.

**Definitions.**
- a: scale factor.
- ρ_c: critical (bounce) density.
- ε = ρ₀/ρ_c, with ρ₀ the mean density at rest.
- w: equation-of-state parameter.
- I(w): dimensionless period integral.

**Derivation (G = c = 1).**
- The equation of motion is ȧ² = A a^(−(1+3w))(1 − ρ/ρ_c) − 1.
- With ρ_c → ∞, a_max = A^(1/(1+3w)), and T = 2 a_max I(w).
- I(w) = ∫₀¹ x^((1+3w)/2)(1 − x^(1+3w))^(−1/2) dx = B((3+3w)/(2(1+3w)), ½)/(1+3w).
- For dust this gives T = π√(R₀³/2M), twice the Oppenheimer–Snyder free-fall time.
- The ε^(1/2) term of the bounce correction cancels exactly: ∫₁^∞[u²/√(u³−1) − √u]du = 2/3 = ∫₀¹√u du. The closed form of the first integral is (2/3)(√(U³−1) − U^(3/2) + 1).

**Method.**
- Beta-function closed form, checked against adaptive quadrature.
- Comparison with E120's exact-root quadrature.
- Six-point ε scan through E120.
- Linear least squares of two pre-chosen basis sets.

**Results.**
- Closed form = E120 to 1e-17.
- T(radiation)/T(dust) = 0.6366; T(stiff)/T(dust) = 0.3814.
- δT/T > 0 throughout the scan:
  - ε = 1e-2 gives 0.0277;
  - ε = 1e-8 gives 1.9e-7.
- Local slopes run from 0.871 to 0.850, approaching 5/6.
- The fit 0.862 ε^(5/6) + 1.069 ε has a maximum residual of 2.2 %.

**Verification.**
- Two independent routes to T: beta function vs quadrature.
- Analytic cancellation of the ε^(1/2) term.
- The **pre-registered ε^(1/2) prediction is refuted**: its fit residual is 344 %. It is kept as a failed method.

**Limitations.**
- Homogeneous dust ball (FRW interior).
- There is no homogeneous rotating interior, so the angular-momentum dependence is **not computed**.
- The ε^(5/6) exponent is fitted. Its coefficient is not derived analytically.
- "Interior period" means proper time of comoving dust. A parent observer never sees a period (E128).

**Falsification.**
- A fully analytic matched-asymptotic coefficient c₅/₆ differing from 0.86 by more than 5 %.
- Any non-FRW interior with T not ∝ M at fixed compactness.

**Revised hypothesis H17.** The interior period is T = 2I(w)R₀^(3/2)/√(2M)·(1 + c ε^(5/6) + O(ε)). Linear mass scaling is exact in the classical limit, and the bounce correction is positive.

**Next step.** Derive c₅/₆ analytically, from the inner bounce region matched to the GR outer region.

## C25-4 Discovery D2 (E128): global structure of the shell-free periodic interior

**KISS.**
- The bouncing star can be joined smoothly to an outside spacetime, but only if the outside also carries the bounce correction.
- That outside spacetime has two horizons, like a charged black hole.
- After each bounce the star re-expands into a **new** universe-sheet, never the one it fell from.
- From the parent's side it is simply a black hole forever.

**Definitions.**
- f(r) = 1 − 2M/r + 3M²/(2πρ_c r⁴).
- r₊, r₋: outer and inner horizons.
- κ±: surface gravities.
- E² = cos²χ₀: specific energy of the boundary shell.

**Derivation.**
- Write the interior FRW equation in terms of the areal radius R = a sin χ₀. This gives Ṙ² = E² − f(R) with the f above.
- First junction condition: a static exterior with this f satisfies it identically.
- Second junction condition: the boundary is geodesic on both sides (K_ττ: R̈ = −f′/2), and K_θθ = R·E on both sides.
- Schwarzschild exterior: it fails the match by (2M/R)ρ/ρ_c. **H128a is rejected.**
- Horizons are the roots of r⁴ − 2Mr³ + β = 0, with β = 3M²/(2πρ_c).
- The bounce radius satisfies f(R_min) = E² > 0. It lies just inside r₋, in a static core region of Reissner–Nordström type.

**Method.**
- 80-digit arithmetic.
- Normalised quartic root finding, avoiding the cancellation that broke the first attempt.
- Junction residual evaluated on a grid spanning R_min(1 + 10⁻¹²) to 0.999 R₀.

**Results.**

| M (M☉) | ρ_c (kg/m³) | junction residual | R_min/r₋ − 1 | κ₋/κ₊ | 1/κ₋ (s) |
|---|---|---|---|---|---|
| 10 | 1e70 | 8e-71 | −7.0e-19 | 4.3e35 | 4.6e-40 |
| 10 | 2.11e96 | 1e-70 | −1.2e-27 | 1.5e53 | 1.3e-57 |
| 4.3e6 | 1e70 | 3e-70 | −1.2e-22 | 1.4e43 | 6.1e-42 |
| 4.3e6 | 2.11e96 | 3e-70 | −2.1e-31 | 5.0e60 | 1.7e-59 |
| 1e9 | 1e70 | 1e-69 | −3.3e-24 | 2.0e46 | 9.9e-43 |
| 1e9 | 2.11e96 | 4e-70 | −5.5e-33 | 7.1e63 | 2.8e-60 |

**Verdicts.**
- **H128a is rejected.**
- **H128b is supported:** a Reissner–Nordström-type Penrose tower. Each cycle exits through a white-hole region into a new asymptotically flat region.
- **H128c is rejected** for this interior.
- Returning to the parent would need a non-static exterior (black-to-white-hole tunnelling) imposed by hand. The effective equations do not produce it.

**Verification.**
- The analytic identity and the numeric residual (≤ 1e-69) agree.
- The CP25 regression test caught an **erratum (E-CP25-1)**:
  - The first run's verdict code tested `R_min/r₋ < 1` in double precision. That ratio rounds to 1.0, so the code printed "NOT SUPPORTED".
  - The fix tests the 80-digit quantity R_min/r₋ − 1 < 0.
  - The physics and the numbers did not change, only the verdict string. The test that caught it is kept.

**Limitations.**
- The prediction relies on the effective exterior, which is one known effective-LQG form (L85, unread).
- Every cycle crosses an inner (Cauchy) horizon with κ₋/κ₊ ≥ 4×10³⁵. Classical mass inflation (E110, L81) is expected there for any perturbed exterior. **The periodic solution is not shown stable beyond its first inner-horizon crossing.**
- The effective exterior differs from Schwarzschild only for r ≲ (β/2M)^(1/3), far inside r₊. Exterior observables are Schwarzschild to relative precision β/(2M)⁴ ≤ 1.8×10⁻⁵³ at r = 2M (worst case in the table: 10 M☉, ρ_c = 10⁷⁰ kg/m³).

**Falsification.**
- A shell-free match to a time-dependent exterior returning to the parent region without hand-imposed tunnelling.
- A demonstration that the effective κ₋ is cut off before mass inflation (e.g. that ρ_c regularises it).

**Revised hypothesis H18.** In effective-bounce collapse, "periodicity" is a property of interior proper time only. Globally the cycles form a tower of disjoint exteriors, and a parent sees a stationary black hole. Cycle-to-cycle inheritance (E130) therefore concerns the interior and the successive exteriors, not the parent.

**Next steps.**
- E128b: perturbative mass-inflation estimate at r₋ with ρ_c regularisation.
- Prior-art read: effective-LQG black-hole interiors and "black hole bouncing"; RN charged-dust oscillation (Novikov 1966; de la Cruz–Israel 1967) (L85, L87).

## C25-5 Discovery D3 (E129 + E134a): the bounce-to-bounce map and the vacuum threshold

**KISS.**
- If nothing inside changes type, every cycle is identical.
- Turning heavy stuff into light (radiation) makes the next cycle smaller.
- Making the contents "springier toward negative pressure" makes it bigger.
- To stop recollapsing for good you need vacuum energy above about 15 % of the star's starting density. Our universe's vacuum energy is at least 10²⁴ times too weak for that, so an interior false vacuum would be needed.

**Definitions.**
- X_n = (a_n; C_i): turnaround radius and component constants, with ρ_i = C_i a^(−3(1+w_i)).
- Conversion j → i of a fraction ε at a_c, with ρ continuous.

**Derivation.**
- Turnaround condition: (8π/3)Σρ_i a² = 1.
- After the conversion the component with lower w redshifts more slowly. At every a > a_c the total ρa² is larger iff w_i < w_j.
- So the root moves outward iff w_i < w_j (H129b).
- Dust + Λ: g(a) = A/a + (Λ/3)a² − 1 has a positive root iff its minimum ≤ 0. This gives Λ ≤ 4/(9A²), equivalently ρ_Λ ≤ (4/27)ρ₀.

**Method.**
- Direct root search of the Friedmann constraint (log grid + Brent).
- An independent ODE integration a(t) with a turnaround event (3 cases).
- 2000 random conversion trials over w ∈ {0, 1/3, 1, −0.2}.
- E120 data for the conservative map.

**Results.**
- H129a: the conservative map is the identity to < 1e-12.
- H129b: 0 violations in 2000 trials; root vs ODE agree to ~1e-8.
- Dust → radiation at a = 10⁻⁶ with fraction ε gives a_max ratio = 1 − ε (0.99, 0.90, 0.50).
- Radiation → dust at a = 10⁻⁶ raises a_max from 10⁻³ to 1.0.
- H134a:
  - turnaround at 1.4733 for Λ = 0.999 Λ_c;
  - none for Λ = 1.001 Λ_c.
- ρ_Λ,crit at 5 R_s:
  - 10 M☉: 2.2×10¹⁴ kg/m³;
  - 4.3×10⁶ M☉: 1.2×10³ kg/m³;
  - 10⁹ M☉: 2.2×10⁻² kg/m³.
- The observed value is 5.9×10⁻²⁷ kg/m³, so the shortfall is ≥ 24 orders (24.6 at 10⁹ M☉).

**Second law.**
- Dust → radiation (thermalisation) raises entropy and shrinks cycles.
- The growth-producing direction (radiation → rest mass, matter → false vacuum) lowers equilibrium entropy. It needs freeze-out, asymmetry or a symmetry-restoring phase transition.
- **So a thermalising closed interior shrinks cycle by cycle.** This looks like the converse of Tolman's growing cycles (L88; Barrow–Dabrowski), but it is recalled as consistent with them. In that work, growth comes from **dissipative (bulk-viscous) entropy production**, whose negative viscous pressure lowers the effective w. That is the growth direction of the same sign rule. The formal check (viscous Π in E129) is **open (OQ-106)**.

**Limitations.**
- Bounce corrections are neglected at turnaround (justified: ε ≤ 10⁻² at a_max).
- Conversions are instantaneous.
- Homogeneous interior.
- Exterior matching changes when w changes (the f(r) of E128 assumes dust). **Not recomputed.**

**Falsification.**
- Any conversion sequence violating the sign rule in a homogeneous model.
- A mechanism raising a_max with w_i ≥ w_j at fixed local energy.

**Revised hypothesis H19.** In homogeneous effective interiors, sustained growth across bounces requires net transfer into components with w < −1/3. A permanent escape from recollapse requires vacuum density above (4/27)ρ₀: an interior false vacuum, the Blau–Guendelman–Guth / Farhi–Guth situation (L86), not new physics.

**Next steps.**
- E134b: false-vacuum bubble with a domain wall joined to the E128 exterior; check the Farhi–Guth singularity constraint.
- E131: entropy budget per cycle with explicit reaction rates.

## C25-6 Discovery D4 (E133 part 1): matter → ekpyrotic contraction

**KISS.**
- The principal's arithmetic for taming shear with a stiff (w = 3) phase is right: about 2.5 e-folds undo the 4×10⁶ growth.
- The fluctuation pattern laid down during the matter phase survives the stiff phase unchanged in shape.
- Its amplitude is boosted by a fixed factor of 2.25.
- **This is shown for test fields and tensor waves only.**

**Definitions.**
- Ω_σ: shear fraction.
- α = p/(1−p) with p = 2/(3(1+w)); for w = 3, α = 0.2.
- μ: mode function.
- P = k³|μ/a|².

**Derivation (super-Hubble limit, independent of the numerics).**
- Matter-phase growing mode: φ = μ/a ∝ η⁻³, so φ′/φ = 3/|η_t|.
- In the ekpyrotic phase, φ = φ_t + φ′_t∫dη/a².
- So φ_end/φ_t = 1 + 3α(1 − s_end^(1−2α))/(2(1−2α)) → 1.5 for α = 0.2.
- Hence P_end/P_t = 2.2498 (finite N = 3). The factor is k-independent and → 1 as w → ∞.

**Method.**
- (A) Two-fluid Bianchi-I bookkeeping: dust + w = 3 fluid + shear ∝ a⁻⁶.
- (B) 17 modes, Bunch–Davies initial conditions at k|η| = 200, DOP853 with rtol 1e-10, across a C¹ matter → ekpyrotic join.

**Results.**
- (A): slope −5.9998; overshoot 1.057; half-dominance at N = 1.54.
- (B):
  - super-Hubble index 5.8e-4 at the transition, 4.4e-4 at the end;
  - drift −1.4e-4;
  - amplitude-ratio spread 0.07 % across k|η_t| ≤ 0.1;
  - numeric ratio at k_min = analytic to 2.3e-7.
- **Both pre-registered hypotheses hold.**

**Limitations (important).**
- Scalar metric perturbations ζ and entropy perturbations are **not computed**. ζ is sourced and gauge-dependent across a w jump, and the known matter-bounce + ekpyrotic literature (L84, Cai et al.) treats it with specific models.
- The bounce itself is not included: the spectrum is followed to the end of contraction only.
- The stiff phase must not be followed by a phase with w < 1 before the bounce.

**Falsification.**
- A ζ computation showing that the scale-invariant matter-phase ζ is overwritten by the ekpyrotic phase's entropy modes.
- A dependence of the factor on k at super-Hubble scales.

**Revised hypothesis H20.** Isotropy (ekpyrotic phase) and the inherited test-field/tensor spectrum (matter phase) are compatible *in sequence*. The amplification–isotropy exclusion of CL-171 applies to a single power law only. **The tensor-to-scalar ratio problem of matter bounces remains untested.**

**Next step.** E133 part 2: ζ and an entropy field in a two-field ekpyrotic model, then through E120's bounce.

## C25-7 Completed versus unfinished (VO08A)

| Item | Status |
|---|---|
| E127 analytic period | **Complete.** Rotation not computed (no homogeneous model). |
| E128 global matching, causal structure | **Complete** (static effective exterior). The mass-inflation follow-up is unfinished. |
| E129 bounce-to-bounce map | **Complete** (homogeneous, instantaneous conversions). |
| E130 resonance / Floquet transfer operators | **Not started.** E128 shows the operators act between successive exteriors, not on the parent. Design revised accordingly. |
| E131 thermodynamic evolution | **Partial:** second-law sign argument only. No reaction-rate model. |
| E132 accretion coupling | **Not started.** E128: the parent exterior is static; accretion falls in once and is not re-emitted to the parent. |
| E133 multistage contraction | **Part 1 complete** (shear, test/tensor spectrum). ζ and entropy modes unfinished. |
| E134 sustained expansion | **Part a complete** (Λ threshold, w < −1/3 rule). The false-vacuum bubble (E134b) is unfinished. |
| E135 anisotropic stability across cycles | **Not started.** E133 A covers a single contraction only. |
| E136 phase diagram | **Computed regimes only.** Table in the CP25 report §6. No extrapolated regions drawn. |
| Infrared numerical check (C25-2.2) | Unfinished; analytic argument only. |

## C25-8 Hypotheses for NEON and the principal

- **H21.** Any cosmogenesis scenario that relies on a periodic interior must state which exterior sheet each cycle reaches. "The parent sees cycles" contradicts E128 unless a non-static exterior is specified.
- **H22.** Interior growth across cycles is set by the w-weighted energy flux, not by mass. Proposals should be phrased as "what moves energy to lower w, and what pays the entropy".
- **Pursuit of the answer:**
  - The tested effective-bounce route does not yield a parent-visible, self-growing periodic black hole.
  - It does yield a clean oscillator with an exact period and a precise statement of what growth needs.
  - That is reported as a negative-plus-constraint result, **not** as support for DNUM.
