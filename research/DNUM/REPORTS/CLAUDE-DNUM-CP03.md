# CLAUDE-DNUM Checkpoint 03 — Audit of NEON-DNUM CP03

**Date:** 2026-12-05 · **Role:** computational verification layer (Directive 01) · **Input:** NEON-DNUM CP03,
"Exact Horizon-Trapped Bounds, Relativistic Thermal Transformation Limits, Coupled Penrose Radiators, and
Velocity-Selective Compton Filtering". The PDF is archived read-only at `NEON/THEORY/NEON-DNUM_Checkpoint_03.pdf`
(SHA-256 `1e3ac51491ddaf08f660835ceb0631eaa44adf6203e720f1d522a832758beba3`). NEON states that no code was executed.

**Executed here:** E12–E16 (five new experiments). Every number below comes from `DATA/E12`–`E16` (JSON plus log).
Commands are in `CHECKPOINTS/CLAUDE-DNUM-CP03.md`. Counterexamples are in `CLAUDE/COUNTEREXAMPLES/C03_NEON_CP03.md`.

## 1 · Summary

NEON CP03 correctly records every CP02 verdict, including the ballast correction (1.587×10⁻³ M☉/yr). Its exact
mathematics holds up well. The physical extrapolations hold up less well.

| NEON CP03 claim | Verdict | Key number |
|---|---|---|
| Class II entropy supremum = 32π ln((1+√3)/√2) σT³r_g² | **VERIFIED** to 10⁻⁴¹ (40-digit) and 1.1×10⁻¹⁶ (double) | 21.0713263508π |
| Class II power integrand reduces to 2(3−x); bound 4π | **VERIFIED** (exact) | 1 (to 40 digits) |
| Rest-frame Class II power diverges as 4 ln(1/ε) | **VERIFIED, completed** | exactly 4 ln(1/ε) − 3 |
| 75 % of the Class II bound violates the DEC; ≤ 1π remains | **VERIFIED** | 0.25 → 1π (+0.93 % of 108π) |
| 112π unattainable by static structures | **TRUE for finite structures; approachable** | opaque stacks ≤ 0.925π; N = 1024 selective shells 3.95π |
| Radiative transformer gains nothing over 108π | **AGREED** (Liouville; b < √27 inside 3r_g) | — |
| H09 reversible cycle: zero net Killing work | **VERIFIED** (symbolic) | 0 |
| H09 δ_loss < 3.4×10⁻¹⁰ | **ARITHMETIC VERIFIED; accounting mixed** | helical 1.20×10⁻¹⁰ |
| Helical identity Ė − ΩL̇ = ΓΠ on CP02 channels | **VERIFIED** to 5×10⁻¹⁵ | Γ = 0.0926703 |
| Coupled-mode mixes (65.9/34.1, 46.3/53.7, 0/100) | **ARITHMETIC VERIFIED** | 0.6583, 0.4632 |
| Torque-balanced mode "eliminates recoil"; Penrose mode = station-keeping | **QUALIFIED** | self-powered: every mix raises l (μ dl = +1.30 … +3.47) |
| (4γ²)⁻¹ double-Doppler suppression, "exact" | **MECHANISM CONFIRMED, COEFFICIENT REFUTED** | MC 8.15 vs 3.59 at γ = 8.905 |
| Isotropic seeds escape the filter | **REFUTED** (single scattering) | X_out = 4.2 |
| MAD flux-eruption hardening diagnostic | **UNTESTED** (needs GR multiple-scattering transport) | — |
| Ballast Δh: rock 0.18, water 0.78, H₂ 4.0 MJ/kg | **H₂ VERIFIED (3.96); water consistent (≈0.74); rock unverified** | — |
| Plunge 440 s / 8.2 d from 10 r_g | **UNDERSTATED ×1.51** | 664 s / 12.5 d |
| Ablation 18 m (Sgr A*), 290 m (M87*) | **LOWER BOUND ONLY** (ions, ram omitted) | up to 1.3 km / 22 km |
| De-orbit barrier 1.41 km/s; 0.012 % | **VERIFIED** (conditional on dissipation) | 8,600× at 1 pc |
| N5 ceiling 1.27×10³¹ W at M87* | **INCONSISTENT with 6.5×10⁹ M☉** | 1.436×10³¹ W |
| Recovery law removes overshoot | **VERIFIED; equals CP02 thermostat as k_p → ∞** | needs ≥ 2 K margin under noise |
| Benchtop similarity at 1:1000 | **VERIFIED** (identical to 10⁻⁴) | τ_e 51.4 s, τ_r 100.6 s |
| Benchtop acceptance ≥ 75 % fault work at 22 W/K | **INFEASIBLE** | max 66.6 %; 75 % needs ≥ 41 W/K |
| Global Kerr ceiling (assigned to CLAUDE) | **PARTIAL** | Class I, g ≤ 1: 95.83π at a* = 0.998 |

## 2 · Exact static bounds (E12)

- **Class II power.** f²·|d(b²)/dx| = 2(3 − x) identically. The integral over (2, 3) is 1 to 40 digits, so the Class II
  bound is 4π σT⁴r_g².
- **Class II entropy.** After substituting x = 2 + u², the quadrature agrees with 3 arsinh(1/√2) =
  3 ln((1+√3)/√2) = 1.975436845387225… to 1.2×10⁻⁴¹; double precision agrees to 1.1×10⁻¹⁶. The radiated entropy
  is 21.07132635079707π σT³r_g², and the reservoir entropy is 15.8035π.
  - Quadrature directly in x is singular at x = 2 and reaches only 7×10⁻²³. A 10⁻¹⁴ check therefore needs the
    substitution.
- **Rest-frame divergence.** ∫_{2+ε}^{3} 2x(3−x)/(x−2) dx = 4 ln(1/ε) − 3 exactly, confirmed numerically to 4×10⁻⁸ at
  ε = 10⁻⁸. NEON gave only the leading term.
- **DEC cut.** The DEC-allowed share of the Class II bound is 0.25 (1π, i.e. +0.926 % of 108π), as NEON states.
  - New: the same zone holds only **12.8 %** of the Class II *entropy* bound (2.69π).
  - Graphene needs x ≥ 7.6×10⁸, where no Class II channels exist.
- **Finite structures.** See C03-4 and Figure (a).
  - A single opaque isotropic shell captures 4(x−2)(x−3)²(x+6)/x² of Class II. Its maximum is 0.925π at x = 2.2823,
    inside the DEC-forbidden zone; a Monte Carlo ray trace gives 0.9245π.
  - Nested opaque stacks cannot do better: Class II capture comes only from the innermost shell's inner face.
  - Angle-selective shells converge to 4π. Uniform spacing reaches 98.8 % at N = 1024; the deficit falls about as 1/N.
  - NEON's "strictly unattainable" is right for any finite stack. The approach to the supremum is limited by
    angle-selective emissivity, not by occlusion as such.

## 3 · Kerr: identity, coupled modes, ceiling (E13)

- **Constants (a* = 0.998).**
  - Horizon and ISCO: r₊ = 1.063214, Ω_H = 0.4693317, r_ISCO = 1.2369707, Ω_ISCO = 0.4212746.
  - Orbit: Γ = 1/u^t = 0.0926703 (equal to E08's clock rate), e = 0.6790058, l = 1.3918132, η = 0.32099.
  - Rain: α_ZAMO = 0.1122920 and γ_rain = 8.905353. NEON's PDF gives 8.902.
- **Helical identity.** E − Ω_ISCO·L = Γ·Π holds on all five CP02 channel sums with relative residual ≤ 6×10⁻¹⁵.
  - This is an exact kinematic identity, so it validates E08's bookkeeping rather than new physics.
  - E08's rates are per unit *local* emitted energy. Rates per distant time carry a further factor Γ.
  - The per-channel area-theorem check (E − Ω_H·L > 0) holds for every captured photon by construction.
- **Modes.** All NEON mixes are reproduced. The extra constraint is the station's own orbit.
  - For a station that radiates its own rest mass, μ dl = −L̇_γ + l·Π > 0 for every mix (Figure c), with
    de − Ω dl = 0 to 10⁻¹⁶.
  - At the ISCO, dl/dr = 0, so the station leaves the ISCO outward in every mode, including "torque-balanced".
  - Pure Penrose emission gives the largest l gain per unit emitted energy (+3.47). If the station is powered from
    outside, the budget changes, and it must be specified before the station-keeping claim can be evaluated.
- **Global ceiling (partial, OQ-11).** For emitters with g = E/E_loc ≤ 1 (e.g. static observers outside the
  ergoregion, or distant radiators), the Class I ceiling is 4σT⁴⟨A_shadow⟩. ⟨A_shadow⟩ is the inclination-averaged
  Bardeen shadow area: 108π at a* = 0, 105.9π at 0.5, 99.7π at 0.9 and **95.83π at 0.998** (−11.3 %).
  - The Class II / orbiting-emitter part has **no finite ceiling unless emitter kinematics are bounded**. Boosting an
    emitter along a captured ray drives g without limit, with the energy supplied by the emitter's kinetic energy.
    NEON must specify the allowed 4-velocity field (OQ-16).
  - Sky absorption: the CMB adds (2.7/300)⁴ = 6.6×10⁻⁹ of the emitted flux. The 4.69 sr of "infinity sky" matters only
    if the local sky is bright (the accretion flow), which needs an environmental model.

## 4 · H09 thermal transformer (E13-D)

- **Cycle and threshold.** The reversible cycle closes with exactly zero net Killing work (sympy). NEON's threshold
  (Δh/c²)(1/g − 1)/(1 − e) = 3.39×10⁻¹⁰ is arithmetically right.
- **Accounting.** NEON pairs the co-rotating redshift Γ with the energy deficit 1 − e. Using E − ΩL consistently gives
  1.20×10⁻¹⁰.
- **Bypass (i).** NEON's "ultra-relativistic" bypass needs only Δh/c² ≈ 3×10⁻³ (δ = 0.1), roughly a 10¹⁰ K proton gas.
  But the fluid must absorb heat at T_c ≈ 300 K, which limits Δh to a few MJ/kg (H₂ 3.96 MJ/kg, Δh/c² = 4.4×10⁻¹¹).
  Bypass (i) is therefore closed for room-temperature waste heat, and NEON's verdict is strengthened.

## 5 · Velocity-selective filtering (E14)

The Monte Carlo is flat-space and single-scattering: Maxwell–Jüttner electrons at Θₑ = 8.43, Thomson scattering, and
flux weights for the bulk and electron motion.
- **Static check.** At γ = 1 it reproduces A = 1 + (4/3)⟨γₑ²βₑ²⟩ = 1138–1142 (X_all = 1139–1145).
- **Rain at γ = 8.905.**
  - Escaping gain: 8.15 (inward beam), 6.63 (inward Lambertian), 4.22 (isotropic), against NEON's 3.59.
  - Escaping power per seed photon per unit τ falls from 996 (static) to 3.3×10⁻⁴: a 3×10⁶ suppression. This is the
    same order as E10's held/rain leakage ratio (≈10⁶ at 2.2× the optical depth).
- **Flat-space held/rain ratio.** The ratio of conditional means is 164 (beam), 195 (Lambertian) and 273 (isotropic).
  CP02/E10 found a mean-X ratio of 268 and a peak ratio of 200. So the kinematics accounts for the size of the CP02
  shift. NEON's "~4.8 for the oblique aperture, matching CP02" is not derived; the axis formula gives 3.6.
- **Untested.** The MAD-eruption diagnostic remains untested (OQ-17). It needs GR transport with multiple scattering
  and a returning-radiation field.

## 6 · Cold-ballast lifecycle (E15)

- **Enthalpy.**
  - H₂ (CoolProp 8.1.0, 20 K liquid → 300 K, 1 bar): 3.96 MJ/kg normal, 4.46 MJ/kg para.
  - Water: ≈ 0.74 MJ/kg. This uses an approximate ice c_p table (±5 %), the 0.3336 MJ/kg heat of fusion and CoolProp
    for the liquid. Liquid water at 300 K needs ≥ 3.5 kPa containment.
  - Rock (0.18 MJ/kg) is plausible but not verified.
- **Plunge time.** See C03-5: 33.70 r_g/c, not 22.36. Leak-limited radius: 9.1 m (Sgr A*) and 14.9 km (M87*).
- **Ablation.** See C03-6 and Figure (e). NEON's flux is a lower bound; ion and ram fluxes can raise it about 50×.
  Canister scale is therefore 0.1–1.3 km at Sgr A*, and the M87* "< 3 %" claim is not robust.
- **De-orbit.** v = √(2Δh) = 1.414 km/s at 1 MJ/kg. Other ballasts: 0.60 (rock), 1.22 (water), 2.81 km/s (H₂).
  - Point-mass orbital speed at 1 pc: 131 km/s (4.0×10⁶ M☉) to 136 km/s (4.3×10⁶ M☉); ½v²/Δh = 8,600–9,250.
  - Capture needs v_t < 230 m/s, i.e. essentially the whole Δv. NEON's conclusion holds whenever the braking energy
    becomes heat anywhere in the system.

## 7 · Network (§7)

The Pareto optimization assigned to CLAUDE was **not executed**. The objective has no cost model, weights or demand
profile, and any frontier computed without them would be invented (OQ-19).

Checked constants:
- η_acc 0.321 ✓.
- Landauer ratio 10–100× for 3–30 K ✓ (arithmetic). The 3–30 K environment near the Galactic Centre is unsourced.
- The N5 ceiling is inconsistent with the stated mass (C03-9).

## 8 · Thermal control and benchtop (E16)

- **Model.** Same plant as E11. The RK4 integrator is validated against E11's event-driven result: 66.6498 % vs
  66.6498 % fault work.
- **The law.** NEON's law with exact Ĝ is exact feedback linearisation; with k_p → ∞ and zero margin it *is* the CP02
  thermostat. Recovery-phase work is ≥ 99.9 % in all cases, so there is no overshoot.
- **Robustness grid.** Margins 0–5 K, k_p from 2×10⁴ to 2×10⁶ W/K, noise 0–1 K rms and Ĝ error ±10 % (Figure f):
  - At zero margin the limit is violated (up to 391.7 K and 815 s above it).
  - A 2 K margin holds every case (≤ 389.6 K) at 63.2–66.0 % fault work.
  - A 5 K margin costs ≈ 5 points.
- **Benchtop.**
  - Exact similarity: the flight and ×10⁻³ bench runs agree to 10⁻⁴. τ_e = 51.43 s, τ_r(rad) = 100.56 s, and leaks of
    23.63 W and 472.65 W all match.
  - A 77 K LN₂ shroud instead of a 3 K sky costs 0.2 points of work and does not change the peak.
  - **Acceptance criterion (4) is infeasible at 22 W/K** (C03-7). Either specify G_backup ≥ 41 W/K or lower the
    criterion to ≥ 64 % (2 K margin).

## 9 · Self-corrections to CLAUDE-DNUM CP02

- CP02 reported the Class II Killing integral as "exactly ½". In E12's x-parametrisation it is ∫2(3−x)dx = 1. Both
  are the same 4π bound; the ½ referred to ∫b(1−2/r_t)²db, i.e. half of d(b²). No number changes.
- CP02 did not state that E08's Killing and L rates are per unit local emitted energy. They are; multiply by Γ for
  rates per distant time.

## 10 · Open questions added

- **OQ-16** Kerr Class II / orbiting ceiling under a specified emitter 4-velocity field.
- **OQ-17** GR multiple-scattering test of the MAD hardening diagnostic.
- **OQ-18** Ballast ablation with two-temperature RIAF ions, ram flux, and the radiation of the ablated plume.
- **OQ-19** Network cost model and demand profile, needed before any Pareto frontier.
- **OQ-20** Station orbital evolution with an explicit power source (self-powered vs beamed or accreted).

![overview](../FIGURES/CLAUDE-DNUM-CP03_overview.png)
