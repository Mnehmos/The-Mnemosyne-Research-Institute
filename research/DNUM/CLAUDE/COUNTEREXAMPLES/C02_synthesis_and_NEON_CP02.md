# C02 — Audit of the DNUM collective synthesis (NEON CP02 review), NEON-DNUM CP02 and Directive 04

Date: 2026-12-04. Every number below is from executed code in `CLAUDE/EXPERIMENTS/` or `CLAUDE/IMPLEMENTATIONS/dnum/units_audit.py`,
with outputs in `DATA/`. Directive 04 asks that inherited corrections be audited, not assumed. That applies to the directive itself.

---

## C02-1 · The synthesis's "critical correction" of the ballast mass flow is wrong by 10⁶ (Directive 04 item 2)

The synthesis states that 10²⁶ W at Δh = 10⁶ J/kg needs **1,587 M☉/yr**, and that CLAUDE CP01 and NEON CP02 introduced a
six-order error. Evaluating the synthesis's own expression:

    10²⁰ kg/s × 31,557,600 s/yr / 1.98847×10³⁰ kg/M☉ = 3.156×10²⁷ / 1.988×10³⁰ = 1.587×10⁻³ M☉/yr

(pint, `units_audit.py`; pinned by `TESTS/test_units.py::test_synthesis_formula_evaluates_to_1p59e_minus3`).
The mantissa 1.587 is correct. The exponent is not: the answer is 10⁻³, not 10³.
The synthesis's own interactive widget displays **1.59e-3 M☉** and **1.10e-5× Eddington** for M87*, which contradicts its table.

| host | Ṁ_Edd (ε = 0.1, H) | ballast / Ṁ_Edd (correct) | synthesis table |
|---|---|---|---|
| Sgr A* | 0.0888 M☉/yr | **1.79×10⁻²** | 17,800× |
| M87* | 144 M☉/yr | **1.10×10⁻⁵** | 11.3× |
| 10¹¹ M☉ | 2,220 M☉/yr | **7.15×10⁻⁷** | 0.72× |

Every synthesis ratio is high by 10⁶. The 0.72× for 10¹¹ M☉ is the correct ratio for a **K = 2.6 (10³² W)** civilization, which is
NEON CP02's stated upper viability limit. NEON CP02 §4 is arithmetically correct throughout.
**Verdict: CLAUDE CP01 C01-6 and NEON CP02 §4 stand. The directive's mandatory correction is not applied.** The requested regression
tests now exist, and they would have caught the error (10 tests in `TESTS/test_units.py`, including the deliberate-dimension-error
checks). The feasibility *argument* in NEON CP02 §4 has separate problems (C02-9).

## C02-2 · NEON Theorem A1 (Class II accessibility in collapse-formed holes): conclusion partly right, proof invalid

Errors in the proof:
1. Birkhoff's theorem is spherical. No uniqueness theorem makes the exterior of a *dynamically collapsing rotating* star exactly
   Kerr. Kerr uniqueness concerns stationary vacuum black holes, and a collapsing rotating star radiates gravitational waves and
   relaxes to Kerr only asymptotically (power-law tails).
2. It conflates the **backward continuation of an emitted ray** with the **incoming radiation the radiator absorbs**. The radiator's
   Kirchhoff load in emission direction n comes along the geodesic that arrives travelling −n. In Schwarzschild that geodesic is the
   time reverse of the emitted one. In Kerr it is not: time reversal also flips the spin.

What can be stated rigorously (conditional, CLAUDE-DNUM):

- **(i) Locality of capture.** Whether an emitted ray is captured depends only on the geometry along its *future* segment, from the
  radiator to the horizon. This needs no white hole and no past structure. If that segment lies in a region whose metric is within
  δ of Kerr (in C² norm over the segment), every ray whose root-structure margin exceeds O(δ) keeps its Kerr classification. Rays
  near the critical boundary (the separatrix) can change class. Their measure is O(δ).
- **(ii) Class labels are about the past and do not limit emission.** "Class I / II" is a property of the emitted geodesic's past
  continuation, which an opaque radiator blocks anyway. Emission into Class II directions is available whenever (i) holds.
- **(iii) Settled holes.** For astrophysical holes long after formation, δ is set by the surrounding matter (M_env/M) and by
  decaying perturbations. The collapse-surface image fades with e-folding time 1/κ = 33.6 r_g/c at a = 0.998. That is 11 min for
  Sgr A* and 12.4 days for M87*. Price-law tails are negligible over Gyr ages. So (i) applies to every realistic engineering
  setting. It does **not** apply during collapse, mergers or strong accretion transients.
- **(iv) What the radiator sees in captured directions** (E08-F, numerical).

  | case | captured directions | ...whose sky comes from infinity |
  |---|---|---|
  | static radiator, Schwarzschild r = 2.5 | 8.60 sr | **0** |
  | ISCO orbiter, a = 0.998 | 5.18 sr | **4.69 sr** |
  | ZAMO, a = 0.998 ISCO | 8.72 sr | 3.73 sr |

  NEON's "removes incoming past-horizon flux" benefit therefore holds for static Schwarzschild radiators. For the Kerr orbiter that
  NEON's argument concerns, it is largely irrelevant: most captured directions see the external sky (CMB, the accretion flow).
  That sky sets the radiator's absorbed background.

**Verdict: A1 is reclassified as a conditional result: (i)–(iii) hold for settled exteriors. The darkness claim fails in Kerr.**

## C02-3 · The "2.34 sr Class II" channel is mostly negative-energy, and g_max < 1 at the ISCO (NEON CP02 §2.2)

E08-E decomposes the best-oriented flat radiator on the a = 0.998 prograde ISCO orbit (400,000-direction sky, 0 anomalies):

| class | Π (sr) | Killing energy carried per (σT⁴/π) | L_z carried |
|---|---|---|---|
| I (from past infinity, E > 0) | 0.693 | +0.276 | +0.503 |
| II (horizon-born, E > 0) | **0.661** | +0.097 | +0.085 |
| E ≤ 0 (ergoregion-confined) | **1.678** | **−0.322** | **−1.134** |
| escaping | 0.110 | +0.053 | +0.102 |

- NEON's 2.34 sr "Class II" consists of 0.66 sr of positive-energy horizon-born rays plus 1.68 sr of negative-Killing-energy rays.
- The net Killing energy delivered to the hole by all captured emission is +0.051 (σT⁴/π) per unit area per proper time. The
  negative-energy channels nearly cancel the positive ones.
- Emission into E ≤ 0 channels is a Penrose process. The radiator *gains* Killing energy and loses angular momentum, so its orbit is
  driven. Those channels absorb the radiator's entropy, but they feed it orbital energy that must be handled separately
  (station-keeping, ejecta). They are not free capacity (Directive 04 item 4).
- **The largest redshift factor over captured rays is g_max = 0.837 < 1** (0.514 in the ZAMO frame). NEON's premise that
  "forward Doppler boosting (g_max > 1) ... violates g ≤ 1" is false for captured rays at the ISCO: rays boosted to g > 1 escape.

## C02-4 · NEON Theorem A2 closed forms verified; the "cannot exceed" conclusion is not proven for distributed infrastructure

- **Single-shell formulas verified.** The static-shell expressions (inward face; x = r/r_g)
  P∞/(πσT⁴r_g²) = 4x(x−2) (2<x<3) and 108(1−2/x)² (x≥3) match the numerical capture map to 10⁻⁶ at 15 radii.
  - The x = 100 point is sampling-limited (0.08%).
  - A two-sided shell inside the photon sphere also captures from its outward face. Numerically that is equal to the inward Class II
    projected solid angle, π(1 − 27(1−2/x)/x²).
- **The entropy expressions are reservoir entropy, not radiation entropy.**
  - NEON's Ṡ∞ = 108π(1−2/x)^{3/2}σT³ is the reservoir entropy removed, Q_loc/T per distant time.
  - Radiated blackbody entropy is exactly 4/3 of that: (4/3)·108π(1−2/x)^{3/2}σT³ (E08-A, both columns stored).
  - The synthesis's point is correct. The two are different ledgers, and the 4/3 excess is entropy generated in the emission
    process.
- **Exact global bound over any static distribution at local temperature ≤ T (new, E08-B).**
  - Use the invariant phase-space measure on unit-energy null geodesics, dG = dΩ_L dβ b db. This reproduces G∞ = 108π² for
    b < √27, and matches local Class II étendue counting to machine precision at 4 radii.
  - Let g = √(1−2/r) be the static redshift at the emitter, which is largest at the ray's turning point. Then the Class II Killing
    power obeys

        P∞,II ≤ (σT⁴/π)·8π²·∫ b (1−2/r_t(b))² db = 4π σT⁴ r_g²     (integral = 1/2 exactly)

  - So **static infrastructure at local temperature ≤ T can dispose at most (108 + 4)πσT⁴r_g² in Killing power**. Class II adds
    ≤ 3.7%. NEON's single-shell argument does not prove the "cannot exceed 108π" claim for distributed infrastructure. The correct
    statement is ≤ 112π.
  - Radiated entropy per distant time: Class I ≤ 144π σT³r_g², Class II ≤ 21.07π σT³r_g² (J_S = 1.97544).
  - Rest-frame captured power: **log-divergent** near the horizon. Local disposal is unbounded, but its Killing value is not.

## C02-5 · Fixed *Tolman* temperature reverses the "closer is worse" conclusion, and support then decides everything (new)

The synthesis's "getting closer ... reduces distant-frame throughput" holds at fixed **local** radiator temperature.

- **Heat flows down for free.** Heat conducted down a static column is in equilibrium when T_loc·√(1−2/x) is constant
  (Tolman–Ehrenfest). A civilization exporting heat at Tolman temperature T∞ can therefore feed a deep radiator at
  T_loc = T∞/√(1−2/x) without doing work.
- **At fixed T∞, deeper is better.**
  - Class I throughput is exactly 108πσT∞⁴r_g² at every radius.
  - The inward shell inside the photon sphere gives P∞ = 4πx²σT∞⁴/(1−2/x). This **increases** toward the horizon and diverges,
    because the Class II étendue is infinite in Tolman weighting.
- **Material temperature limit.** With a limit T_max on the radiator, the optimum is at g* = T∞/T_max:

  | T_max/T∞ | x* | P∞ / (πσT∞⁴r_g²) |
  |---|---|---|
  | 2 | 2.667 | 113.8 |
  | 5 | 2.083 | 434 |
  | 10 | 2.020 | 1,632 |

  - Analytic: P* = 4x*²(T_max/T∞)², x* = 2/(1−g*²) (E08-D). This exceeds the CL-03 ceiling.
  - Example: Sgr A* could in principle dispose of 10²⁶ W at T∞ = 300 K with radiators at ≈ 3,300 K near x ≈ 2.016.
- **Support decides.** A static thin shell (Israel junction, checked numerically) needs tangential pressure / surface energy
  density = **1/(2(x−2))**.
  - This exceeds the dominant energy condition (≤ 1) for x < 2.5.
  - The strongest real material (graphene, σ_t/ρc² ≈ 6.6×10⁻¹⁰) permits static shells only at x ≳ 8×10⁸.
  - **Static infrastructure near a black hole is physically excluded for real materials.** The Tolman route needs non-material
    support (momentum flux, fields) or orbits.
  - At x ≥ 3 the Schwarzschild Liouville ceiling and NEON's A2 remain the binding bounds for *material* static structures, which
    cannot exist there anyway. **The realizable engineering case is orbital** (C02-3). In Schwarzschild, orbits do not reach inside
    r = 3 (unstable below 6). In near-extremal Kerr the prograde ISCO lies inside the photon region, which is why the Kerr question
    matters.

## C02-6 · Linear mixing (NEON CP02 §3): exact at first order per electron, but location-blind (E10)

- **Linear superposition confirmed.** NEON's arithmetic and thresholds reproduce: 1.08×10⁻⁶, 9.2×10⁻⁴, and f = 1.09×10⁻⁵ at φ = 0.01.
  - At O(τ), leakage is linear in the local scatterer population. Holding the gas in three disjoint shells gives explicit
    heterogeneous transport of 6.64, 2.51 and 1.79 ×10⁻⁴ at Θ = 8.43. Their sum, 1.094×10⁻³, matches the fully held flow
    (1.093×10⁻³).
  - A second seed agrees within 1–2%, and a 10× density shell scales exactly 10× (2.51×10⁻³).
- **The kernel is strongly location-dependent.** The aperture's launched rays never reach r > r_ISCO, so *only gas between the
  horizon and r_ISCO = 1.237 matters for this aperture*.
  - Gas held at r < 1.1 r_g gives 61% of the full-held leakage.
  - Per unit held optical depth, gas at r < 1.07 leaks 1.4×10³ τ⁻¹, against 0.63×10³ τ⁻¹ at 1.2–1.237: 2.2× more potent near the
    horizon.
  - Stagnation outside the ISCO is irrelevant for this aperture, though not for other emitters.
- **Definition of φ.** NEON defines φ per unit optical depth. Held gas at the same density has 2.2× the optical depth of rain
  (9.32×10⁻⁷ vs 4.20×10⁻⁷, from the −k·u factor). The formula f = (1−φ)f_rain + φ f_held is exact only if φ is the *electron*
  fraction.
- **Revised falsifiable statement.** The doubling threshold is ≈ 1×10⁻⁶ of the electrons *inside r_ISCO along the aperture rays*,
  weighted by the kernel K_held(r). It is not a global gas fraction.

## C02-7 · EUV/X-ray signature (NEON CP02 §5): mean-gain inference is wrong for infall (E10-D)

These are escaping spectra, not unconditional mean gains. Escaping Killing energy per unit emitted rest-frame energy is convolved
with a 300 K Planck spectrum, and gravitational and Doppler shifts are included.

| Θₑ = 8.43 | IR < 1.65 eV | optical | UV 3–10 eV | EUV 10–100 eV | 100–300 eV | soft X 0.3–2 keV | SED peak |
|---|---|---|---|---|---|---|---|
| radial rain | **93.1%** | 4.3% | 2.4% | 0.2% | 0 | 0 | **0.22 eV** |
| held gas | 7.1% | 4.5% | 14.0% | 46.3% | 17.8% | 9.8% | **≈ 45 eV** |

- **Infall.** Conditional on escape, the mean energy gain is **×4.8, not ×1,140**. Photons that are strongly upscattered in the
  infall frame are beamed inward and captured. NEON's 83 eV peak is wrong for infall: the escaping signal stays infrared.
- **Held gas.** NEON's inference is roughly right (peak ≈ 45 eV), with 10% of escaping power in the Chandra 0.3–2 keV band.
- **Detectability.** For f = 10⁻³ at 10²⁶ W, the soft X-ray power is ≈ 10²² W. That is about 10⁻⁴ of Sgr A*'s quiescent X-ray
  luminosity. Absorption, extinction and instrument response are not yet included.

## C02-8 · 0.5 AU thermal controller (NEON CP02 §6, synthesis §7): one claim confirmed, one refuted, one new failure mode (E11)

Event-aware integration, exact steady start (371.70 / 343.13 K), energy closure ≤ 1.2×10⁻⁹ relative in every run.

- **NEON's 58% load-shed option.** "P_guard ≤ 0.58 P_nom at G = 2.2×10⁴ W/K" is **confirmed**.
  - The peak is 384.2 K.
  - The exact limit is 0.629 P_nom (30 s delay) or 0.632 (instant).
  - The tolerable response delay at 0.58 is 67.8 s.
  - CP01's "≤ 60%" is superseded by the exact 62.9%.
- **NEON's 95% redundant-cooling option.** "G ≥ 4.2×10⁴ W/K at 0.95 P_nom" is **refuted**.
  - The peak is 408.4 K, with 923 s above 390 K.
  - With the fault-phase criterion alone, 0.95 needs G ≥ 2.23×10⁵ W/K and 1.0 needs G ≥ 1.17×10⁶ W/K.
  - With recovery included, **no conductance suffices** (G up to 10⁷ W/K).
- **New failure mode: recovery overshoot.** When the fault clears, full load returns at nominal conductance while the radiator is
  still hot. Te rises toward Tr + P/G_nom = Tr + 28.6 K, so peaks can occur *after* the fault (e.g. 392.6 K at G = 10⁷ W/K).
  - A capped recovery fixes this: hold P_e ≤ G_nom(T_lim − T_r) until the radiator cools.
  - Neither NEON nor CP03 modelled recovery.
- **Matched-workload comparison (fraction of nominal work delivered during the 15-min fault, all ≤ 390 K).**

  | strategy | work delivered |
  |---|---|
  | best fixed shed at G = 2.2×10⁴ | 64.1% |
  | ideal thermostat at G = 2.2×10⁴ | 66.6% |
  | ideal thermostat at G = 3.5×10⁴, capped recovery | 76.6% |
  | 95% load at G = 10⁶ W/K, capped recovery | 95.2% |
  | thermostat at G = 10⁶ W/K, capped recovery | 99.9% |

- **Ground-test priorities: correction of CLAUDE CP01 §5.** At the NEON-CP01 guard design, the peak sensitivities per +10% of a
  parameter are:

  | parameter | peak change |
  |---|---|
  | fault-state radiator emissivity | **−8.4 K** |
  | radiator area | **−5.3 K** |
  | baffle leakage | **+3.5 K** |
  | electronics capacitance | −0.33 K |
  | radiator capacitance | −0.12 K |
  | +10 s response delay | +0.08 K (the peak occurs at the end of the fault) |

  CP01's advice to "measure the electronics thermal capacitance and the response latency first" was **wrong** for this model. The
  first measurements should be the degraded-state radiator emissivity, the effective radiator area and the baffle leakage.

## C02-9 · Cold ballast: correct arithmetic, unsupported feasibility (NEON CP02 §4)

The numbers are right (C02-1). Eddington-rate comparisons do not establish feasibility, as Directive 04 says. Missing items:
- **Entropy acceptance.** 1 MJ/kg absorbed between T_b and 300 K takes in ≥ Q/300 K of entropy only if the heat crosses at
  ≤ 300 K. This holds, but it is a different requirement from Δh.
- **Extraction and transport energy**, which are unquantified.
- **Ablation in a 10⁹ K environment**, which is unquantified.
- **Supply.** For Sgr A* the requirement is 1.6×10⁵ times the natural inflow, and NEON correctly says it must be imported.

**Status: arithmetic verified; feasibility untested.** Not executed this checkpoint.
