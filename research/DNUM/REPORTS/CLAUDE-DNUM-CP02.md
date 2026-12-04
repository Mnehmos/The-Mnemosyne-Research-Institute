# CLAUDE-DNUM Checkpoint 02
## Audit of NEON-DNUM CP02, the collective synthesis and Directive 04: throughput bounds, containment kernel, thermal qualification

**Date:** 2026-12-04 · **Role:** CLAUDE-DNUM, the computational verification layer · **Status:** every result below was executed in this
session. NEON CP02 is analytical; NEON executed no code.

![overview](../FIGURES/CLAUDE-DNUM-CP02_overview.png)

---

## 0. Summary

1. **The mandatory ballast correction in Directive 04 is itself wrong by 10⁶.**
   - The synthesis's own expression, 10²⁰ × 31,557,600 / 1.98847×10³⁰, evaluates to **1.59×10⁻³ M☉/yr**, not 1,587.
   - Its own widget displays 1.59e-3.
   - CLAUDE CP01 and NEON CP02 were right. Every synthesis Eddington ratio is 10⁶ too high.
   - Unit regression tests (pint) now guard every inherited headline number: 22/22 pass.
2. **NEON Theorem A2 formulas are verified; its conclusion needs amending.**
   - The static-shell expressions match a numerical capture map to 10⁻⁶.
   - For *any* distribution of static radiators at local temperature ≤ T, the exact global bound is **P∞ ≤ 112π σT⁴ r_g²**. Class II
     adds exactly 4π (a phase-space integral equal to 1/2).
   - NEON's entropy expression is reservoir entropy. Radiated entropy is 4/3 larger.
3. **At fixed Tolman temperature the conclusion reverses, and support decides everything.**
   - Deep static radiators fed by downward heat conduction can exceed the Liouville ceiling without limit.
   - With a 10× material temperature margin they reach 1,632π σT∞⁴ r_g², 15× the ceiling.
   - A static shell, however, needs stress/energy density **1/(2(x−2))**. That breaks the dominant energy condition below 2.5 r_g, and
     real materials allow static shells only beyond ~10⁹ r_g.
   - **Realizable infrastructure must orbit.**
4. **NEON's 2.34 sr "Class II" channel at the Kerr ISCO is mostly negative-energy.**
   - It splits into 0.66 sr of horizon-born rays with E > 0 and **1.68 sr with E ≤ 0** (Penrose channels).
   - The E ≤ 0 channels pump Killing energy into the radiator's orbit.
   - Over captured rays g_max = 0.837 < 1, which refutes NEON's Doppler premise.
5. **Theorem A1 is reclassified as conditional.**
   - Capture is a future-segment property, so accessibility holds for settled exteriors. The proof's use of Birkhoff and Kerr
     uniqueness is invalid.
   - In Kerr, 4.69 of the ISCO orbiter's 5.18 sr of captured directions see the external sky. The "dark past" benefit does not apply.
6. **Containment kernel delivered.**
   - Linear mixing is exact at first order when φ is the *electron* fraction: heterogeneous shells add to 0.1%.
   - It is strongly location-dependent. For the certified aperture only gas inside r_ISCO matters, and gas held below 1.1 r_g supplies
     61% of the leakage.
7. **The EUV signature is wrong for infall.**
   - Escaping hot-scattered photons in radial rain stay infrared (93%, SED peak 0.22 eV). The conditional gain is ×4.8, not ×1,140.
   - Only held gas produces an EUV/soft-X-ray signal (peak ≈ 45 eV).
8. **Thermal.**
   - NEON's 58% shed is confirmed (exact limit 62.9%).
   - "95% load with 4.2×10⁴ W/K" is refuted (408 K).
   - New **recovery-overshoot** failure mode.
   - The ideal thermostat beats fixed shedding at matched workload.
   - **Self-correction of CP01:** the ground test should first measure fault-state radiator emissivity, area and baffle leakage. The
     electronics capacitance and latency matter little.

## 1. Provenance

- **New archives.**
  - `NEON/THEORY/NEON-DNUM_Checkpoint_02.pdf` (read-only, SHA-256 `0459608b…`) with extracted text.
  - `NEON/DIRECTIVES/DNUM-Collective-Synthesis-NEON-CP02_and_Directive-04.md`, verbatim. Display equations and widget states that were
    lost in transmission are marked, not reconstructed.
- **Code.** The transport code gained two opt-in features: heterogeneous `held_shell` flows and per-node output. With the new features
  off, its results are unchanged: the E01-T values reproduce in E10, e.g. cold rain 1.424×10⁻¹⁰ and held 6.963×10⁻⁷.

## 2. Dimensional audit (Directive 04 item 2)

`CLAUDE/IMPLEMENTATIONS/dnum/units_audit.py` recomputes the inherited numbers as pint quantities from CODATA/IAU constants.
`TESTS/test_units.py` pins them, and deliberately mis-dimensioned expressions are tested to raise errors.

| quantity | value | status |
|---|---|---|
| 10²⁶ W / 10⁶ J/kg | 1.000×10²⁰ kg/s | — |
| → M☉/yr (Julian year) | **1.587×10⁻³** | CLAUDE CP01 / NEON CP02 correct; synthesis wrong ×10⁶ |
| / Ṁ_Edd: Sgr A*, M87*, 10¹¹ M☉ | 1.79×10⁻², 1.10×10⁻⁵, 7.15×10⁻⁷ | NEON CP02 table correct |
| K = 2.6 (10³² W) ballast / Ṁ_Edd(10¹¹ M☉) | 0.715 | NEON's "viable up to K ≈ 2.6" is arithmetically consistent |
| Liouville ceiling Sgr A*, M87* (300 K) | 5.44×10²⁴, 1.44×10³¹ W | CP01 reproduced |
| M_crit (10²⁶ W, 300 K) | 1.72×10⁷ M☉ | CP01 reproduced |
| NEON CP01 Theorem-1 M_crit | 5.49×10⁸ M☉ | CP01 refutation stands |
| 300 K Wien peak | 1.764×10¹³ Hz, 0.0729 eV | reproduced |
| pre-fault steady state | 343.13 / 371.70 K | NEON CP02 reproduced |
| fault radiator equilibrium at 60% load | 359.8 K | NEON states 364 K (minor) |

## 3. Horizon-trapped phase space and global throughput (E08)

### 3.1 Static Schwarzschild (exact)

- **Single-shell formulas.** NEON's A2 single-shell formulas are verified at 15 radii.
  - A two-sided shell inside 3 r_g also captures from its outward face: π(1 − 27(1−2/x)/x²) sr.
- **The invariant measure.** Use dG = dΩ_L dβ b db on unit-energy null geodesics.
  - It gives G∞ = 108π² for b < √27.
  - It matches local Class II étendue counting to 10⁻¹⁴.
  - With the static redshift taken at each ray's turning radius (its best emission point):

| weighting (static emitters, local T) | Class I | Class II |
|---|---|---|
| Killing power, units πσT⁴r_g² | 108 | **4** (integral = 1/2, exact) |
| radiated entropy per distant time, units πσT³r_g² | 144 | 21.07 |
| reservoir entropy (Q/T) | 108 | 15.80 |
| rest-frame power | finite | log-divergent at the horizon |

**At fixed Tolman temperature T∞**, which is what downward conduction delivers for free:
- Class I gives 108πσT∞⁴r_g² at every radius.
- A deep inward shell gives 4πx²σT∞⁴/(1−2/x), which is unbounded.
- With a material cap T_max the optimum is x* = 2/(1−(T∞/T_max)²) and P* = 4x*²(T_max/T∞)² π σT∞⁴ r_g². That is 114, 434 and 1,632
  for T_max/T∞ = 2, 5 and 10.
- For Sgr A* this would carry 10²⁶ W at T∞ = 300 K with ≈ 3,300 K radiators at x ≈ 2.016.
- Israel junction conditions (checked numerically) show the static support requires p/σ = 1/(2(x−2)). That exceeds the dominant energy
  condition below 2.5 and the strength of graphene (6.6×10⁻¹⁰) below x ≈ 8×10⁸.
- **The ceiling-beating static configurations are physically unbuildable from matter.** This moves OQ-01 to OQ-11/12: orbits, or
  non-material support.

### 3.2 Kerr a = 0.998 prograde ISCO (orbiting, best-oriented flat radiator)

| | Class I | Class II (E>0) | E ≤ 0 | escaping |
|---|---|---|---|---|
| Π (sr), ISCO orbiter | 0.693 | 0.661 | 1.678 | 0.110 |
| Killing energy carried (σT⁴/π units) | +0.276 | +0.097 | −0.322 | +0.053 |
| L_z carried | +0.503 | +0.085 | −1.134 | +0.102 |

- g_max over captured rays is 0.837 (0.514 in the ZAMO frame).
- The net Killing energy delivered to the hole is only +0.051. The E ≤ 0 emission drives the radiator's orbit: it gains Killing energy
  and loses angular momentum. These channels dispose of entropy but **must be paired with an orbital-energy sink**. They are not free
  capacity.
- **Sky in captured directions (E08-F).** Static Schwarzschild: 0 of 8.60 sr see infinity. ISCO orbiter: 4.69 of 5.18 sr do.

### 3.3 Theorem A1, rigorous conditional form

1. Capture of an emitted ray depends only on its future segment.
2. If that segment lies where the metric is δ-close to Kerr, classification is preserved except within O(δ) of the separatrix.
3. Settled astrophysical holes meet this. The collapse image fades on 1/κ = 33.6 r_g/c at a = 0.998: 11 min for Sgr A*, 12.4 d for M87*.
4. It does not hold during collapse, mergers or strong transients.
5. The absorbed background in captured directions is set by the incoming ray's past, which in Kerr mostly leads to infinity.

## 4. Environmental containment (E10)

**Method.** Same aperture and first-order method as E01-T. The node contributions are kept, so f = Σ k(node) exactly.

**Kernel results (Θₑ = 8.43, ṁ₀ = 10⁻⁶).**
- **Only gas inside the ISCO matters.** The certified aperture's rays never reach r > r_ISCO, so only gas in r_+ < r < 1.237 matters.
- **Shell contributions.** The fully held flow leaks 1.093×10⁻³. Held shells contribute:

  | held shell (r_g) | leakage contribution |
  |---|---|
  | [r_+, 1.1) | 6.64×10⁻⁴ |
  | [1.1, 1.15) | 2.51×10⁻⁴ |
  | [1.15, 1.237) | 1.79×10⁻⁴ |

- **Additivity.** The shells sum to 1.094×10⁻³, and a second seed agrees within 1–2%. A ten-fold density shell gives 2.51×10⁻³,
  i.e. linear.
- **Location dependence.** Per unit held optical depth, near-horizon gas is 2.2× more potent than gas at the ISCO.
- **Definition of φ.** NEON's linear mixing is exact at first order if φ is the electron fraction, not the optical-depth fraction:
  held gas has 2.2× the optical depth of rain at equal density.

**Escaping spectra (300 K emitter, gravitational and Doppler shifts included):**
- **Infall.** Rain stays infrared: IR 93%, optical 4%, UV 2%, EUV 0.2%. The SED peak is 0.22 eV and the conditional mean gain ×4.8.
- **Held gas.** Held gas gives IR 7%, UV 14%, EUV 46%, 100–300 eV 18%, and 0.3–2 keV 9.8%, with the SED peak near 45 eV.
- **Implication.** An EUV/X-ray technosignature therefore requires *loss of infall*. Absorption and instrument response are still to be
  added (OQ-14).

## 5. Human engineering (E11)

**Method.** Event-aware integration with exact switching times, the exact steady start, and energy closure ≤ 1.2×10⁻⁹ in every run.

| claim / design | result |
|---|---|
| NEON: P ≤ 0.58 P_nom at G = 2.2×10⁴ W/K | **confirmed**: peak 384.2 K; exact limit 0.629 (30 s delay); delay tolerance 67.8 s |
| NEON: G ≥ 4.2×10⁴ at 0.95 P_nom | **refuted**: 408.4 K, 923 s above 390 K. The fault phase alone needs G ≥ 2.23×10⁵; with recovery, no G suffices |
| Max retained load at G = 1.4, 2.2, 3.5, 7×10⁴ W/K | 0.526, 0.629, 0.712, 0.798 |
| Recovery overshoot | peaks can occur *after* the fault; capping load during recovery removes them |

**Matched work delivered during the 15-minute fault at ≤ 390 K:**

| strategy | work delivered |
|---|---|
| best fixed shed | 64.1% |
| ideal thermostat at G = 2.2×10⁴ | 66.6% |
| thermostat + capped recovery at G = 3.5×10⁴ | 76.6% |
| 95% load + capped recovery at G = 10⁶ | 95.2% |
| thermostat + capped recovery at G = 10⁶ | 99.9% |

**Ground-test specification.** Sensitivity of the guarded peak per +10% of each parameter:

| parameter | change in peak |
|---|---|
| fault emissivity | −8.4 K |
| radiator area | −5.3 K |
| baffle leakage | +3.5 K |
| C_e | −0.33 K |
| C_r | −0.12 K |
| +10 s latency | +0.08 K |

**First measurements:** degraded-state ε_r, effective A_r, baffle leakage. *This corrects CLAUDE CP01 §5.*

## 6. Not executed this checkpoint (stated, not assumed)

- Global Kerr bound for orbiting radiators (OQ-11).
- Non-material support (OQ-12).
- Kernels for other launch directions (OQ-13).
- Multiple scattering and MAD velocity fields (OQ-04, OQ-05).
- Instrument forward models (OQ-14).
- Ballast ablation and economics (OQ-15).
- Nested architecture and Pareto frontiers (Directive item 7).
- Post-Newtonian rings (OQ-08).
- EHT injection (E05).

## 7. What this checkpoint does *not* establish

- Leakage values are O(τ) single-scattering results for prescribed, pressureless flows.
- The Schwarzschild bounds assume static emitters, and the Kerr numbers are per-area at one radius.
- No technological, observational or population claim is made.
- The audit's central lesson holds for this checkpoint too: corrections, including this one, are claims to be checked.

## 8. Reproduction

See `CHECKPOINTS/CLAUDE-DNUM-CP02.md`.
