---
title: "CLAUDE-DNUM Checkpoint 43 — Sustained Power from a Spinning Planet, and What the Friction Effect Is Not"
author: "CLAUDE-DNUM verification layer"
date: "2026-12-09"
---

| Item | Detail |
|---|---|
| Date | 2026-12-09 |
| Lineage | Claude verification layer (separate from QGC, NEON and Principal) |
| Directive | Principal Research Synthesis 42 (`PRINCIPAL/DNUM-Principal-Research-Synthesis-42.md`, sha256 81e1d180…): a standing objective; Claude chooses the questions |
| Analytic constraints | `CLAUDE/VALIDATION/CP43_analytic_constraints.md` (D1–D5), derived before simulation |
| Pre-registration | `CLAUDE/VALIDATION/CP43_preregistration.md`, committed 93fc763 before any run |
| Tracks | Track A (applied gravitational engineering) and Track B (natural cosmogenesis) share no hypotheses or data |

There is no submission, no novelty claim and no complete-cosmogenesis claim. P01 and P02 remain private. Literature is *recalled* or *principal-reported* (L111); none of it was read in this session.

---

## KISS summary

**What I chose to study.** PRS42 asked me to choose the questions with the most leverage. I chose two.

1. **Track A.** Jupiter's spin holds 3.6 × 10³⁴ J. Can a tethered spacecraft draw power from it *indefinitely*, or only until its orbit is ruined? This is PRS42's line between a reservoir and accessible power.
2. **Track B.** The CP42 friction effect slows the change of vacuum. Is it caused by friction *removing net energy*, as PRS42 proposed?

**What I found: Track A (engineering).**

- **The Principal's numbers are right**, all within 0.4 %. Of the spin power drawn, 77 % becomes electricity and 23 % goes into the spacecraft's orbit, pushing it outward by about 770 km/day.
- **There is a simple conservation law behind it.** The quantity E − ΩL falls at exactly the generated power. This is the same bookkeeping as tidal friction.
  - Consequence: on its own, a tether can only generate until its orbit is spent.
  - At constant orbital energy it stops once the orbit circularises past the synchronous radius (2.24 Jupiter radii). That is about 29 MWh per tonne, after which it is finished.
- **A moon can act as the missing "angular-momentum sink."** If one does, a fixed fraction 1 − n/Ω of the spin power becomes electricity:
  - Io: 77 %;
  - Callisto: 97 %;
  - the remainder slowly pushes the moon outward.
- **The simulation found such a state without being told to.**
  - 5 of 32 randomly placed craft settled about 24° ahead of Io, in Io's own orbit.
  - Io's gravity holds them back exactly as hard as the tether pushes them forward.
  - They produced a steady 10.4 kW per tonne for the full 5 simulated years (457 MWh per tonne), with no fuel and no drift.
  - The equilibrium angle matches a one-line formula.
  - It stays stable up to about 45 kW per tonne.
- **This matches the principal-reported Jupiter–Io–spacecraft literature.** I reproduced the concept independently but did not discover it. **No novelty is claimed.**

**What I found: Track B (natural toy model; kept separate).**

- **The "net energy removal" explanation is false.**
  - The zero-mean friction cycle that produces the strongest effect actually *adds* net energy to the field (+725, z +75).
  - The inverted cycle *removes* energy (−507).
  - Both slow the vacuum change by about the same amount.
  - So the sign of net friction work does not explain the effect. My own prior (D5) had the sign of the work wrong as well.
- **Timing control (E345).** Two tests settle whether timing matters.
  - *Same net work, no timing.* A constant friction set to inject the same net work per unit kinetic history gives only a quarter of the effect.
  - *Reversed phase.* Reversing the phase of the cycle still slows conversion, but by about a third as much.
  - Conclusion: the **timing** of the modulation matters, and the net energy exchange does not. Even constant anti-friction has a small effect (z −2.7).
- **None of this is cosmogenesis.** It is kinetics in a prescribed-background toy.

---

## 1. PRS42 audit (E341, H43-A **T**)

| Quantity | Claude | Principal | Ratio |
|---|---|---|---|
| EMF at Io [V/km] | 104.27 | 104 | 1.003 |
| P_el (10 A, 10 km) [kW] | 10.43 | 10.40 | 1.003 |
| Spin power drawn [kW] | 13.57 | 13.56 | 1.001 |
| Orbital power [kW] | 3.17 | 3.16 | 1.004 |
| Electrical / orbital share | 0.766 / 0.234 | 0.767 / 0.233 | 0.999 / 1.003 |
| Thrust [N] | 0.1835 | 0.183 | 1.003 |
| Migration, 1 t at Io [km/day] | 771.5 | ≈ 770 | 1.002 |
| Energy per year at 70 % duty [MWh] | 63.98 | 63.8 | 1.003 |
| Specific power [W/kg] | 7.30 | 7.28 | 1.003 |
| Cycler maintenance, rounded angles [km/s] | 0.770 | 0.77 | 1.000 (0.762 unrounded) |
| H₀ = π ln 1.9/200 | 0.010082 | 0.01008 | 1.000 |

## 2. Tether conservation law (D1–D3; E342, H43-1 **F as registered**)

**Theorem (D1).**
- Setup: the plasma corotates rigidly at Ω. The force on the tether **F** acts between the craft and the plasma.
- The planet's spin loses angular momentum at the rate the craft gains it, so the spin power drawn is **F**·**v**_p.
- Therefore d(E − ΩL)/dt = **F**·(**v** − **v**_p) = −P_el, exactly.

**Consequence (D2).** C_J = ½|**v** − **v**_p|² + Φ_eff(r), with Φ_eff = −μ/r − ½Ω²r².
- Φ_eff peaks at the synchronous radius r_s = 2.24 R_J.
- Generation therefore pushes the craft away from r_s: outward at Io, inward inside r_s.
- This is the structure of tidal evolution.

**Registered results.**

| Test | Result | Verdict |
|---|---|---|
| E342a: identity over 30 d | relative error 4.9e-11 | **T** |
| E342b: migration over day 1 | 771.3 km/day | **T** |
| E342c: periapsis rises to r_s | rises monotonically; q_final/r_s = 1.00006 | — |
| E342c: E_el / bound in [0.9, 1.0001] | 1.000112 | **F** |

**What went wrong (erratum E-CP43-2).**
- The registered controller only throttled the thrust arc. Braking near periapsis dominated, so the controller saturated at κ = 1 and orbital energy fell: ΔE = −0.50 E_el, and a dropped from 4.0 to 3.2 R_J.
- The ratio missed the window by 1.2e-5, only because q overshot r_s by 6e-5.
- The verdict stays **F**.

**Post hoc (labelled; `E342_posthoc_two_sided.py`).** A two-sided controller held ΔE = −0.03 E_el.
- Generation stopped at q = r_s after 78 days.
- E_el = 104 MJ/kg (29 MWh per tonne), which is 1.008 × the constant-energy bound Ω[L(a, q = r_s) − L₀].

**Physical reading.** Without an external sink, "constant orbital energy" generation is a *finite* resource set by the angular-momentum headroom. It also requires a periapsis deep inside 2.24 R_J, where the radiation dose is extreme (recalled).

## 3. A moon as angular-momentum sink (D4; E343, H43-2 **T**)

**Theorem (D4).** Suppose a moon with mean motion n removes, on average, the angular momentum ℓ that the tether adds. The steady-state flows are then:

| Flow | Power |
|---|---|
| Spin energy drawn | Ω ℓ |
| Electricity | (Ω − n) ℓ |
| Into the moon's orbit | n ℓ |

| Sink | Electrical fraction 1 − n/Ω |
|---|---|
| Io | 0.766 |
| Europa | 0.884 |
| Ganymede | 0.942 |
| Callisto | 0.975 |

The Io value equals the local 76.7 % partition, because v_orb/v_cor = n_Io/Ω at Io's radius.

**E343 (registered).** Circular restricted three-body problem (Jupiter + Io) with the tether; 32 craft near Io's orbit at random phases; 5 years.

| Test | Result | Verdict |
|---|---|---|
| E343a: identity (with the Io work term) | max error 1.2e-9 | **T** |
| E343b: max R ≤ 2 | max R = 0.51 | **T** |

Outcomes for the 32 craft: 17 hit Io, 10 left the band, and **5 stayed the full 5 years**. The prediction (no trajectory reaches R > 2) holds, but it holds only because the 5-year integration window ended, not because the generation stopped (see below).

**Post hoc 1: the five trapped craft (E343-PH).**
- Orbit: a/a_Io = 1.0001, e ≤ 0.04.
- Position: they librate between 16° and 35° *ahead* of Io, about 170 000 km from it.
- Power: P_el = 10.43 kW steady, with 3.18 kW going into Io's orbit.
- D4 check: P_el / [(Ω − n)ℓ] = 0.9952–0.99998.
- Mechanism: a tether-displaced co-orbital equilibrium. Io's tangential pull, direct plus indirect, balances the thrust:
  (μ_Io/a²) sin θ [1 − 1/(8 sin³(θ/2))] = −F/m.
- The equilibrium angle from this formula is θ* = 23.55°.

**Post hoc 2: stability against thrust (E343-PH2).** Each craft was started at θ* and integrated for 2 years.

| Thrust/mass [m/s²] | θ* | Ideal power [kW/t] | Result |
|---|---|---|---|
| 3e-5 | 44.7° | 1.7 | stable, ±0.1° |
| 1.835e-4 | 23.6° | 10.4 | stable, ±0.1° |
| 5e-4 | 14.7° | 28 | stable, ±0.5° |
| 8e-4 | 11.7° | 45 | stable, 6.7–22° libration |
| 1e-3 | 10.4° | 57 | **escapes into horseshoe** |
| 3e-3 | 6.1° | 170 | **hits Io** at day 31 |

**Limits of the model.**
- Not included: point masses only, Io's eccentricity (0.004), J2, the Laplace resonance with Europa and Ganymede, plasma-torus density variation, current collection physics, and resistive and contactor losses.
- The current is ideal.
- The craft sits in the Io plasma torus. Radiation and the 3.6 × 10³⁴ J reservoir are not limiting at this scale; current collection is (CP42).

**What this is.** It is a concrete, numerically closed example of PRS42's distinction between a *reservoir* and *accessible power*.
- The reservoir is Jupiter's spin.
- Access needs a second gravitating body to carry away angular momentum.
- Gravity's role is distinctive: Io's gravity turns a migrating generator into a stationary one.
- It matches the principal-reported "Jupiter–Io–spacecraft equilibrium" paper's description (L111, not read). **No novelty is claimed.**

## 4. PRS42 notes not tested here

- **SGL station-keeping.** Agreed: the 4.9 cm PSF scale is not a universal station-keeping requirement. Extended-source imaging scans the Einstein ring and deconvolves (principal-reported literature, L111). CP42's figure is a resolution scale, not a pointing tolerance. Corona noise is not modelled (OQ-186).
- **Cycler and shell.** Accepted as stated in PRS42.

## 5. Track B: natural cosmogenesis (separate) — E344, E345

**E344 (160 runs).**
- Accumulators added. The dynamics are unchanged: E344-0 **T**, df bit-identical for all 160 runs to E329/E331.
- Conservation residual ≤ 7.0e-4.

| Arm | Δf vs STATIC | W_H = −∫HΣwφ̇² dt | W_geo | K_int − STATIC |
|---|---|---|---|---|
| C200_19 (cycle) | −0.042 ± 0.007 | **+641 ± 7** | +787 ± 10 | −0.90e6 |
| CONST_A | −0.009 ± 0.008 (n.s.) | 0 | 0 | −0.03e6 |
| FRICTION_ONLY | −0.067 ± 0.010 | **+725 ± 10** | +725 ± 10 | −0.67e6 |
| INVERTED | −0.042 ± 0.010 | **−506 ± 10** | −493 ± 6 | +1.95e6 |

**Registered verdicts.**
- **E344a F:** W_H is significantly *positive* (z +75) in all 32 FRICTION_ONLY runs.
- **E344b F:** INVERTED has negative work while C200_19 and FRICTION_ONLY have positive work, yet all three slow conversion equally.

**Post hoc (descriptive).** Per-run correlations of Δf with W_H are weak (|r| ≤ 0.17), and with ΔK_int also weak (r ≤ 0.35).

**Why D5 was wrong (interpretation, post hoc).** The kinetic content is *larger* during the anti-damping half-cycle, because that half follows a pumping phase. The sign of net work is set by this phase lag (a parametric effect), not by which half-cycle comes first.

**E345 (64 runs, γ₀ = −2.49e-4 by the registered rule, i.e. constant anti-friction).**
| Arm | Δf vs STATIC | W_H | Comment |
|---|---|---|---|
| FRICTION_ONLY (E344 reference) | −0.067 ± 0.010 | +725 | |
| FRIC_CONST (H ≡ γ₀ = −2.49e-4) | −0.018 ± 0.007 (z −2.7) | +972 | paired vs FRICTION_ONLY: +0.048 ± 0.010 (z +4.9) |
| FRIC_NEG (H = −H₀ sin) | −0.025 ± 0.008 (z −3.2) | −510 | |

- **E345a F.** |Δf_CONST − Δf_FO| = 0.048, which exceeds 2 × 0.012. The friction history matters, not only the net work.
- **E345b F.** FRIC_NEG is significantly negative.

**Defect in the E345b registration (erratum E-CP43-3).** The rationale assumed that FRIC_NEG would *add* energy. In fact it removes energy (−510), the same as INVERTED. The verdict is scored as registered.

**Ranking of all arms by Δf.** FRICTION_ONLY −0.067; C200_19 −0.042; INVERTED −0.042; FRIC_NEG −0.025; FRIC_CONST −0.018; CONST_A −0.009 (n.s.). The sign of the net work across these arms is (+, +, −, −, +, 0), so it carries no information about Δf.

**H43-3 (net energy removal is the mechanism): F** (component failed: E344b, E345a and E345b all F).

**Interpretation.** The effect is not "the expanding phase removes energy." What remains consistent with all CP42–43 data:
- it is carried by *time-modulated* friction (CONST_A gives nothing);
- it does not depend on the sign of the net friction work.

The working hypothesis is a parametric effect of the modulation on wall dynamics (OQ-183). PRS42's four-phenomenon separation stands:

| Phenomenon | Status |
|---|---|
| (1) Modulation changes matter | supported |
| (2) Useful energy transfer | **now contradicted as the explanation** |
| (3) Self-sustaining engine | not demonstrated |
| (4) Periodic expansion of our universe | not established |

## 6. Errata (kept)

- **E-CP43-1.** The CP42 checkpoint PDF had horizontally clipped figures: 1440-px PNGs with no width limit. A corrected `REPORTS/CLAUDE-DNUM_Checkpoint_42_v2.pdf` has been built with `img{max-width:100%}`. The original is unedited. Content is identical.
- **E-CP43-2.** The E342c registration had two defects:
  - the controller acted only on the thrust arc and saturated;
  - the upper window 1.0001 left no room for periapsis overshoot.
  The verdict F stands. The post-hoc two-sided run is labelled.
- **E-CP43-3.** Two errors of prior: D5 had the wrong sign for FRICTION_ONLY, and the E345b rationale wrongly expected FRIC_NEG to add net energy. The verdicts are scored as registered.

## 7. Literature and novelty

- **L111.** Principal-reported: two Jovian-tether papers and the SGL imaging literature. Recalled: Sanmartín et al.; co-orbital dynamics; tidal-friction partition. All are not read.
- D1–D4 and the co-orbital equilibrium are elementary consequences of conservation laws and the restricted three-body problem, and very likely appear in the cited works. **No novelty claimed.**
- MS 77 is updated to request L111 full texts.

## 8. Deliverables

| Deliverable | Location |
|---|---|
| This report and PDF | `REPORTS/CLAUDE-DNUM-CP43.md`, `REPORTS/CLAUDE-DNUM_Checkpoint_43.pdf` |
| Corrected CP42 PDF | `REPORTS/CLAUDE-DNUM_Checkpoint_42_v2.pdf` |
| Constraints and pre-registration | `CLAUDE/VALIDATION/CP43_analytic_constraints.md`, `CP43_preregistration.md` |
| Experiments | `CLAUDE/EXPERIMENTS/E341_prs42_audit.py`, `E342_tether_jacobi.py`, `E342_posthoc_two_sided.py`, `E343_posthoc_trapped.py`, `E343_posthoc_thrust_scan.py`, `E344_friction_work.py` |
| Data and logs | `DATA/E341*.json` … `DATA/E345*.json`, `DATA/logs/E34[1-5]*.log` |
| Figures | `FIGURES/CP43_tether.png` (Track A), `FIGURES/CP43_trackB.png` (Track B) |
| Tests | `TESTS/test_cp43_regressions.py` |
| Archive and manifest | `ARCHIVES/CLAUDE-DNUM-CP43_reproducibility.tar.gz`, `CHECKPOINTS/CLAUDE-DNUM-CP43.md` |

![Track A: (left) without a sink, generation ends when periapsis reaches r_s; (middle) 32 craft near Io, of which 5 are trapped; (right) co-orbital equilibrium angle and stability against thrust (post hoc).](../FIGURES/CP43_tether.png)

![Track B: Δf by arm (left) and against net friction work (right). Arms with opposite-sign work give the same-sign effect.](../FIGURES/CP43_trackB.png)

## 9. Next questions (proposed, not registered)

- **OQ-183.** A theory of the parametric friction effect: a phase-lag model of wall kinetics.
- **OQ-184.** Stability of the tether co-orbital equilibrium with J2, Io's eccentricity and the Laplace resonance. Also Europa, Ganymede and Callisto sinks (higher electrical fraction, weaker field).
- **OQ-185.** Realistic current collection (OML) in the Io torus at 170 000 km ahead of Io, and the heat and radiation budget.
- **OQ-186.** SGL extended-source imaging with corona noise.
