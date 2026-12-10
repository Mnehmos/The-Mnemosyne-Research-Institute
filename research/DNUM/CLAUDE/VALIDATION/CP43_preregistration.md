# CLAUDE-DNUM CP43 — pre-registration

Written 2026-12-09, before any CP43 run, and committed before execution.

**Directive.** PRS42, archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Synthesis-42.md` (sha256 81e1d180d4f8…). PRS42 sets a standing objective rather than a list of experiments.

**Choice of questions (Claude's own selection).** Two questions were judged to give the most scientific leverage:
1. **Track A.** Can a gravitating, spinning, magnetised planet deliver *sustained* electrical power to a tethered craft? The question sits exactly on PRS42's line between a reservoir (3.6 × 10³⁴ J of spin energy) and accessible power, and the obstacle is orbital (angular-momentum) accounting.
2. **Track B.** Is the CP42 Δf caused by *net energy removal* (the PRS42 hypothesis) or by the *timing* of friction?

The CP43_plan proposals E332–E340 remain proposed and unregistered. Their topics partly overlap:
- E341–E343 cover E338.
- E344–E345 cover E332/E333.

**Experiment numbers.** E341–E345 were checked unused: no files and no registry rows. The only prior mention is CP42's "E315–E345 unused" range note.

**Rules.**
- Verdicts are T/F as registered. Post-hoc analyses are labelled post hoc. Failed and invalid runs are kept.
- Only numpy, scipy, mpmath and matplotlib; 4 cores.
- Analytic constraints D1–D5 are in `CP43_analytic_constraints.md`.

## Track A — applied gravitational engineering (independent of Track B)

### E341 — PRS42 number audit
Recompute every PRS42 quantitative statement from CP42 inputs:
- EDT energy partition: 13.56 / 10.40 / 3.16 kW and 76.7 / 23.3 %;
- thrust 0.183 N; migration ≈ 770 km/day for 1000 kg at Io;
- 63.8 MWh/yr at 70 % duty; 7.28 W/kg;
- cycler maintenance 0.77 km/s from the rounded angles (80.2°, 73.3°, v∞ 6.40 km/s);
- H₀ = π ln 1.9/200 = 0.01008; ∫H dt = 0 over a cycle.

Each value is reported as a ratio to the Principal's.

**H43-A (T iff all agree within 1 %).** PRS42's quantitative statements reproduce. Explicit rounding is allowed for 0.77.

### E342 — tether Jacobi identity and constant-energy limit (planar two-body + corotating dipole)
**Model.**
- μ_J = 1.26687e17 m³/s², Ω_J = 2π/9.925 h, R_J = 7.1492e7 m.
- B₀ is set so that B(Io: 5.898 R_J = 4.217e8 m) = 1.835e-6 T (the CP42 value).
- Tether: L = 10 km, radial, I = 10 A, m = 1000 kg.
- Force: F_θ = −I L B sign(v_θ − Ω r), the generator-mode drag toward corotation. P_el = I L B |v_θ − Ω r|.
- Integrator: DOP853 at rtol 1e-11 / atol 1e-6, with P_el accumulated as an ODE state.

**E342a (identity).** Circular start at Io's distance, 30 days. |ΔC_J + ∫P_el dt| / ∫P_el dt < 1e-6.

**E342b (migration).** Mean da/dt over the first 1 day lies within 3 % of the 770 km/day local value.

**E342c (constant-energy limit, D3).**
- Initial orbit: a = 4 R_J, q = 1.6 R_J (< r_s = 2.24 R_J).
- Current law: I = I₀ = 10 A where v_θ > Ω r (braking arc); I = κ I₀ elsewhere.
- κ is updated once per orbit by κ ← κ (1 − g · ΔE_orbit / E_gen,orbit) with g = 0.5, clipped to [0, 1].
- Stop at 400 days or when the orbit no longer enters r < r_s.
- Predictions:
  1. q rises monotonically (orbit-averaged) to ≥ 0.95 r_s.
  2. The cumulative E_el / {Ω[L(a_final, q = r_s) − L₀] − ΔE} lies in [0.9, 1.0001]. ΔE is the total orbital-energy change, kept small by the control law, and is reported.

  E342c is T iff both hold.

**H43-1 = E342a ∧ E342b ∧ E342c.** A tether without an external sink can generate at constant orbital energy only until it has spent its angular-momentum headroom.

**Radiation.** Inside 2.24 R_J the radiation dose is extreme (recalled). E342c is an accounting test, not a mission proposal.

### E343 — Io as angular-momentum sink (circular restricted 3-body + tether)
**Model.**
- Io on a circular orbit at a_Io = 4.217e8 m, μ_Io = 5.959e12 m³/s².
- Indirect term included (Jupiter-centred frame). The same tether model as E342 at constant 10 A.
- 32 spacecraft: circular orbits at radii uniformly spread over [0.97, 1.03] a_Io, random phases relative to Io (seed 4343).
- Integrate up to 5 yr. Stop on leaving the band [4.5, 7.5] R_J or on impacting Io (r < 1821.6 km).
- Track the tether-only band budget B = C_J(0) − min over the band of Φ_eff.
- Track the generated energy E_el and the angular momentum exchanged with Io, ΔL_Io = −∫τ_Io dt.

**Identity check E343a.** For every trajectory, the Jupiter-frame relation
  ΔC_J = −E_el + ∫(F_Io·v − Ω τ_Io) dt
closes to 1e-6 relative to E_el.

**Replenishment test E343b.**
- Ratio R = E_el/B at exit.
- Pre-registered prediction: **no** trajectory reaches R > 2. An always-on tether at Io pushes the craft out of Io's Hill region within weeks (770 km/day versus a Hill radius ≈ 1.06e4 km), so encounters are too few to act as a sink.
- E343b is T iff max R ≤ 2.

**H43-2.** Io acts as a sustained sink only with designed encounter geometry; a naive always-on tether does not get one.
- H43-2 = T iff E343a ∧ E343b.
- If E343b fails, the case is reported as a candidate mechanism, not a sustained-power demonstration.

**D4 is reported as a derivation**, not scored. Its numerical content (fractions of spin power) is checked in E341 against the local partition.

## Track B — natural cosmogenesis (independent of Track A)

**Model.** E329's `run`, copied to `E344_friction_work.py` with these accumulators. They are diagnostic only; the dynamics are unchanged.
- W_H = −∫ H Σ w v² dt.
- K_int = ∫ Σ w v² dt (both from t_f).
- W_V, the ∂_tV part of the work, from which W_geo = W − W_V.
- Midpoint H and trapezoid in time, consistent with the existing W.
- Two new modes:
  - "friction_neg": a ≡ 1, H = −H₀ sin;
  - "friction_const": a ≡ 1, H = γ₀ constant after t_f.

### E344 — friction-work bookkeeping
**Arms.** STATIC, C200_19 (cycle), CONST_A, FRICTION_ONLY, INVERTED, run at P = 200, a_max = 1.9 over SEEDS_NEW (7000–7015) × sgn ±1, giving 32 runs per arm.

**E344-0 (no perturbation).** df per run is identical (==) to E329/E331 for all 160 runs.

**E344a.** ⟨W_H⟩ for FRICTION_ONLY is negative with z < −3.

**E344b (net-removal sign test).** PRS42's hypothesis is that the sign of net friction work explains the sign of Δf. It is T iff every arm with significantly negative Δf (C200_19, FRICTION_ONLY, INVERTED) has ⟨W_geo⟩ < 0 with z < −2.
- Prior (D5): INVERTED has W > 0, so E344b is expected **F**.

### E345 — timing versus net removal
**γ₀ rule (fixed now).** γ₀ = −⟨W_H⟩_FO / ⟨K_int⟩_FO, computed from E344 FRICTION_ONLY data before E345 runs. Constant friction γ₀ then removes the same mean kinetic work per unit kinetic history.

**Arms.** FRIC_CONST (γ₀), FRIC_NEG, each 32 runs on the same seeds. Δf is paired against the E344 STATIC runs.

**E345a (timing-irrelevance).** |Δf_CONST − Δf_FO| < 2 combined SE.

**E345b.** FRIC_NEG Δf is not significantly negative.
- Under net removal, FRIC_NEG has W_H > 0 and should not reproduce the negative Δf.
- Under a "modulation alone matters" mechanism, it would.

**H43-3 (net energy removal is the mechanism).** T iff E344b ∧ E345a ∧ E345b.
- If H43-3 is F, the report states which component failed.
- Whatever the outcome, the CP42 four-phenomenon separation of PRS42 stands. CP43 tests only phenomenon 2 (energy transfer) and makes no self-sustaining-engine or cosmological claim.

**H43-0 (meta).** H42-0 (no complete natural-cosmogenesis claim) stands unless CP43 produces a self-consistent geometry. CP43 does not attempt one.

## Housekeeping
**PDF fix.** The PRS42 clipping report is handled by a new `REPORTS/CLAUDE-DNUM_Checkpoint_42_v2.pdf` built with `img{max-width:100%}`. The original PDF is not edited; erratum E-CP43-1 records the change.
