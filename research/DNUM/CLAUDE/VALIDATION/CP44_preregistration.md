# CLAUDE-DNUM CP44 — pre-registration

Written 2026-12-09, before any CP44 run, and committed before execution.

**Directive.** PRS43, archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Synthesis-43.md` (sha256 03b6ea50f38a…).

**Choice of questions (Claude's).**
- **Track A** moves from the ideal 10 A generator to a self-consistent system. The questions are current collection, stability in a fuller model, choice of moon, and fleet and environment limits.
- **Track B** tests the phase-dependent dynamics with a pre-stated response decomposition (F6). It also adds the tighter matched-work control that PRS43 asked for.

**Missing input.** The QGC findings on "nonadiabatic quantum bounces and particle creation" cited in PRS43 §9 are not in the repository. Only QGC CP01–CP08 handoffs are present. They are requested as MS 84 and not reconstructed. The comparison is limited to the shared mathematical structure (F5).

**Experiment numbers.** E346–E351 were checked unused: no files and no registry rows. The CP43_plan proposals E332–E340 remain unregistered.

**Rules.**
- T/F verdicts as registered. Post-hoc analyses are labelled post hoc.
- Failed and invalid runs are kept.
- Only numpy, scipy, mpmath and matplotlib.
- Plasma parameters are *recalled*. Each Track A result is reported at nominal values and at ×0.5 / ×2 density.

## Track A — applied (independent of Track B)

### E346 — PRS43 number audit
Recompute PRS43's quantities:
- conductor resistance (10.43 Ω), cross-section (27.0 mm² at ρ = 2.82e-8 Ω m) and mass (≈ 730 kg);
- solar area (691 m² at 30 %, 1361/5.2² W/m²);
- fleet table (1.04 MW, 730.1 kW, 4.48 GWh/yr, 22.40 GWh);
- equilibrium values (10.431 / 13.611 / 3.180 kW, 23.549°, 457.15 MWh).

**H44-A** is T iff all agree within 1 %.

### E347 — co-orbital equilibrium in a fuller model
**Model.** CR3BP+ in the Jupiter-centred frame:
- Jupiter J2 = 0.014696 and J4 = −5.87e-4 (recalled), R_J = 7.1492e7 m, acting on the craft;
- Io on a prescribed precessing ellipse (a = 4.217e8 m, e = 0.0041), with J2-corrected mean motion n and epicyclic frequency κ;
- Europa (a = 6.711e8 m, μ = 3.203e12) and Ganymede (a = 1.0704e9 m, μ = 9.888e12) on circular orbits with J2-corrected mean motions, phased to satisfy λ_I − 3λ_E + 2λ_G = 180°;
- indirect terms for all three moons;
- the same tether force model as E342.

**Initial state.** Circular at r = a_Io, at θ* from the CR3BP formula, co-moving at Io's J2-corrected mean motion. Thrust/mass 1.835e-4 and 5e-4 m/s². Integrate 5 yr.

**E347a.** Both survive 5 yr in 1:1 with no impact, |Δa|/a < 1 %, and libration confined to (0°, 60°).

**E347b.** At 1.835e-4, the late-time mean lead angle is within 3° of the CR3BP θ* (23.55°).

**H44-1 = E347a ∧ E347b.**

### E348 — self-consistent bare-tether generator at the Io co-orbital point (OML)
**Model.**
- Aluminium tape (σ = 1/2.82e-8 S/m, density 2700 kg/m³), width w ≤ λ_D, thickness h, length L.
- OML electron collection (F1) on the anodic segment; ion collection neglected (bounded by √(m_e/m_i)).
- Hollow-cathode drop 20 V; load resistance Z at the cathodic end.
- Plasma N_e = 2000 cm⁻³ and T_e = 5 eV (recalled), B = 1.835e-6 T, v_rel = 56.83 km/s.
- Boundary-value problem solved by shooting on ΔV_A.
- Outputs: P_load, F = B ∫ I dx, ohmic loss, and tether mass.
- Optimise over Z, w ∈ [1 cm, λ_D] and h ∈ [10, 200] μm at L = 5, 10, 20, 50 km.

**E348a (collection-limited).** At L = 10 km, no tape of mass ≤ 730 kg with w ≤ λ_D delivers ≥ 10 A at the load. Predicted **T**.

**E348b.** At L = 10 km, the optimal P_load / m_tether lies in [3, 300] W/kg at nominal plasma.

**E348c.** The OML current at matched load scales as L^{3/2} within ±25 % between 5 and 20 km. This checks the solver against bare-tether theory.

**H44-2 = E348a ∧ E348b ∧ E348c.**

### E349 — which moon?
For Io, Europa, Ganymede and Callisto at each moon's radius:
- dipole B (magnetodisk enhancement noted, not modelled);
- rigid-corotation v_rel (subcorotation noted beyond 20 R_J, not modelled);
- recalled N_e = 2000, 150, 5, 0.3 cm⁻³ and T_e = 5, 20, 50, 100 eV.

Computed for each moon:
- the E348-optimal P_load / m_tether at L = 20 km;
- the co-orbital ceiling on thrust/mass from a CR3BP stability scan: 2-yr survival from θ* over a log grid of 12 points spanning 0.05–5 × (30 μ_moon/a²);
- usable specific power = min(OML-limited, stability-limited).

**E349a.** Io ranks first in usable specific power at nominal plasma and at ×0.5 / ×2 density.

**E349b.** Callisto ranks last despite the highest 1 − n/Ω.

**H44-3 = E349a ∧ E349b.**

### E350 — fleet and environment bounds (computed from F3 formulas with explicit inputs)
For a fleet producing 1 GW_e at Io (number set by the E348 per-craft output):

**E350a.** Total fleet current ≤ 0.1 × the Io flux-tube current (recalled 3e6 A).

**E350b.** Power into Io's orbit ≤ 1e-3 × Io's tidal dissipation (recalled 1e14 W).

**E350c.** Jupiter spin-down over 1e6 yr changes the rotation period by < 1e-6.

**H44-4 = a ∧ b ∧ c.** Prior: a is the closest call.

## Track B — natural cosmogenesis (independent of Track A)

**Model.** E344's run with mode "friction_phase": a ≡ 1, H = s H₀ sin(2π(t − t_f)/P + φ), with P = 200 and a_max = 1.9 (H₀ = 0.010082). Seeds and pairing are as in E344 (SEEDS 7000–7015 × sgn ±1, so 32 runs per arm), paired with the E344 STATIC runs.

**E351-0.** One run with φ = 0, s = 1 reproduces the E344 FRICTION_ONLY df bitwise (same seed).

| Arm | Definition |
|---|---|
| PH045 | φ = π/4 |
| PH090 | φ = π/2 |
| PH225 | φ = 5π/4 |
| PH270 | φ = 3π/2 |
| AMP50_000 | s = 0.5, φ = 0 |
| AMP50_180 | s = 0.5, φ = π |
| CONST_M | friction_const, γ = γ_m = −1.8597e-4 |
| CONST_P | friction_const, γ = +1.8597e-4 |

φ = 0 and φ = π are the existing FRICTION_ONLY and FRIC_NEG.

**Verdicts.**
- **E351a (rectified component).** C₄ = mean Δf over φ ∈ {0, π/2, π, 3π/2} is negative with z < −3.
- **E351b (matched-work control, PRS43).** The achieved CONST_M ⟨W_H⟩ is within 10 % of 725.2. Paired Δf(CONST_M) − Δf(FRICTION_ONLY) > 0 with z > 3. If the W_H match fails, b is reported but not scored.
- **E351c (constant friction is first order).** Paired Δf(CONST_P) − Δf(CONST_M) > 0 with z > 2.
- **E351d (perturbative scaling).** With half-amplitude even and odd parts E½ and O½:
  - R_E = E½/E between 0 and 0.375 (quadratic predicts 0.25);
  - R_O = O½/O between 0.25 and 1.0 (linear predicts 0.5).

  d is T iff both hold. A ratio is computed only when its denominator differs from zero by more than 2 SE; otherwise d is unscored.
- **E351e (low-harmonic description, descriptive with threshold).** Fit Δf(φ) at the six phases with C + A cos φ + B sin φ + C₂ cos 2φ + D₂ sin 2φ, weighted least squares, 1 dof. e is T iff the reduced χ² < 4.

**H44-5 (perturbative parametric response) = E351a ∧ E351c ∧ E351d ∧ E351e.** E351b is reported separately as the PRS43 control.

**H44-0.** H42-0 stands. Nothing here is a cosmological claim. No feedback loop is modelled.
