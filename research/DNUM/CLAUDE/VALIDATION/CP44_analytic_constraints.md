# CLAUDE-DNUM CP44 — analytic constraints (derived before any CP44 run)

Written 2026-12-09. Directive: PRS43 (`PRINCIPAL/DNUM-Principal-Research-Synthesis-43.md`, sha256 03b6ea50…).

Track A (applied) and Track B (natural) remain independent. Sources are labelled *recalled* or *principal-reported*; none was read in this session.

## Track A — from one generator to a system

### F1. Current collection is the binding constraint (bare tether, OML)
A bare conductive tape collects electrons wherever its bias ΔV > 0 relative to the plasma. The Orbital-Motion-Limited (OML) law (Sanmartín bare-tether theory, *recalled*) applies when the tape width is w ≲ λ_D:

  dI/dx = (e N_e p / π) √(2 e ΔV / m_e), with perimeter p ≈ 2w,
  dΔV/dx = I/(σ A_c) − E_m.

Here E_m = (v_cor − v_orb) B ≈ 104 V/km at Io.

**Order of magnitude at the Io torus.** Recalled plasma values: N_e ≈ 2000 cm⁻³, T_e ≈ 5 eV, λ_D ≈ 37 cm. For a 10 km, 5 cm wide tape with ΔV ~ 500 V:
- dI/dx ≈ 1.4e-4 A/m;
- a collecting length of ≈ 5 km gives I ≈ 0.5 A;
- P_el ≈ I E_m L / 2 ≈ 0.3 kW.

The ideal 10 A therefore needs either ≈ 20× more collecting perimeter or a much longer tether, since I scales as L^{3/2}. Ohmic conduction is *not* limiting: the short-circuit ohmic current σ E_m A_c ≈ 100 A for 27 mm². PRS43's aluminium mass (730 kg) is set by resistance, but the real driver of conductor geometry is collection. A tape uses its mass far better than a round wire.

**Consequences.**
- The force on a bare tether is F = B ∫ I dx, so it falls with I. The equilibrium lead angle and electrical power must be recomputed self-consistently.
- Thermal balance: the ohmic heating per unit length, I²/(σ A_c), is small compared with solar and plasma heating for mm²-scale tapes (to be checked in E348).

### F2. Moon choice
Electrical fraction is 1 − n/Ω, but the deliverable power scales as:
- B: dipole B ∝ r⁻³; the magnetodisk raises the field beyond ~15 R_J (recalled);
- v_rel = Ω r − √(μ/r): this grows with r, but corotation breaks down beyond ≈ 20 R_J (recalled);
- OML current ∝ N_e √(E_m): N_e falls from ~2000 cm⁻³ (Io) to ~100 (Europa), ~1–10 (Ganymede) and ≲ 0.1–1 (Callisto) (recalled, uncertain by factors of several);
- the co-orbital ceiling on F/m: ≈ κ μ_moon / a², with κ ≈ 24–30 measured at Io in CP43.

Prior: Io dominates by orders of magnitude. The efficiency fraction is not the figure of merit.

### F3. Fleet and environment bounds (order of magnitude)
- **Alfvén-wing closure.** The torus Alfvén speed is V_A = B/√(μ₀ ρ) ≈ 2e5 m/s for N_e = 2000 cm⁻³ and m_i ≈ 20 amu. The Alfvén conductance is Σ_A = 1/(μ₀ V_A) ≈ 4 S. The current a body can close is about 2 Σ_A E_m L ~ kA. This is not limiting for individual tethers.
- **Io's natural interaction** carries ~MA currents and ~1e12 W (recalled). A fleet with N I ≪ 1e6 A is a small perturbation.
- **Io's orbit.** The angular-momentum inflow n ℓ is negligible against Io's tidal budget, ~1e13–1e14 W (recalled).
- **Jupiter's spin-down** is negligible.
- **Torus mass loading.** The torus already sub-corotates, by a few percent at Io (recalled). Collective drag from a large fleet would add to the Pedersen-current load. Bound: fleet power ≪ the torus–ionosphere coupling power, ~1e13 W (recalled).

### F4. Dynamics beyond CR3BP
- Jupiter's J2 (0.0147) and J4 (−5.9e-4) (recalled) shift the mean motions of the craft and of Io almost equally at the same radius. The residual differential precession across the libration region is small.
- Io's forced eccentricity (0.0041) produces a radial excursion of ±1700 km and a periodic forcing at Io's anomalistic frequency.
- Europa and Ganymede (Laplace resonance) perturb at the ≈ 1e-3 relative level.

Prior: the 10 kW/t equilibrium survives; the 28 kW/t equilibrium probably survives with larger libration.

## Track B — phase-dependent dynamics

### F5. Liouville map: friction modulation is frequency modulation
For a mode with φ̈ + H φ̇ + Ω² φ = 0, the substitution φ = exp(−½∫H dt) χ gives exactly

  χ̈ + [Ω² − ½ Ḣ − ¼ H²] χ = 0.

A friction modulation is therefore a parametric (frequency) modulation with two parts:
1. a part linear in H through Ḣ, which is phase-sensitive and zero-mean;
2. a part −¼H², which is quadratic, of fixed sign, and lowers ω² on average by H₀²/8 over a sinusoidal cycle.

The same mathematics governs particle creation in a nonadiabatic bounce, where Bogoliubov |β|² is set by the Fourier content of ω̇/ω. This is an **analogy of structure only**. It must not be used as evidence for either program (no circular validation). For domain walls, the collective coordinate X obeys Ẍ = F/M − H Ẋ (zero mode, no mass gap), so the walls feel the friction directly.

### F6. Response decomposition
Write H = ε h(t). To second order:

  Δf = ε L[h] + ε² Q[h, h] + O(ε³).

For h_φ = sin(ω t + φ):

  Δf(φ) = ε (a cos φ + b sin φ) + ε² (c₀ + c₂ cos 2φ + d₂ sin 2φ) + …

**Existing data (E344/E345):**
- Δf(0) = −0.067 ± 0.010 and Δf(π) = −0.025 ± 0.008.
- Even part E = [Δf(0) + Δf(π)]/2 = −0.046 ± 0.006: a large *rectified* component that is independent of the sign of H.
- Odd part O = [Δf(0) − Δf(π)]/2 = −0.021 ± 0.006: phase-sensitive.

**Perturbative predictions.**
- Halving ε multiplies E by 1/4 and O by 1/2.
- A constant friction ±γ acts at first order, so Δf(+γ) ≈ −Δf(−γ) plus an O(γ²) term.

**Alternative.** If the effect is non-perturbative (threshold, resonance or kinetic switching), these scalings fail. CP44 tests them.

### F7. Matched-work control (PRS43 §8)
The E345 constant friction injected W_H = +972, against +725 for FRICTION_ONLY. A one-step secant using E345's K_int,

  γ_m = −725.2 / 3.8997e6 = −1.8597e-4,

matches W_H to first order. The achieved W_H is reported, and the match criterion is within 10 %.
