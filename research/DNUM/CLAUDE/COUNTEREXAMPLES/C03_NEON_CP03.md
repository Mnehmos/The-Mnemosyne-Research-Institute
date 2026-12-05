# C03 — Counterexamples and qualifications for NEON-DNUM CP03 (2026-12-05)

Source: `NEON/THEORY/NEON-DNUM_Checkpoint_03.pdf` (SHA-256 `1e3ac514…beba3`). NEON states no code was executed.
Evidence: `DATA/E12`–`E16` JSON and logs. Units r_g = GM/c² = 1 unless stated.

## C03-1 · "Exact conditional" double-Doppler suppression A/(4γ²) (NEON §5.1) — coefficient refuted, mechanism confirmed
Flat-space single-scattering Monte Carlo (E14, 10⁶ photons per point, Θₑ = 8.43, Thomson in the electron frame) at the
a* = 0.998 ISCO rain Lorentz factor γ = 8.905:

| seed field | escaping mean gain X_out (MC) | NEON A/(4γ²) |
|---|---|---|
| inward beam (μ₀ = −1) | 8.15 | 3.59 |
| inward Lambertian | 6.63 | 3.60 |
| isotropic | 4.22 | 3.60 |

The γ⁻² scaling holds (X_out·γ² ≈ 650 for the beam at γ = 2, 4, 8.9), but the coefficient is ≈ A/(1.75γ²), not A/(4γ²).
NEON's formula evaluates both boosts on the axis (μ₀ = −1, μ′ = +1). The escaping hemisphere is dominated by off-axis
directions with γ(1 + βμ′) < 2γ. "Exact" is not justified.

## C03-2 · "Isotropic seeds do not suffer the entry redshift" (NEON §5.2) — refuted for single scattering
With an isotropic seed field the conditional gain is **4.2**, lower than for the inward beam. Outward-moving seeds meet
the flow head-on, but the hot electrons that scatter them most often are moving against the photon. Those photons are
thrown back inward and swept in. The escaping photons come mainly from inward-moving seeds. So the "returning-radiation"
diagnostic cannot rest on inward illumination being special. The suppression follows from a fast inflow at the last
scattering, whatever the seed geometry. The MAD-eruption prediction remains **untested** (needs GR transport with
multiple scattering).

## C03-3 · Coupled Penrose modes as "propellantless station-keeping"; torque-balanced mode "eliminates recoil" (NEON §4.2) — qualified
NEON's arithmetic is correct (E13-C: w₊ = 65.83 %, Ė = +0.1357; 46.32 %, J̇ = −0.336; ×2.073 and ×7.29).

A self-powered station loses rest mass equal to its emitted local energy, so its *specific* angular momentum changes by
μ dl = −L̇_γ + l_ISCO·Π, with l_ISCO = 1.3918:
+1.30 (E>0 only), +2.04 (torque-balanced), +2.46 (constant mass), +3.47 (pure Penrose).

Every mix raises l, and de − Ω dl = 0 to 10⁻¹⁶, so the orbit stays circular. At the ISCO, dl/dr = 0, so each mix moves
the station outward. "Torque-balanced" conserves total J, not the orbit. The useful statement is that every capture-mode
radiator supplies positive dl; pure Penrose supplies the most. Results depend on how the station is powered: externally
supplied energy and angular momentum change these numbers.

## C03-4 · Class II supremum "strictly unattainable" (NEON §2.2) — true for finite structures, but approachable
- Any stack of opaque isotropic shells captures at most **0.925π** of Class II power, i.e. 23 % of 4π
  (single shell at x = 2.2823; Monte Carlo check 0.9245π). At the DEC edge x = 2.5 the figure is 0.68π.
- N angle-selective shells (tangential band emitters, transparent otherwise) reach 0.68π, 2.24π, 3.55π and 3.95π at
  N = 2, 8, 64 and 1024. The supremum is approached as N → ∞, as NEON's louver argument says, but never reached.
- Therefore NEON's "≤ 1π for DEC-saturating matter" needs angle-selective emitters. Isotropic shells in the DEC-allowed
  zone give ≤ 0.68π.
- New result: only **12.8 %** of the Class II *entropy* bound (2.69π σT³r_g²) lies in x ≥ 2.5.

## C03-5 · Plunge time (NEON §6) — understated by 1.51×
NEON's 440 s (Sgr A*) and 8.2 d (M87*) equal √(r³/2GM) at r = 10 r_g (22.36 r_g/c).

The proper time to fall from rest at 10 r_g to the horizon is **33.70 r_g/c**: 664 s for 4.0×10⁶ M☉ and 12.5 d for
6.5×10⁹ M☉. The required leak-limited radius rises to 9.1 m and 14.9 km.

## C03-6 · Ablation flux (NEON §6) — electron-thermal flux only; can be low by up to ~50×
NEON's 18 m (Sgr A*) uses n_e k T_e c with an implied 10 MJ/kg ablation energy. Over the correct plunge time
(electron flux alone: 27 m), the depth becomes:

| additional flux channel | ablated depth |
|---|---|
| two-temperature RIAF ions, T_i = 10¹¹ K | 42 m |
| two-temperature RIAF ions, T_i = 10¹² K | 1.33 km |
| bulk ram flux, v_rel = 0.1c | 15 m |
| bulk ram flux, v_rel = 0.3c | 404 m |

At M87*, the same channels give 0.45–22 km against a 15 km barge, so NEON's "< 3 %" is not robust.

The tidal stress for a 100 m canister at Sgr A* is 3.2 kPa. That is above NEON's "< 350 Pa", which holds only for the
6 m size, but it is still negligible for any solid.

## C03-7 · Benchtop acceptance criterion "≥ 75 % useful work during the fault" at G_fault = 22 W/K (NEON §8.2) — infeasible
At 22 kW/K flight conductance (22 W/K bench), the best controller found is the ideal thermostat at **66.6 %**, which
NEON's own law reproduces (E16: 66.5 %). The quasi-steady thermostat bound is 62.3 %.

Reaching 75 % in steady state needs G ≥ 41 kW/K (bench 41 W/K). CP02's 76.6 % used 35 kW/K *during* the fault.

NEON also labels 22 W/K as the "single-loop degraded" value. In the model the degraded loop is 14 kW/K (pre-guard), and
22 kW/K is the backup loop.

## C03-8 · Recovery law novelty / "time-optimal" (NEON §8.1) — not new; optimality unproven
With exact Ĝ, the law gives C_e dT_e/dt = (G + k_p)(T_set − T_e). As k_p → ∞ with zero margin it is the CP02 ideal
thermostat (Pe = G(T_lim − T_r)). It does remove the recovery overshoot, as CP02's capped recovery already did.

Its real value is robustness. With 1 K rms sensor noise and ±10 % Ĝ error, a margin of 0 K reaches 391.7 K
(up to 815 s above the limit). A margin of 2 K holds ≤ 389.6 K for k_p = 2×10⁴–2×10⁶ and costs ≈ 2 points of
fault-window work.

## C03-9 · Smaller discrepancies
- γ_rain = 8.902 (NEON PDF) vs 8.9054. 4γ² = 317.2 ✓.
- "In held gas the denominator vanishes": for γ = 1 the factor is 1, not 0. The ratio wording is loose.
- Liouville ceiling at M87*: NEON gives 1.27×10³¹ W. For 6.5×10⁹ M☉ it is 1.436×10³¹ W, which implies 6.11×10⁹ M☉
  in NEON's figure. The mass must be stated.
- H09 transport threshold mixes the helical redshift Γ with the Killing deficit 1 − e. Consistent helical accounting
  gives δ < 1.20×10⁻¹⁰ (NEON 3.39×10⁻¹⁰). The conclusion is unchanged.
- The "ultra-relativistic bypass" needs only Δh/c² ≳ 3×10⁻³ for δ = 0.1, which is a 10¹⁰ K proton gas. However, the
  working fluid must absorb heat at T_c ≈ 300 K, which caps Δh at a few MJ/kg (H₂: 3.96 MJ/kg). Bypass (i) is therefore
  closed for room-temperature waste heat. This strengthens H09.
