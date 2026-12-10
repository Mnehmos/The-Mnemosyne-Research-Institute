# CLAUDE-DNUM CP42 — analytic constraints (derived before any CP42 simulation)

Written 2026-12-09 in response to Verification Order 24 (archived `PRINCIPAL/DNUM-Verification-Order-24.md`).
Labels: *derived* (worked here), *recalled* (from memory; not read in this checkpoint), *CP41* (carried from earlier work).

## D1. Gravity assists as infrastructure (VO24 §3)

- **Encounter bound (*derived*, CP41).** One encounter rotates v∞ by at most δ_max = 2 asin[1/(1 + r_p v∞²/μ)]. |v∞| is unchanged in the planet frame. The heliocentric Δv is ≤ 2v∞ sin(δ_max/2).
- **Reservoir.** The energy comes from the planet's orbit, ΔE_planet = −ΔE_craft (CP41 E313, closure 3e-12). A network moving net mass M_net outward drains the planet's orbit by ≈ M_net·Δε. Traffic balanced in specific energy and angular momentum drains nothing net. That is the "momentum bank" condition.
- **Cycle closure (*derived*).** A ballistic cycler between planets A and B, with circular coplanar orbits, must repeat its geometry every synodic period S. Each A-encounter must rotate v∞ through a fixed angle δ_req, set by the trajectory. If δ_req > δ_max, the deficit must be paid with propellant or a B-encounter. The maintenance Δv per cycle is ≈ 2v∞ sin[(δ_req − δ_max)/2] (impulse at infinity, an upper bound for an optimal powered flyby).
- **Proportional propellant (*derived*).** The massive cycler vehicle is reused, but each payload boarding from a parking orbit must match the cycler's v∞. From a circular orbit of radius r_0 that costs Δv_board = √(v∞² + 2μ/r_0) − √(μ/r_0) per trip. The rocket equation makes this proportional to payload mass. A cycler removes propellant only for the *reused* mass (habitat and shielding), not for the payload, unless boarding uses momentum exchange (tethers) with balanced traffic. Prediction: Δv_board ≥ 3 km/s for Earth–Mars v∞ ≈ 5–7 km/s from LEO.
- **Electric propulsion (*recalled*).** I_sp 2000–5000 s; specific power of power plus thruster ~ 10–100 W/kg (order of magnitude). Thrust per unit power is 2/(g₀I_sp).

## D2. Natural reservoirs (VO24 §4)

Each reservoir gets three separate numbers:
1. recoverable energy E_rec;
2. natural power P_nat (existing dissipation or flow);
3. accessible power P_acc (what a stated coupling mechanism can draw, per unit infrastructure).

The extraction timescale is τ = E_rec/P_acc.

- **Earth–Moon tides (*derived* from angular-momentum bookkeeping).**
  - The tidal torque T moves angular momentum from Earth's spin to the lunar orbit.
  - Dissipation is T(Ω − n).
  - Adding extraction P_x to the natural dissipation P_d raises T to (P_d + P_x)/(Ω − n), which speeds up both spin-down and lunar recession proportionally.
  - Check: 3.7 TW (*recalled*) must reproduce the observed ≈ 3.8 cm/yr recession (*recalled*, lunar laser ranging) and 2.3 ms/century to 30 %.
- **Rotation of a magnetised planet.** Access is through the corotating plasma, e.g. an electrodynamic tether (EDT). The induced field is |E| = |v_rel × B|. Power ≈ E·L·I, and I is limited by plasma current collection, not by the reservoir.
- **Compact objects.** Accretion power ≤ L_Edd = 1.26e31 W per M_sun (*recalled*) for steady spherical accretion. Kerr rotational energy is ≤ 0.29 Mc² (CP41).
- A large E_rec with small P_acc is **not** a power plant. The classification reports P_acc per kg of infrastructure where a mechanism exists.

## D3. Gravitational optics (VO24 §5)

- **Deflection (*recalled*, weak field).** α = 2r_s/b, with r_s = 2GM/c². Focal distance z_f = b²/(2r_s); for the Sun at b = R_sun this is ≈ 548 AU.
- **Radiance conservation (*derived*; Liouville / étendue).** A passive lens cannot raise surface brightness. Image intensity ≤ source radiance × image solid angle. Lensing increases the **solid angle** a receiver sees a source over; it cannot make any spot brighter than the source surface.
- **Geometric collecting area (*derived*).** A receiver of diameter D on the focal line at distance z collects rays from an annulus of radius b(z) = √(2r_s z). The ray landing offset is x = b − 2r_s z/b, so dx/db = 2 at focus and the annulus width is ≈ D/2. The effective area is A_eff ≈ 2π b (D/2) = π b D, so the geometric gain over the bare aperture is ≈ 4b/D.
- **Diffraction (*derived* below, *recalled* result).** On-axis wave gain G = 2πβ/(1 − e^{−2πβ}), with β = 2π r_s/λ, so G ≈ 4π² r_s/λ. This holds for a point source when the receiver is smaller than the diffraction spot.
- **Energy use.** Intercepted power = source flux × A_eff. For a distant star this is tiny. A lens cannot concentrate its own primary's light (for an observer behind the Sun, the Sun's disk is occulted).

## D4. Radiation-shell scaling (VO24 §6)

- **Mechanical bound (*derived*).** A resonant shell driven by a pressure amplitude δp delivers P ≤ ½ (δp·4πR²)·δR·ω, so P/m ≤ ½ δp (δR/R) ω R/Σ.
- **Stiffness limits.**
  - Gas plus prestress (E311 model): ω² ~ p/(ΣR), so P/m ∝ p^{3/2} Σ^{−3/2} R^{1/2} (CP41 addendum scaling).
  - Elastic breathing mode: ω = c_s/R with c_s = √(2E/(ρ(1−ν))), so P/m ≤ ½ δp (δR/R) c_s/Σ.
- **Thermodynamic and wall limits (*derived*).**
  - δp ≤ p = aT⁴/3.
  - The wall absorbs (1 − R_w)σT⁴ and must stay ≤ q_max, which caps T. With q_max = 1e7 W/m² (E300) and R_w = 0.9999: T ≤ 3.6e4 K and p ≤ 4.4e2 Pa.
- **Working-fluid comparison (*derived*).** At equal T, a gas at number density n has p_gas/p_rad = 3nk_B/(aT³). This is 1.8e8 at T = 2000 K and n = 2.7e25 m⁻³. The photon gas matches 1 MPa only at T ≈ 2.5e5 K, where the absorbed wall flux exceeds any material limit by orders of magnitude.
- **Prediction.** The low specific power is intrinsic to radiation-pressure working fluids at material-compatible temperatures.
- **System mass.** Shell-only specific power ignores the heater/laser and radiator. The system specific power is bounded by those components' own (*recalled*) specific powers.

## D5. Collective gravitational response (VO24 §7)

- **Field equation (*derived*, linearised GR, TT gauge).** □h_ij^TT = −(16πG/c⁴) π_ij^TT, where π is the anisotropic stress.
  - An elastic medium with shear modulus μ is strained by the wave: in TT coordinates the medium stays at fixed coordinates (∇·σ = 0 for a z-dependent wave), so π_ij = −μ h_ij^TT.
  - The result is ω² = c²k² + 16πGμ/c², a "graviton mass" from shear rigidity (*derived*; the result is *recalled* as Dyson-type).
- **Viscosity (*derived*, same route).** π_ij = −η ḣ_ij gives amplitude damping at rate Γ = 8πGη/c². Energy damps at 16πGη/c² (*recalled*, Hawking 1966).
- **Causality bound (*derived*).** The shear speed must not exceed c, so μ ≤ ρc² and ω_c² ≤ 16πGρ. Collective organisation can modify the TT response only at the gravitational free-fall rate √(Gρ). This is a physical, non-analogue effect, but at most O(Gρ/ω²).
- **Analogue vs real.** Acoustic metrics (phonons in a flowing fluid) are effective geometries for perturbations of the medium. They are not spacetime curvature and are not sourced by T_μν. Only stress-energy enters the Einstein equations.
- **Frame dragging (*recalled* formula).** Orbit-averaged Lense–Thirring precession for a polar orbit is Ω_LT = GIω/(2c²a³). Check: Gravity Probe B ≈ 39 mas/yr (*recalled*).

## D6. Track B — C200_19 mechanism candidates (VO24 §8)

The model is E297: a 1D biased double-well quench in a prescribed a(t) = exp[c(1 − cos 2π(t − t_f)/P)], with c = ln(a_max)/2. Note a ≥ 1 always.
- **M1 (mean stretch).** The cycle lowers the gradient term on average. At a_max = 1.9, ⟨a⁻²⟩ = e^{−2c} I₀(2c) = 0.582, i.e. a_eff = 1.311 (*derived*). Control CONST_A: a ≡ a_eff after t_f.
- **M2 (Hubble friction phase).** The φ̇ friction alternates sign. Control FRICTION_ONLY: a ≡ 1 with friction H(t)φ̇ only.
- **M3 (period resonance).** The effect depends sharply on P. Test with the parameter neighbourhood.
- **M4 (statistical selection).** 1 of 4 arms is significant. Test by independent replication with new seeds.
- **M5 (numerical).** Test by halving dt again (dt/4).

The E297 data (*CP40*) constrain this: C100_19 gives +0.011 (z 1.5), C400_19 −0.001, C200_13 −0.000, and the heat-matched HM_C400_19 alone gives −0.016 (z −2.1). The effect is therefore non-monotone in P and comparable to heat-only arms.
