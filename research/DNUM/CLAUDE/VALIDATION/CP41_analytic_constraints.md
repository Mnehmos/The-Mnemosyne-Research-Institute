# CLAUDE-DNUM CP41 — analytical constraints on artificial gravitational engines (derived before simulation)

Written 2026-12-08, before any CP41 run, for Verification Order 23 (Revised).

**Status labels**
- Formulas marked *derived* are derived here.
- Formulas marked *recalled* are standard results quoted from memory. Their numerical coefficients are re-derived or numerically checked in the registered experiments wherever possible.
- No source was read.

**Two standards kept separate (VO23 §1, §6)**
- *Natural cosmogenesis*: spontaneous formation, persistence and locality. Its standing null is H40-0.
- *Artificial gravitational engineering*: imposed initial conditions, boundaries, control and external power are allowed. The only non-negotiables are:
  1. a physical energy reservoir;
  2. closed energy accounting, including gravitational back-reaction;
  3. stated material and energy-condition requirements.

A failure on one standard does not count against the other.

## C1. No energy without a reservoir

- **Asymptotically flat GR.** The ADM mass is conserved. The Bondi mass is non-increasing, decreasing by the radiated flux (*recalled*). So the work an engine can deliver to infinity is at most the decrease of identifiable mass-energy. That mass-energy can be:
  - rest mass;
  - kinetic or rotational energy;
  - field or radiation energy;
  - a black hole's extractable energy M − M_irr.
- **Cosmological settings.** There is no global conserved energy. The accounting identity is local covariant conservation ∇_μ T^{μν} = 0, plus the Friedmann constraint. E299 *prescribed* a(t), so its energy source was the unmodelled agent that imposes a(t). Under C1 such a model is **incomplete**, though not false.
- **Registered rule for every engine.** W_extracted ≤ −ΔE_reservoir. In closed-system simulations, the accounting residual is reported.

## C2. Birkhoff: spherical engines cannot drive an exterior load gravitationally

- The exterior of any spherically symmetric configuration is Schwarzschild, static, with constant M, however the interior pulsates (*recalled* theorem).
- Consequences:
  - A spherically symmetric radiation shell (E296 type), however it is driven, emits no gravitational waves.
  - It exerts no time-dependent gravitational force on anything outside.
  - Its useful output must leave through non-gravitational channels (mechanical linkage, radiation leakage), or through non-spherical motion.
- Gravity *inside* the engine matters for:
  - stability (E296);
  - redshift: a locally emitted power P_loc arrives at infinity as P_loc·(1 − 2GM/Rc²), with one factor √g_tt for energy and one for time (*derived* from Tolman).

## C3. Gravitational-wave output (quadrupole order)

- **Quadrupole luminosity** (*recalled*): P = (G/5c⁵)⟨d³Q_ij/dt³ d³Q_ij/dt³⟩, with Q_ij the trace-free mass quadrupole.
- **Rigid rotor about a principal axis** with moments I₁ ≠ I₂ (*derived from the above*): P = (32/5)(G/c⁵)(I₁ − I₂)² Ω⁶.
- **Planck luminosity** c⁵/G = 3.63 × 10⁵² W.
- **Dimensionless scaling** (*derived*): for mass M, size R and speed v = ΩR,
  - P ~ (c⁵/G)(GM/Rc²)²(v/c)⁶;
  - for self-gravitating orbits (v² ~ GM/R), P ~ (c⁵/G)(GM/Rc²)⁵;
  - so only compact systems (GM/Rc² ~ 0.1) radiate a significant fraction of c⁵/G.
- **Material limit.** A rotor's rim speed is capped by v_max = √(σ_y/ρ). This is about 1.8 km/s for the strongest bulk fibres (σ_y ≈ 5 GPa, ρ ≈ 1600 kg/m³), i.e. ~6 × 10⁻⁶ c. With M ~ ρL³ and Ω ~ 2v_max/L, P ∝ ρ²L⁴v_max⁶.
- **Prediction.** Every material-limited rotor ≤ 10⁶ kg radiates < 10⁻²⁰ W. The classic 490 t, 20 m, 28 rad/s beam gives ≈ 2 × 10⁻²⁹ W (*derived*; agrees with the recalled textbook value).
- **Binary systems** (*recalled* Peters–Mathews): P = (32/5)(G⁴/c⁵)m₁²m₂²(m₁ + m₂)/a⁵ · f(e), with f(e) = (1 + 73e²/24 + 37e⁴/96)/(1 − e²)^{7/2}.
- **Reception.** GW-mediated power transfer to a receiver is further suppressed: a receiver absorbs only a fraction of the flux crossing it. Registered upper bound: the receiver intercepts all flux through its geometric cross-section at r = λ, the edge of the wave zone. Inside λ the coupling is Newtonian near-field (C4), not radiative.

## C4. Near-field (Newtonian) gravitational coupling

- Two masses m at separation d: modulating the driver position by A at frequency ω modulates the force on the load by δF ≈ 2Gm²A/d³ (*derived*, A ≪ d).
- Driven at resonance, a load oscillator of quality factor Q absorbs time-averaged power P ≈ (δF)²/(2b) with b = mω/Q (*derived*). Hence P ∝ G²m³A²Q/(ωd⁶).
- **Comparison.** Gravity is ~10⁻³⁶ times the electrostatic force between two protons. Electromagnetic linkage beats gravitational linkage for every laboratory mass.
- **Distinctive properties.** Gravity couples universally to mass-energy and cannot be shielded. Natural gravitational engines already in use exploit this: tidal power (reservoir: Earth's spin and the lunar orbit) and gravity assists (reservoir: a planet's orbital energy).

## C5. Compact objects: the only regime where gravity converts large fractions of mass-energy

All results here are *recalled*; E309 checks them numerically.
- **Accretion.** Efficiency η = 1 − Ẽ_ISCO(a*), where Ẽ is the specific energy at the innermost stable circular orbit. η = 1 − √(8/9) = 0.0572 at a* = 0 (*derived*), rising to 1 − 1/√3 = 0.423 at a* = 1 prograde.
- **Rotational energy.** M − M_irr. The maximum fraction is 1 − 1/√2 = 0.293 for an extremal hole.
- **Penrose process.** The maximum energy gain per incident unit is (√2 − 1)/2 = 0.207 for a split at the extremal horizon.
- **Area theorem.** Any extraction must keep the horizon area non-decreasing, so the round-trip efficiency of Kerr "energy storage" is at most 1, with equality only in the reversible limit.
- **Geroch lowering.** Radiation of locally measured energy E, lowered to radius r and dropped in, delivers work E[1 − √(1 − 2GM/rc²)] at infinity. This tends to E only at the horizon. A box of finite size limits it to a value below E (the Bekenstein-type limit, *recalled*).
- **Initialization.** A black hole must be acquired (mass M) and fed. CP7/CP40 (E300): holes with T_H < T_CMB need M ≥ 4.5 × 10²² kg. Smaller holes evaporate.

## C6. Radiation-supported structures (extension of E296)

- **Working fluid.** A photon gas with p = aT⁴/3, U = aT⁴V. Adiabatic: TV^{1/3} is constant, so pV^{4/3} is constant.
- **Reversibility (*derived*).** A closed cycle of reversible adiabatic compression and expansion with no heat exchange does zero net work. A tension-modulated shell therefore behaves as a spring: it can store and return actuator work, but it cannot *generate* any.
- **Heat-driven operation.** Net work requires heat input Q_in at high T and rejection (leakage) at low T. The efficiency is then bounded by Carnot, η ≤ 1 − T_low/T_high.
- **Role of gravity** (C2): it redshifts the leaked power by (1 − 2GM/Rc²) and sets stability limits (E296: 2M/R ≤ 0.51). It adds no energy.
- **Power-density bound (*derived*).** Radiation pressure is ≤ 4.4 kPa under the E300 wall-cooling limit. With a shell of areal density Σ and swing amplitude δR, the mechanical power is ~ p · 4πR² · δR · f. Per unit shell mass this is far below conventional heat engines (~10³ W/kg, *recalled* order). **Prediction:** ≥ 10³ times smaller at T ≤ 2000 K.
- **Rotation.** Rotation adds stored kinetic energy (a flywheel) and centrifugal support. Both are covered by the same accounting; neither is a source.

## C7. Coupled gravitational–electromagnetic systems

- **Gertsenshtein conversion** of a GW into EM radiation in a transverse field B over length L. In SI the conversion probability is P ~ (4πG/c⁴)(B²/μ₀)L² up to an O(1) factor (*recalled* form, coefficient not relied upon).
- **Laboratory** (B = 10 T, L = 10 m): P ~ 10⁻²⁹. **Magnetar** (B = 10¹¹ T, L = 10⁴ m): P ~ 10⁻⁸ (*derived order*).
- **EM energy as a gravitational source.** u = B²/2μ₀ is 4 × 10⁷ J/m³ at 10 T, a mass density of 4 × 10⁻¹⁰ kg/m³: gravitationally negligible.

## C8. Back-reacting cosmological work cycle (replacing E299's prescribed metric)

- Units: 8πG = 1, flat FRW. Content:
  - reservoir: an oscillating massive scalar φ (mass m);
  - working field: a test scalar χ coupled to φ **only through the metric**;
  - load: a damping γ on χ, whose dissipated energy feeds a radiation fluid ρ_L so that it keeps gravitating.
- **Local conservation (*derived*).**
  - With p_χk = ½χ̇_k² − (1/6)(k/a)²χ_k², each mode obeys ρ̇_k + 3H(ρ_k + p_k) = −γχ̇_k².
  - The load obeys ρ̇_L + 4Hρ_L = +γΣχ̇_k².
  - Hence ∇_μT^{μν} = 0 holds exactly, and the Friedmann constraint H² = ρ/3 is preserved by the evolution.
- **Coupling estimate.** χ feels φ only through a(t). Ḣ = −φ̇²/2 oscillates at 2m with O(1) relative amplitude, so H oscillates about its mean with relative amplitude ~ H/m (*derived*). Parametric driving of χ modes with k/a ~ m is therefore weak. **Prediction:** the fraction of φ energy transferred to the load per φ oscillation scales roughly as (H/m)², with the order of magnitude to be measured.

## C9. Consequence for "engine" claims

- An engine is **physically consistent** if C1 holds with a named reservoir and the accounting closes.
- It is **gravitational** if gravity is the conversion channel, not merely a passive container.
- It is **distinctly advantageous** if it does something no conventional mechanism does within 10× on the relevant metric, or if it exploits a property unique to gravity: universal coupling, no shielding, the horizon as a perfect absorber.
- These three are judged separately.
