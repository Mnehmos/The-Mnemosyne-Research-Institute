# CLAUDE-DNUM CP42 — Track A analyses

This document covers transportation, reservoirs, optics, shell scaling and collective gravitational response.

- **Lineage:** Claude verification layer. It is separate from QGC, NEON and Principal.
- **Order:** Verification Order 24, §§2–7.
- **Status:** model-level numerics and order-of-magnitude engineering.
  - Constants and literature values are *recalled* unless they are computed here.
  - No novelty claim is made, and nothing is submitted.
  - Pre-registration: `CLAUDE/VALIDATION/CP42_preregistration.md`.
  - Analytic constraints: `CLAUDE/VALIDATION/CP42_analytic_constraints.md` (D1–D6).

Each section gives:

- the reservoir;
- the sustaining input;
- the extraction path;
- the conventional comparison;
- the registered verdict.

Invalid and failed runs are kept in `DATA/` and `DATA/logs/`.

---

## 1. Gravity assists as permanent transportation infrastructure (E320, H42-1 **T**)

**Reservoir.** The heliocentric orbital energy and angular momentum of the planets. Gravity converts this into spacecraft kinetic energy; it creates no energy.

### Earth–Mars cycler (E320a)

The cycler solved here has one synodic period and is of the Aldrin type. It is a direct solution in circular, coplanar orbits.

| Quantity | Value |
|---|---|
| Eccentricity e | 0.3904 |
| Semi-major axis a | 1.5995 AU |
| Perihelion | 0.975 AU |
| Aphelion | 2.224 AU |
| Period | 2.023 yr |
| v∞ at Earth | 6.40 km/s |
| v∞ at Mars | 9.68 km/s |
| Earth → Mars | 145 d |

- **Closure fails by gravity alone.** The Earth flyby must turn the trajectory by δ_req = 80.2°. At r_p = R_E + 200 km the maximum turn is δ_max = 73.3°.
- The maintenance Δv is therefore 2v∞ sin[(δ_req − δ_max)/2] = **0.76 km/s per synodic period (2.14 yr)**.
- The registered prediction was "> 0 and < 1 km/s". It was confirmed.

### 3-body check (E320d)

- A full Sun–Earth–probe integration at the required periapsis gives r_p = 6988 km.
- The turn is 71.82°, against a patched-conic value of 71.21°, a 0.85 % difference.
- Run 1 is kept as **INVALID**: `DATA/logs/E320_run1_INVALID_rotating_frame_bug.log`. It had two faults:
  - it compared the vectors in Earth's *rotating* frame, which introduced an error equal to Earth's orbital advance during the encounter (≈ 10.8°);
  - it started at 3e9 m, outside Earth's Hill radius, so the solar tide shifted r_p.
- These were code bugs, so the threshold was not changed.

### Boarding cost: this is what decides the economics (E320b, E320g)

- Matching the cycler costs **4.92 km/s from LEO** and **7.40 km/s into low Mars orbit**.
- With a chemical stage (I_sp 450 s), the payload propellant fraction to ride the cycler is **0.94**.
- A direct Hohmann transfer gives 0.72: TMI 3.57 km/s plus MOI 2.09 km/s, over 259 d.

| Route | Δv (km/s) | Propellant fraction | Notes |
|---|---|---|---|
| Hohmann (direct) | 5.66 | 0.72 | 259 d |
| Ride the cycler | 12.33 | 0.94 | 145 d; habitat reused |
| Electric, I_sp 3000 s (*recalled* Δv 5.7) | 5.7 | 0.18 | Plus power-system mass at 50 W/kg (*recalled*); ≥ 1 yr |
| Cycler habitat maintenance | 0.76 per cycle | 0.159 of habitat mass per cycle | Chemical |

**Finding.**

- A cycler is permanent infrastructure for **reused mass**: habitat, shielding and life support.
- For payload it is *worse* than a direct transfer, unless the boarding Δv is supplied some other way: momentum-exchange tethers, aerocapture, or a refuelled taxi.
- This sharpens the CP41 statement about the "propellant-free" gravity assist. The flyby is free; getting on and off is not.

### Planetary back-reaction and the momentum bank (E320c)

- Each tonne of unbalanced outbound traffic changes Earth's orbital energy by 2.3e8 J/kg, a fraction 8.6e-23 per tonne.
- At 1e9 t/yr, the fractional change reaches 1e-12 after 11.6 yr.
- Balanced inbound and outbound flows leave the planet's orbit exactly unchanged. This follows from the accounting.

### Jovian network (E320e)

- One flyby at v∞ ≈ 2 km/s gives 1.3–1.8 km/s.
- Hohmann transfers between the Galilean moons need 2.6–3.5 km/s.
- So each transfer needs **at least 1.4–2.0 flybys** (lower bound).
- Moon tours are therefore efficient. They are limited by radiation dose (*recalled*, not modelled).

### Lunar assist (E320f)

- A lunar flyby on a TLI trajectory gives C3 = 0.098 km²/s².
- That saves **0.10 km/s** against a direct burn to the same C3. This is marginal.

### Track A conclusion for §3

- Gravity assists are a real, distinctive advantage. They provide large Δv to reusable mass with negligible planetary cost.
- They do not remove propellant for payload transfer onto and off the cycler.

---

## 2. Natural reservoirs: energy, natural power, accessible power (E325, H42-2 **T**)

### Tidal model check (E325a)

- Angular-momentum bookkeeping: T = P/(Ω − n), with P_d = 3.7 TW (*recalled*).
- This gives lunar recession 4.47 cm/yr (recalled 3.8) and ΔLOD 2.44 ms/century (recalled 2.3). Both are within the registered 30 %.

### Extraction response (E325b)

Extra tidal extraction P_x scales both rates by (P_d + P_x)/P_d.

| P_x | ΔLOD after 10⁴ yr | Extra lunar recession after 10⁴ yr |
|---|---|---|
| 0.1 TW | +6.6 ms | +12 m |
| 1 TW | +66 ms | +121 m |
| 10 TW | +660 ms | +1.2 km |

A tidal plant is literally a brake on Earth's spin and a push on the Moon.

### Jovian electrodynamic tether (E325d)

- At Io's orbit, corotating plasma moves at 74.2 km/s. The Keplerian speed there is 17.3 km/s.
- That gives an EMF of **104 V/km**.
- A 10 km tether carrying 10 A (*recalled* collection order) delivers **≈ 10 kW**.
- The power comes from Jupiter's rotation, not its orbit. The draw-down time per tether is 1e23 yr.
- This is the clearest "engineering-conceivable" gravitational-rotational reservoir found. Its power is current-collection-limited.

### Classification (E325c)

Twelve reservoirs are in `DATA/E325_reservoirs.json`, shown in Fig. `FIGURES/CP42_E325_reservoirs.png`.

| Reservoir | E_rec (J) | P_nat (W) | P_acc (W), with coupling | Class |
|---|---|---|---|---|
| Earth rotation | 2.1e29 | 3.7e12 (tides) | ~1e12, tidal plants | practical-now |
| Hydrological cycle in gravity | — | ~1e13 | 5e11, hydropower (solar-driven) | practical-now |
| Earth / Jupiter heliocentric orbits | 2.6e33 / 1.6e35 | 0 | ~7e9 equivalent, gravity-assist traffic | practical-now (transport) |
| Jupiter rotation | 3.6e34 | ~1e14 | 1e4 per EDT | engineering-conceivable |
| Io tidal heating | — | ~1e14 | 0 | engineering-conceivable |
| Lunar orbit, Phobos orbit | 3.8e28, 2.4e22 | — | 0 | inaccessible |
| Sun binding | 2.3e41 | 3.8e26 (nuclear) | 0 as gravity | inaccessible |
| Crab pulsar, 10 M_sun Kerr BH, Sgr A* | 1.7e42 – 2.1e53 | up to 1.3e32 | 0 (no present coupling) | astrophysical-only |

**H42-2 holds.** No reservoir with E_rec > 1e30 J offers more than 1 TW through a named present-day coupling. A large reservoir is not a power plant. Accessible power is set by the coupling: tides, tether current, traffic. The size of the reservoir does not set it.

Run 1 is kept as **INVALID**: `DATA/E325_reservoirs_run1_INVALID.json`.

- It placed the Eddington luminosity of a 10 M_sun black hole in the P_acc column.
- By the D2 definition, that luminosity is a natural power, because no present coupling exists.
- This was an error in how the table was built.

---

## 3. Gravitational optics (E326, H42-3 **T**)

### Wave gain (E326a)

- The Fresnel–Kirchhoff on-axis integral was evaluated by Γ functions and by direct quadrature with a Gaussian taper.
- Both reproduce **G = 2πβ/(1 − e^{−2πβ})** (β = k r_s). The analytic and numerical values agree to < 1e-14 at β = 0.3, 1 and 3.
- **Solar occulter:**
  - blocking the inner disc ρ < R_sun changes G by at most 3.1e-5 at 650 AU, and by 2.6e-4 at 560 AU (1 μm);
  - the boundary-term asymptotics were checked numerically at β = 50 and agree to 0.13 %.
- The solar corona and plasma are not modelled.

### Radiance (E326b)

- For an off-axis uniform disc source, the image solid angle (from the lens map) equals ∫μ dΩ over the source to 2e-16.
- Surface brightness is conserved. The flux gain is purely a gain in solid angle (Liouville).

### Geometric collecting area (E326c)

- A Monte Carlo ray-shoot at 650 AU with D = 1 m gives A_eff = π b D to 0.17 %, with b = 7.58e8 m.
- The geometric gain is 4b/D = 3.0e9.
- The equivalent mirror diameter for a **point** source is 2√(bD) ≈ **55 km**.

### Applications (E326d)

| Quantity | Value |
|---|---|
| Focal distance: Sun / Jupiter / Earth | 548 / 6060 / 15 300 AU |
| Transit to 650 AU at 20 AU/yr | 32.5 yr |
| PSF first-null radius (1 μm, 650 AU) | 4.9 cm, so station-keeping must be cm-level |
| Image of an Earth-like planet at 30 pc | ≈ 670 m across, so a raster scan is needed |
| Angular resolution λ/2b (1 μm) | 6.6e-16 rad |
| Alpha Cen A, D = 1 m, point-source bound | 64 W |
| Alpha Cen A, D = 1 m, extended star (μ = 757) | **1.6e-5 W** |
| Mirror collecting the same power directly | 28 m |
| Local sunlight, 1 m² at 1 AU | 1361 W |

**Finding.**

- The solar gravitational lens gives resolution and collecting area unavailable to any buildable mirror, for imaging and communication.
- It gives **no energy advantage**. A star's radiance cannot be exceeded, and an extended source's focal spot (radius 2000 km) is far larger than the receiver.
- As a power source it is abandoned.

---

## 4. Radiation-shell scaling (E319, H42-6 **F as registered**)

### Model

E311's heat-driven shell was re-implemented directly in SI and generalised to an adiabatic index γ.

### Results

- **E319a (T).** At fixed dimensionless drive, P/m ∝ p^{1.500} Σ^{−1.500} R^{0.500}. The exponents are exact to 1e-10, so the CP41 addendum map is confirmed.
- **E319b (T).** The load coupling has an interior optimum at b̂ = 0.02, where P̂ = 3.5e-3. But the amplitude there is 57 %.
- **E319c (T).** Same model with a monatomic gas at 2000 K and n = 2.7e25 m⁻³, each shell at its strength-limited minimum Σ: P/m(gas)/P/m(photon) = **1.8e8**.
  - Gas: 9.4e6 W/kg at Σ = 0.67 kg/m².
  - Photon: 0.052 W/kg at Σ = 1.6e-3.
- **E319d (F).**
  - Wall-limited temperatures: T ≤ 2.05e4 K (R_w = 0.999) and 3.64e4 K (R_w = 0.9999), giving p = 44 Pa and 445 Pa.
  - Shell-only bound with a graphene-class c_s: 4.6e6–4.6e7 W/kg.
  - System bound, including heater/power at 1 kW/kg and radiators at 100 W/kg (*recalled*) at the scan's best η = 0.18: **≈ 20 W/kg**.
  - The registered threshold was < 10 W/kg, so **E319d = F**, and **H42-6 = F**.

### Spec inconsistency (recorded, verdict not changed)

- The η = 0.18 used in E319d came from a 57 %-strain limit cycle, but the registration constrains strain to ≤ 1 %.
- A **post-hoc** run (`DATA/E319_posthoc_small_amplitude.json`, labelled) found two things:
  - the heat-driven arm has an **onset threshold**: no sustained oscillation exists at strain ≤ 1 %;
  - where it does oscillate, **η ≈ 0.45 × amplitude** (η = 0.0064 at 1.5 % strain).
- At strain-compatible amplitudes, system P/m would therefore be < 1 W/kg.

### What VO24 §6 asked: is the low power intrinsic?

There are two answers:

1. **At the shell level, yes.** Photon pressure at material-compatible temperatures is 1e8 times below a gas at the same temperature. This deficit is intrinsic to the working fluid (D4) and is confirmed numerically.
2. **At the system level, the shell is not the bottleneck.**
   - The heater and radiator dominate the mass, as they do for any heat engine.
   - The real penalty is that efficiency scales with strain (η ∝ A), and strain is material-limited.
   - At large amplitude the radiation shell is within a factor ~2 of a gas engine sharing the same heater and radiator, so H42-6 as worded is false.
   - At material-compatible strain it is ~30× worse.

**Recommendation.** Abandon the radiation shell as a power architecture. No regime gives it an advantage over a conventional gas engine sharing the same heater, radiator and wall limits.

### Audit note on CP41 (E324)

- CP41 E311e scaled P̂ down to 1 % amplitude by (0.01/A)².
- The onset threshold means that operating point is not realisable.
- CP41's conclusion was an upper bound and stands.

---

## 5. Collective gravitational dynamics (E327, H42-4 **T**)

QGC Campaign 7 and ITI materials are **absent** from the repository (MS 83). Nothing from them was reconstructed. This analysis is independent.

### Field equation

- In the TT gauge: □h^TT = −(16πG/c⁴)π^TT.
- An elastic medium gives π = −μh. A viscous one gives π = −ηḣ.

### Dispersion (E327a)

- A finite-difference integration reproduces ω² = c²k² + 16πGμ/c² to 2e-5.
- It reproduces the amplitude damping rate 8πGη/c² to 5e-9.

### Slab phase (E327b)

- A slab **advances** the phase by Δφ = ω_c²L/(2c²k): the phase velocity exceeds c and the group velocity is below c.
- Numerical vs WKB agreement: 1e-4 at ω_c/k = 0.05 and 0.18 % at 0.1.
- Run 1 is kept as INVALID. Its comparator used the wrong sign.
- The registered formula's missing c is a typo. It makes no difference in c = 1 units.

### Physical scales (E327c)

| Medium | μ (*recalled*) | ω_c | Notes |
|---|---|---|---|
| Steel / Earth mantle | ~1e11 Pa | 5e-8 s⁻¹ | Period ~3.6 yr |
| White-dwarf crust | 1e22 Pa | 0.02 s⁻¹ | |
| Neutron-star crust | 1e30 Pa | — | Causal bound ω_c ≤ √(16πGρ) |

- A 100 Hz GW crossing Earth: Δφ = 8.8e-20 rad. Seismic-Q attenuation is 3e-22.
- Long-timescale mantle viscosity (1e21 Pa s) would give 8e-7, but it does not apply at 100 Hz.

### Frame dragging (E327d)

- GP-B orbit-averaged Lense–Thirring: 41.1 mas/yr. The recalled prediction is 39.2 and the measurement 37.2 ± 7.2.
- A laboratory rotor gives 1.9e-22 rad/s.

### Analogue vs real

- Acoustic and other analogue metrics are effective geometries for perturbations of a medium.
- They are not sourced by T_μν and are not spacetime curvature.
- Collective organisation changes the physical TT response only through anisotropic stress, and only at O(Gρ/ω²) ≤ the free-fall rate.
- **No engineering-relevant modification exists.**

---

## 6. Atlas v2 (E328, H42-0 stands)

- The atlas has 31 architectures: E314's 19 plus 12 from CP42, each with the 9 VO23 fields, P_acc and a C9 class.
- See `REPORTS/CLAUDE-DNUM-CP42_atlas_table.md` and `DATA/E328_atlas_v2.json`.

**Distinctive gravitational advantages that survive:**

1. Gravity-assist Δv for reused mass: cyclers and moon tours.
2. Momentum banking with balanced traffic.
3. Solar-gravitational-lens resolution and collecting area.
4. Tidal and Jovian-rotation coupling at TW and kW scale respectively. These are rotational reservoirs reached through tides or electromagnetism.

**Abandoned:**

- the radiation shell as a power source;
- the SGL as a power collector;
- shear-rigid media as GW modifiers;
- rotor frame dragging;
- all CP41 rejections.
