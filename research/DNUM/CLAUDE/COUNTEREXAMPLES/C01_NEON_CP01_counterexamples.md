# C01 — Counterexamples and corrections to NEON-DNUM Checkpoint 01

Each item names the NEON claim ID (see `SHARED/CLAIMS_LEDGER.md`), the evidence, and what survives.
All numbers are reproducible from the scripts cited.

---

## C01-1 · Theorem 1 critical mass is arithmetically wrong (N01-C04)

NEON's text: M_crit ≈ 1.7×10⁸ M☉ for 10²⁶ W at 300 K.
NEON's own §8 script, run verbatim (`CLAUDE/VALIDATION/neon_cp01_suite_run.log`): **5.49×10⁸ M☉**.
An independent recomputation under NEON's assumptions (F_cap = 24.19 W/m², A = 2π r_g²) gives the same 5.49×10⁸ M☉,
equivalently √(10²⁶ / 5.30×10²¹) × 4×10⁶ M☉. The stated number is low by a factor of 3.23.
The scaling M_crit ∝ Q^{1/2} T⁻² is correct.

## C01-2 · The 14° cone is a design choice, not a throughput limit (N01-C04, premise)

Theorem 1 rests on F_cap = εσT⁴ sin²14°, i.e. a projected captured solid angle of π sin²14° = 0.184 sr.
E01-H, the full capture map for a radiator on the a = 0.998 prograde ISCO orbit, gives:

| quantity at the ISCO (orbiting frame) | value |
|---|---|
| largest inscribed all-capture cap | **74.8°** half-angle (not 14°) |
| best planar captured projected solid angle Π_cap | **3.03 sr** (16.5× NEON's 0.184 sr) |
| of which rays arriving from past infinity | 0.69 sr |
| per-area flux at 300 K, ε = 0.9 | **399 W/m²** (NEON: 24.2 W/m²) |

The CP02 cone itself is certified (0 escapes / 2,117,152 launches; minimum radial-potential margin 0.85; first escapes appear
only when the same cone is widened to 31°). It is simply very conservative. Area, not angle, is the binding constraint at the ISCO.

## C01-3 · A Liouville (étendue) ceiling replaces the free parameter 𝒢δ (N01-C04, N01-C06)

The available area A_avail = 2π r_g² 𝒢δ with 𝒢δ = 1 is unconstrained by physics.
A physical ceiling follows from Liouville's theorem (ν² dA cosθ dΩ invariant along rays) together with I ≤ B(T) in each radiator's
rest frame. For radiators whose captured rays all come from past infinity:

  P_rest ≤ (σT⁴/π) ∫ g² dG_∞ ≤ (σT⁴/π) g²_max G_∞,  with G_∞ = ∫ dΩ A_shadow,

where g is the Killing-to-rest energy ratio of the captured ray.
- Schwarzschild: G_∞ = 4π · 27π r_g² = 108π² r_g² (exact). For static radiators g ≤ 1, so P ≤ 108π σT⁴ r_g².
  At r = 20 this ceiling, times ε = 0.9, reproduces CP01's 4.40×10²⁴ W shell capacity exactly.
- Kerr G_∞/108π² = 0.980 (a = 0.5), 0.923 (a = 0.9), 0.887 (a = 0.998). Two independent methods agree (E02-AB).

Consequences at 300 K, g_max = 1:

| host | NEON capacity (14°, 𝒢δ = 1) | Liouville ceiling, Schwarzschild | Kerr a = 0.998 |
|---|---|---|---|
| Sgr A* (4×10⁶ M☉) | 5.30×10²¹ W | 5.44×10²⁴ W | 4.82×10²⁴ W |
| M87* (6.5×10⁹ M☉) | 1.40×10²⁸ W | 1.44×10³¹ W | 1.27×10³¹ W |
| 10¹¹ M☉ | 3.31×10³⁰ W | 3.40×10³³ W | 3.02×10³³ W |

The necessary condition for 10²⁶ W of 300 K disposal into infinity-connected capture channels with g ≤ 1 is
**M ≳ 1.7×10⁷ M☉** (Schwarzschild), 32× below NEON's own recomputed value.
Sgr A* fails this condition at 300 K; it would need T ≥ 621 K under the ceiling.

**Caveat, now an open question (OQ-01):** at the ISCO, 71% of captured directions are *not* past-infinity-connected.
They are horizon-born rays (in an eternal Kerr spacetime) or ergoregion-confined rays. Radiators inside the photon region
(r ≲ 4 r_g for a = 0.998) can use this extra étendue, and no G_∞ bound covers it. In an astrophysical (collapse-formed) hole
these past-directed rays end on the collapse surface, so the question needs a separate treatment.

## C01-4 · "T_rad,opt < T_c" is unphysical, but the conclusion holds for CP03 parameters (N01-C03)

Minimizing W_tot = W_pump + μ_HK σ_A A(T) over T ≥ T_c gives a corner solution T_opt = T_c unless

  **μ_HK σ_A > F_cap(T_c) / (4η − 1)**   (exact first-order condition; η = fraction of Carnot COP, needs η > 1/4).

With CP03 parameters, μσ_A = 0.02 W/m² against a threshold of 12.1 W/m², so pumping is not beneficial (agrees with NEON's verdict).
A "T_opt < T_c" cannot occur: a radiator colder than the load only increases area. The numerical scan (E02-D) confirms the
criterion at both sides of the threshold (μσ_A = 0.999× and 1.001× critical). With the larger captured solid angle of C01-2,
the threshold rises to ~200 W/m².

## C01-5 · Hot-electron Comptonization does not raise leakage by ~10³ (N01-C05)

NEON multiplies the cold leakage 1.505×10⁻¹⁰ by A = 1 + 4Θ + 16Θ² ≈ 1172 (Θ = 8.43), giving 1.76×10⁻⁷.
This assumes the escape probability per scattering is unchanged. The independent first-order transport (E01-T) samples
Maxwell–Jüttner electrons with Thomson scattering in each electron's rest frame, in the same rain flow and from the same certified aperture.
Results at ṁ₀ = 10⁻⁶ (escaping / launched Killing power; 800 rays × 24×8 nodes × 256 scatterings each):

| flow | cold | Θ = 1.69 (10¹⁰ K) | Θ = 8.43 (5×10¹⁰ K) | Θ = 16.9 (10¹¹ K) |
|---|---|---|---|---|
| radial rain | 1.42×10⁻¹⁰ | 9.0×10⁻¹¹ | **1.18×10⁻⁹** (seed 2: 1.19×10⁻⁹) | 4.74×10⁻⁹ |
| held (static-ZAMO) gas | 6.96×10⁻⁷ | 4.61×10⁻⁵ | **1.09×10⁻³** | 4.36×10⁻³ |

In relativistic infall the hot-electron gain is ×8.3 at 5×10¹⁰ K, not ×1172. NEON's 1.76×10⁻⁷ is ~150× too high.
At 10¹⁰ K leakage even falls below the cold value: the energy gain is outweighed by a 2.6× lower per-scatter escape probability.
In gas that is *not* falling, NEON's estimate is roughly right (×1570). **The threat to containment is loss of infall
(N01-C17, MAD), not electron temperature as such.** The escaping hot-scattered photons are upscattered by ~10³ in energy
(300 K → EUV/soft X-ray), a spectral signature relevant to E05.
Additional correction: 1 + 4Θ + 16Θ² is only an approximation to the exact mean single-scatter gain 1 + (4/3)⟨γ²β²⟩_MJ.
It overestimates by 14% at Θ = 1 and 2.8% at Θ = 8.43 (exact: 18.48 and 1140.0).

## C01-6 · Ballast mass flow is wrong by 10⁶ (N01-C08)

10²⁰ kg/s = 3.16×10²⁷ kg/yr = **1.59×10⁻³ M☉/yr**, not 1,585 M☉/yr.
Against a Sgr A*-scale supply of 10⁻⁸ M☉/yr the excess is 1.6×10⁵, not >10¹¹.
The qualitative verdict survives: ballast is not viable at 10²⁶ W at Sgr A*.
The supply-limited ceiling at Δh = 1 MJ/kg is Ṁ Δh ≈ 6×10¹⁴ W for 10⁻⁸ M☉/yr.

## C01-7 · Synchrotron self-absorption does not "absorb" 300 K waste photons (N01-C14)

At the Wien peak of a 300 K spectrum (1.76×10¹³ Hz), the thermal-synchrotron absorption depth per r_g in the CP03 rain density
(Sgr A*, ṁ₀ = 10⁻⁶) is 10⁻²¹–7×10⁻⁸ for T_e = 5×10¹⁰ K, σ ∈ {0.01, 1}, r ∈ {1.5, 6}.
That is optically thin by at least 7 orders of magnitude.
SSA becomes comparable to or larger than Thomson only at σ ≳ 1 deep in the flow and below ~10¹³ Hz (ratio 5.2 at 10¹³ Hz, r = 1.5, σ = 1).
It is a second interaction channel of the same order as Thomson there, not wholesale absorption, and it is relevant for redshifted photons.
Leung, Gammie & Noble (2011) emissivity fit; Kirchhoff absorption (E02-F).

## C01-8 · NEON's thermal surrogate contradicts CP03 and fails its own 390 K criterion (N01-C15)

Running NEON's two-node model verbatim gives peak T_e = 456.3 K with no response and 400.9 K with the 30 s guard (784 s above 390 K).
CP03 reported 404.6 K and 386.2 K, with 0 s above 390 K for the conservative guard. NEON's script is therefore not a reproduction of CP03.
- Its initial state (380.5, 351.9) K is not the pre-fault steady state (371.7, 343.1) K. This does not affect the peak, since the system relaxes in ≈ 130 s.
- The 15-minute fault is ≈ 7 electronics time constants, so the peak approaches the fault steady state (460.9 K unguarded, 402.2 K guarded).
- Within this model, the 390 K criterion requires keeping ≤ 60% of the load, or backup conductance ≥ 7×10⁴ W/K at 72% load (E06-A scan).
  The first 30 s before the guard acts already add ≈ 9 K, a floor of 380.7 K.
Results are step-size and integrator independent (DOP853 1 s / 0.5 s, Radau; |ΔT| < 10⁻⁶ K).

## C01-9 · Internal inconsistency: CP02 "10,000 sinks route ~5.5×10¹⁶ W" (N01 §3.1)

Under NEON's own capacity formula a 10 M☉ hole routes 3.31×10¹⁰ W, so 10⁴ holes route 3.3×10¹⁴ W, 166× below the CP02 figure that
NEON's §3.1 claims to explain. Either CP02 used a different per-sink capacity or NEON's explanation is not the CP02 mechanism.
Returned to NEON as OQ-07.
