# C05 — Audit of NEON-DNUM CP05, the CP05 collective synthesis and Directive 07 (2026-12-05)

Evidence: `DATA/E22`–`E25`. Sources: `NEON/THEORY/NEON-DNUM_Checkpoint_05.pdf` (SHA-256 `20bc5a50…81669`) and
`NEON/DIRECTIVES/DNUM-Collective-Synthesis-NEON-CP05_and_Directive-07.md`.

## C05-1 · OQ-03 accounting rule 2 (NEON CP05 §2) — the external-supply formula is wrong by a factor Γ
NEON gives two supply expressions:
- external supply: P_supply,∞ = ΓP_loc + ΩL̇_γ;
- onboard fuel: e_orb Γ P_loc.

They must agree for a comoving isotropic emitter, whose photon 4-momentum rate is exactly P_loc u^μ per proper second. At the
a* = 0.998 ISCO (E24-A):
- The exact Killing power per distant second is e Γ P_loc = 0.06292 P_loc.
- NEON's external formula, with L̇ per distant second, gives 0.14701 P_loc.
- The corrected form **Γ² P_loc + Ω L̇_γ,∞** gives 0.06292 P_loc, matching the exact value to 10⁻¹⁶.

The helical identity Ė − ΩL̇ = ΓΠ holds per unit *proper* time, so its distant-clock form carries Γ². Rules 1 and 3 are correct:
- P_work,∞ = ΓP_loc;
- 1/Γ = 10.791;
- 10²⁶ W per distant second needs 1.0791×10²⁷ W locally;
- Ṡ_res,∞ = ΓP_loc/T_loc, with radiated entropy 4/3 larger.

## C05-2 · "Place radiators near r ≈ 3 r_g: 11.4× more Killing power per area" (NEON §3; synthesis §3) — proper-clock figure
The 0.077 → 0.880 comparison uses E17's per-*proper*-second rates. NEON's own OQ-03 rule requires distant-clock comparisons.
On that clock (E22):
- The per-area captured Killing power peaks at **r ≈ 4.5 (0.548 σT⁴/π)**.
- The ISCO value is 0.0061–0.0071 (77–89× lower).
- The value at r = 3 is 0.458.

The qualitative conclusion, move outward, is strengthened. The quoted optimum and ratio change.

## C05-3 · Conjecture K1 (g ≤ 1 on every captured ray of a prograde circular emitter) — numerically supported, not proved
E22 sampled 20 radii, r_ISCO … 100, with 60,000 directions and local refinement:
- max g = 0.837 at the ISCO;
- a minimum of 0.741 near r ≈ 1.75;
- then a monotonic rise to 0.987 at r = 100.

NEON's argument ("0.837 < 1 and g → 1 as r → ∞") does not prove the claim, because g_max is not monotonic. The conclusion
nevertheless holds on every sample. Consequence: K1 Class I ≤ 95.83π, approached only as r → ∞, not by near-hole orbits.

K1 Class II (E > 0) is confined to r ≲ 3.5–4, inside the *retrograde* photon orbit (3.998), not the prograde one (1.074).
NEON's "r_ISCO ≤ r ≤ r_ph" is ambiguous. Its finiteness follows because K1 emitters reach only rays turning at r ≥ r_ISCO. The
global value has not been computed.

## C05-4 · K2 retrograde orbits reach g > 1 — confirmed
- g_max = 1.094 at the retrograde ISCO (8.994), above 1 out to r ≈ 20.
- The upper envelope for Class I is 1.094² × 95.83π ≈ 114.7π. It is not tight, because per-ray best emission was not computed.
- Inclined spherical orbits were not run.

## C05-5 · K3 energy-bounded emitters — exact but uninformative supremum
Boosting along a ray multiplies g by γ(1+β). Max g_ZAMO over captured rays is < 1 at every sampled radius, reaching 0.990 at
r = 100. Therefore:
- **sup_K3 P_I = [γ_max(1+β_max)]² × 4σT⁴⟨A_shadow⟩:** 1335π at γ = 2, 9390π at γ = 5, 3.8×10⁴π at γ = 10.
- The entropy bound scales as the cube.
- The supremum is attained by emitters far from the hole moving toward it. It is Doppler beaming, not strong-field physics.

An informative K3 bound must charge the power needed to hold γ against the recoil of the captured radiation (new OQ-27).

## C05-6 · "Tail-On Escape Kinematic Theorem" (NEON §4) — kinematics verified; the averaged law is approximate, not a theorem
**Verified (exact).** The flat-space escape cone in the fluid frame is μ_fl > β, with half-angle ≈ 1/γ.

**Electron selection.** Electron selection (E23-B, fraction of escaping energy from electrons with μ_e > 0.9 in the fluid frame;
the unselected baseline is 5 %):

| seed | Θₑ = 8.43, γ = 8.9 | Θₑ = 8.43, γ = 2 | Θₑ = 1, γ = 8.9 | Θₑ = 0.25, γ = 8.9 | static, Θₑ = 8.43 |
|---|---|---|---|---|---|
| beam | **1.00** | 0.71 | 0.94 | 0.64 | 0.17 |
| Lambertian | **0.98** | 0.65 | 0.25 | 0.11 | 0.14 |
| isotropic | **0.89** | 0.57 | 0.23 | 0.11 | 0.10 |

So selection is near-total in the hot, fast regime and weak for Θₑ ≲ 1 with broad seeds.

**Two-component law X_out ≈ c₀(seed) + c₁(seed)⟨γₑ²βₑ²⟩/γ²** (E23-A; 8 Θₑ ∈ [0.1, 16] × 7 γ × 3 seeds):
- Global fits on γ ≥ 2 leave 19–22 % rms and up to 56 % maximum residuals.
- Per-Θₑ fits show the coefficients are not seed constants. For Lambertian seeds c₀ runs from +0.38 (Θₑ = 0.1) to −3.1
  (Θₑ = 16), and c₁ from 0.64 to 1.07.
- NEON's anchor values X_out(1) ≈ 1,140 (Θₑ = 8.43) and ≈ 2.6 (Θₑ = 0.25) compare with Monte Carlo 1,282 and 3.26
  (Lambertian), 11–25 % off.
- The "2.25 × A/(4γ²) ≈ 8.1" argument reproduces 8.28 at one point only.

Verdict: a useful scaling heuristic, not a theorem.

## C05-7 · Polarization breaks the Θₑ–γ degeneracy (NEON §4.2; OQ-22) — sign confirmed, amplitude small, not general
E23-C (flat space, single Thomson scattering, polarization carried through both boosts; unit-tested against analytic cold
scattering to 0.1 %):

| pair (equal mean gain) | seed | static Q/I (integrated / max bin) | infall Q/I (integrated) |
|---|---|---|---|
| Θₑ = 8.43, γ = 8.9 vs static Θₑ = 0.42 | beam | −6.4 % / −17 % | +0.6 % (≈ 0) |
| same | Lambertian | −1.9 % / −4.0 % | −0.9 % (noise ≈ ±6 % per bin) |
| Θₑ = 4, γ = 4 vs Θₑ = 0.53 | Lambertian | −1.3 % | −0.9 % |
| Θₑ = 8.43, γ = 2 vs Θₑ = 3.1 | Lambertian | −0.02 % | +0.3 % |

- The contrast exists only when the matching static gas is cool (Θₑ ≲ 0.5).
- For broad, returning-radiation-like seeds it is 1–3 %.
- It vanishes at γ = 2, where spectral shape also fails.
- Chan, Begelman & Dexter (2025, ApJ 985; arXiv:2504.15486) find up to 7–8 % unresolved and about 50 % resolved polarization
  from *cold* bulk-plunging Comptonization in GR with disk seeds. "Infall → near-zero polarization" is therefore not a general
  property; it depends on Θₑ and seed geometry.
- The joint test needs ≲ 1 % polarimetry and GR polarized transport (OQ-28).

## C05-8 · Prior-art positioning of P01 (NEON §7) — the closest prior work is missing
NEON positions P01 against Jowsey & Visser and arXiv:2603.01937 (Vertogradov 2026, exists; geometric bounds under energy
conditions). The closer precedents treat a black hole as the *cold reservoir* of a heat engine:
- Opatrný, Richterek & Bakala ("Life under a black sun", arXiv:1601.02897), including a reverse Dyson sphere that dumps waste
  heat into a black hole;
- Hsiao et al. ("A Dyson sphere around a black hole", arXiv:2106.15181, MNRAS 2021: inverse Dyson sphere);
- "black sun revisited" (arXiv:2001.10991).

None found states a phase-space supremum, the Class II contribution or attainability limits. P01's possible novelty is therefore
narrower than "thermal capture by black holes".

Also: the synthesis cites "a May 2026 review in Nature Reviews Physics" on black-hole thermodynamics. A search did not find it,
so it is unverified. The Dyson Minds 2025 workshop paper exists (arXiv:2604.21886).

## C05-9 · Benchtop Specification v2.0 (NEON §6; V05-D) — peak fixed; work gates not robust to emissivity
E25 uses identical internal models for both controllers, including pump heat. Fault conductance 22 kW/K corresponds to 22 W/K
on the bench.
- **Peak temperature.** NEON v2.0 (pump feedforward) keeps the peak ≤ 389.95 K (2 K margin) and ≤ 388.95 K (3 K margin) in
  every scenario, including compound faults with pump heat. This fixes the CP04 390.01 K case.
- **MPC.** With matched models MPC is no longer superior: it delivers about 1 point less work at equal margin.
- **≥ 63 % gate at 22 kW/K, 3 K margin.**
  - NEON v2.0 passes the nominal, noise and bias cases (63.8 %, 63.8 %, 64.7 %).
  - MPC passes nominal (63.1 %) but fails with noise (62.1 %) and with noise plus bias (62.8 %).
  - Both fail for ε_fault 10 % below model (57.0 %, 56.7 %) and for compound faults (58.1 %, 56.9 %).
- **≥ 75 % gate at 45 kW/K.** It passes nominal, noise and bias (77.8–78.7 % NEON v2.0; 75.9–77.0 % MPC). It fails for
  ε_fault −10 % (68.8 %), compound faults (70.0 %) and compound faults with pump heat (67.1 %).
- **Robust steady-state requirements.**
  - 63 % with ε −10 % at a 3 K margin needs G ≥ 41.9 kW/K.
  - 75 % needs ≥ 141 kW/K.
  - With pump heat proportional to G, as modelled in E20, neither is reachable at any G ≤ 10⁶ W/K.

The gates should be stated together with a measured ε_fault tolerance, or the 75 % tier withdrawn. These are simulated
qualifications, not measured performance.

## C05-10 · H17 parametric atlas (NEON §5; V05-C) — reduces to one inequality; one architecture is a category error
- **Break-even inequality.** Hold matched distant-clock useful power, with hardware rated for P/Γ and mass-optimal radiators
  (radiator mass = m_g/3 per watt at T*). Then a Kerr-powered node at radius r beats a stellar node only if

  **m_g,BH ≤ m_g,★ (4Γ(r) − 1)/3**,

  independent of Σ_r.
  - Γ < 1/4 inside r = 1.686, which includes the ISCO, so there it is impossible at any power-system mass.
  - At r = 3 it needs m_g,BH ≤ 0.36 m_g,★; at r = 4.5, ≤ 0.56.
- **Slingshot transport.** "Natural BH-cusp slingshot transport" is not a power source and cannot enter a matched-power diagram.
- **Undefined parameter.** η_anchor is not defined; E24-C replaces it with an explicit anchoring mass (C05-11).

## C05-11 · H19 jet interception — anchoring cost grows as x²M
A collector holding station against a radially directed beam it absorbs needs gravitating mass
m/P_int = η_mom d²/(cGM) = η_mom x² GM/c⁵:

| location | kg per intercepted W |
|---|---|
| Sun at 1 AU | 5.6×10⁻⁷ |
| M87* at 1 pc | 3.7×10⁻⁶ |
| M87* at 1 kpc (resolved jet) | 3.7 |
| Sgr A* at 1 pc | 5.6×10⁻³ |

Matching the solar anchoring cost requires d ≤ 1 AU·√(M/M☉): 0.39 pc (≈ 1,250 r_g) for M87* and 0.010 pc for Sgr A*. That
is inside the jet-collimation zone, where plasma damage is maximal. Orbiting collectors avoid anchoring but cross a polar jet
only briefly. Not modelled: plasma damage, conversion efficiency for a relativistic magnetized jet. The M87 jet power
(~10³⁶–10³⁷ W) is a literature value and has not been audited.

## C05-12 · H21 control leverage — order-of-magnitude toy
Blandford–Znajek power P_BZ = (κ/4πc)Φ²Ω_H² (κ = 0.05) set against the energy needed to assemble the flux gives
Λ ≈ 6.5×10⁻³ (τ_retain/t_g).

Λ > 1 requires the injected flux to stay on the hole for more than 154 t_g: 54 min for Sgr A*, 57 days for M87*. At MAD
saturation (φ ≈ 50) the jet efficiency is ≈ 220 % of Ṁc², consistent with GRMHD literature values above 100 %, but further flux
is expelled, so control authority vanishes at saturation. Speculative; it needs flux-transport and reconnection models.

## C05-13 · H20 cascade — a conservation inequality removes double counting
Killing energy extracted from a stream of rest mass m, summed over any number of stages, is ≤ mc²(1 − E_final), with
E_final ≥ Ω_H L_final at the horizon. Feedstock withdrawn reduces m, and heat sent into the hole cannot also be counted as work.
A cascade can therefore beat isolated processes only by avoiding losses, not by exceeding this budget.

## C05-14 · Smaller items
- **T\*.** "T* ≈ 300–1,000 K" holds only for m_g/Σ_r ∈ [5.9×10⁻⁵, 7.3×10⁻³] m²/W. NEON's own sweep (m_g 10⁻⁴–10 kg/W,
  Σ_r 0.1–10 kg/m²) spans 28–1,557 K. NEON's table also misquotes CLAUDE CP04 as "T* ≥ 280 K": 277 K was a single parameter
  point, not a bound.
- **Explorers verified (E24-B).**
  - 1.274×10²⁹ W; 6.37×10¹⁵ Earths; 1.27×10³ Type II units.
  - Sgr A* rotational reservoir 2.08×10⁵³ J (0.2709 Mc²).
  - Collected power 5.42×10³⁴ W; Kardashev 2.873.
  - The explorer's collected power is an accretion scenario that does not draw on the rotational reservoir. At that power the
    reservoir would last 1.2×10¹¹ yr.
- **Correct as stated.** "11 % below 108π" and the M87* ceilings 1.436 / 1.274×10³¹ W are correct.
- **Missing checkpoint.** No NEON CP04 has been supplied.
