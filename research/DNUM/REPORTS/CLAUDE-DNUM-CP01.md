# CLAUDE-DNUM Checkpoint 01
## Independent verification of DNUM CP01–CP03 and NEON-DNUM CP01

**Date:** 2026-12-04 · **Role:** CLAUDE-DNUM, the computational verification layer · **Status:** all results below were executed in this
session. Nothing is carried over from the historical archive unless it is marked *historical*.

![overview](../FIGURES/CLAUDE-DNUM-CP01_overview.png)

---

## 0. Summary

1. **Historical vacuum transport survives independent reconstruction.** A new Kerr code (vectorized radial-root classifier,
   cross-checked against direct Mino-time integration on 2000/2000 rays and against exact Schwarzschild escape cones to 2×10⁻⁶)
   reproduces the CP01 escape and power fractions, the inward-Lambert fractions and the certified 14° aperture.
2. **The polar blind zones are exact, not merely sufficient.** The CP01/CP02 caps (40.8305° for inward emission at r ≤ r_ISCO,
   37.3388° at r ≤ r_ISCO + 0.08) are suprema attained by rays turning tangentially at the emission radius.
3. **Cold-infall containment reproduces with a different method.** First-order (O(τ)) path quadrature gives static-gas leakage of
   6.96×10⁻⁷ and radial-rain leakage of 1.42–1.50×10⁻¹⁰, matching CP03's 6.96×10⁻⁷ and (1.505±0.034)×10⁻¹⁰.
4. **NEON's Comptonization threat is refuted for infalling gas and confirmed for held gas.** At T_e = 5×10¹⁰ K, rain leakage rises only
   to 1.18×10⁻⁹ (×8), not to NEON's 1.76×10⁻⁷ (×1172). The same electrons in gas *without* infall leak 1.09×10⁻³.
   **The velocity field, not electron temperature, controls containment.**
5. **NEON's Theorem 1 fails on arithmetic and on premise.** NEON's own script returns M_crit = 5.49×10⁸ M☉, not 1.7×10⁸. The 14° cone is
   not limiting (the ISCO admits a 74.8° all-capture cap and 16.5× the captured étendue). Its free area parameter is replaced by a
   **Liouville capture ceiling** P ≤ (σT⁴/π) g²_max G_∞, giving the necessary condition M ≳ 1.7×10⁷ M☉ for 10²⁶ W at 300 K through
   infinity-connected channels. Most captured directions at the ISCO (71%) are *not* infinity-connected; their throughput is open (OQ-01).
6. **Further NEON corrections.**
   - Ballast mass flow is off by 10⁶.
   - "T_rad,opt < T_c" is replaced by an exact pumping criterion.
   - Synchrotron self-absorption of 300 K photons is optically thin (τ ≤ 7×10⁻⁸ per r_g).
   - NEON's thermal surrogate disagrees with CP03 and fails its own 390 K criterion.
7. **Maxwell-ring boundary confirmed.** μ_crit N³ → 2.2990, with finite-N coefficients up to 2.45 at N = 7.

## 1. Workspace and provenance

`research/DNUM/` follows the directive layout.
- Historical PDFs and the CP02 results figure are preserved read-only, with SHA-256 sums (`HISTORICAL/SHA256SUMS`) and extracted text.
- NEON CP01 is archived as received. Its display equations were lost in transmission and are marked as such.
- NEON's §8 script is preserved byte-for-byte (SHA-256 `bfc80dd3…`) and its execution log kept.
- NEON-CP00 and all historical code and data archives were **not supplied**. Every historical number is therefore tested by
  independent reconstruction, never by replay.

## 2. Experiment 01 — Relativistic radiation transport

### 2.1 Vacuum (E01-A…H)

| quantity (a = 0.998, prograde ISCO, emitter frame) | CLAUDE-DNUM | historical |
|---|---|---|
| r_ISCO, dτ/dt | 1.2369707, 0.0926703 (exact) | 1.23697, 0.09267 |
| isotropic escape (2 seeds × 2²²) | 58.79 / 58.81 % (±0.02) | 58.80 % |
| power to ∞ per distant second | 5.848 / 5.850 % (±0.003) | 5.850 % |
| mean escaping energy shift | 1.0733 | 1.0735 |
| inward Lambert: photons / power | 43.49 % / 4.738 % | 43.5 % / 4.737 % |
| a = 0.999999 isotropic: photons / power | 54.97 % / 0.4129 % | 55.014 % / 0.4131 % |
| polar cap, inward at r ≤ r_ISCO | **40.830500°** (supremum, attained) | 40.8305° (sufficient) |
| polar cap, inward at r ≤ r_ISCO + 0.08 | **37.338821°** (supremum, attained) | 37.3388° (sufficient) |
| 14°/22° aperture escapes | 0 / 2,117,152; radial margin 0.850 | 0 (certificate) |

Controls: deterministic Schwarzschild escape cones at r = 2.1…20 (|Δ| ≤ 2.4×10⁻⁶); 2000 rays classified by roots and by DOP853
integration with 100% agreement (first-integral residual ≤ 4×10⁻⁶); 2830 escaping inward rays integrated to r = 10⁴, all landing outside
the polar caps. Anomalies: 3 of 8.4×10⁶ rays had near-degenerate roots on both sides of r₀. They are reported and are statistically irrelevant.

**Capture geometry (new, E01-H).** At the ISCO, in the orbiting frame:
- 41.2% of directions are captured.
- The largest all-capture cap has a 74.8° half-angle, against the 14° of CP02.
- A planar radiator with the best normal sees Π_cap = 3.03 sr of captured projected solid angle, against π sin²14° = 0.184 sr.

Only 0.69 sr of that comes from rays connected to past infinity. The rest are horizon-born or E ≤ 0 rays, which exist only inside the
photon region (the split disappears at r ≥ 4).

### 2.2 Scattering transport (E01-T)

The method is independent of the CP02/CP03 Monte Carlo:
- Integrate each launched (vacuum-captured) ray.
- Accumulate dτ = nσ_T(−k·u)dλ with the CP03 continuity density.
- At Gauss nodes, Monte-Carlo the scattering outcomes through the escape classifier.

The result is exact to first order in τ (τ ≈ 3×10⁻⁷ here). Hot electrons are drawn from Maxwell–Jüttner with the collision-rate weighting,
and Thomson scattering is applied in each electron's rest frame. Unit control: mean single-scatter gain equals the exact
1 + (4/3)⟨γ²β²⟩ at Θ ∈ {0.01…17}, |z| ≤ 1.07.

| ṁ₀ = 10⁻⁶ | cold | Θ = 1.69 | Θ = 8.43 | Θ = 16.9 |
|---|---|---|---|---|
| radial rain | (1.42±0.06)×10⁻¹⁰ [seed 2: 1.50] | 9.0×10⁻¹¹ | 1.18×10⁻⁹ [1.19] | 4.74×10⁻⁹ |
| static-ZAMO gas | (6.96±0.02)×10⁻⁷ | 4.61×10⁻⁵ | 1.09×10⁻³ | 4.36×10⁻³ |

Controls:
- Quadrature: 48 vs 24 panels, change < 0.2%.
- Horizon cutoff: rain is insensitive; static varies 5.62 → 7.07 ×10⁻⁷ for h = 10⁻² → 10⁻⁴.
- Emission law: uniform vs Lambertian, < 0.4%.
- Seeds: 2.
- Polar-accessible upper bound (rays whose polar motion can reach the caps): 5×10⁻¹³ of launched power, cold rain.

Interpretation:
- The relativistic inflow suppresses leakage by ~4,900× cold and ~9×10⁵× at Θ = 8.43.
- Comptonization mainly *reshapes the spectrum*: escaping photons are boosted from 300 K to EUV/soft-X-ray energies.
- Gas held against infall, as in magnetically arrested states, destroys containment at hot temperatures.

## 3. Experiment 02 — Entropy transport and aperture throughput

- **Liouville capture ceiling (CL-03).** ν² dA cosθ dΩ is invariant along rays, and I ≤ B(T) holds in each radiator's rest frame. So the rest-frame
  power a thermal radiator puts into captured rays that originate at past infinity obeys P ≤ (σT⁴/π)∫g² dG_∞, with G_∞ = ∫dΩ A_shadow.
  - Schwarzschild: G_∞ = 108π² r_g², so P ≤ 108π σT⁴ r_g² for static radiators. At r = 20 this reproduces CP01's 4.40×10²⁴ W exactly
    (with ε = 0.9).
  - Kerr: G_∞/108π² = 0.980, 0.923, 0.887 for a = 0.5, 0.9, 0.998 (analytic critical curve vs impact-plane MC, 12 checks, |z| ≤ 1.25).
  - At 300 K and g ≤ 1: Sgr A* ≤ 5.4×10²⁴ W; M87* ≤ 1.4×10³¹ W; 10¹¹ M☉ ≤ 3.4×10³³ W.
  - 10²⁶ W at 300 K needs M ≳ 1.7×10⁷ M☉, or T ≥ 621 K at Sgr A*.
- **Heat-pump optimality (CL-04).** T_opt = T_c unless μ_HK σ_A > F_cap(T_c)/(4η−1). For CP03 parameters the threshold is 12.1 W/m²
  against an actual 0.02 W/m², so no pumping.
- **Arithmetic audit.** Every CP01/CP03 thermodynamic number reproduces, except a recurring unexplained ~5% factor (OQ-09).
  NEON's ballast figure is wrong by 10⁶.
- **SSA.** Optically thin for 300 K photons. It can rival Thomson as an *interaction* channel only for strongly magnetized gas (σ ≳ 1)
  deep in the flow (C01-7).

## 4. Experiment 03 — Gravitational infrastructure (rings)

The exact (N+1)-body Jacobian in the rotating frame, with eigenvalue bisection, gives:

| N | 6 | 7 | 8 | 10 | 12 | 20 | 50 | 100 | 200 |
|---|---|---|---|---|---|---|---|---|---|
| μ_crit N³ | unstable | 2.453 | 2.412 | 2.375 | 2.354 | 2.321 | 2.303 | 2.2999 | 2.2990 |

Nonlinear 40-orbit integrations (ΔE/E ≤ 5×10⁻⁷): N = 12 at 0.5 μ_crit stays within 7×10⁻⁶ of the ring; 2 μ_crit disrupts; CP01's
12 × 10 M☉ / 4×10⁶ M☉ ring is stable. Relativistic (1PN), radiation-reaction and 3D cusp dynamics are not yet done.

## 5. Experiments 04–06

- **E04** (architecture comparison) was not executed. The CP02/CP03 lifecycle grids are not archived, and a matched-workload metric
  must be defined first (OQ-06). Results in §2–3 change two of its inputs: aperture flux (up to 16.5×) and the hot-inflow leakage model.
- **E05** (EHT injection) was not executed this checkpoint.
- **E06**: NEON's two-node 0.5 AU model peaks at 456.3 K unguarded and 400.9 K with the 30 s guard, so it fails 390 K for 784 s.
  This contradicts CP03's 386.2 K. In NEON's model the 30 s latency alone adds ≈ 9 K. Holding 390 K requires keeping ≤ 60% of the load, or
  backup conductance ≥ 7×10⁴ W/K. These are design-relevant numbers for the Stage-1 ground testbed: **measure the electronics thermal
  capacitance and the response latency first.**

## 6. What this checkpoint does *not* establish

- Leakage values are O(τ) single-scattering results for prescribed, pressureless flows. They are not GRMHD.
- The Liouville ceiling is rigorous only for infinity-connected channels with known g_max.
- No observational, technological or population claim is made. The objective is physical truth; several NEON claims fail, and two
  historical "sufficient" bounds turn out to be exact.

## 7. Questions returned to NEON

See `SHARED/OPEN_QUESTIONS.md`. The priorities are:
- OQ-01: étendue of horizon-born capture channels.
- OQ-05: containment versus held-gas fraction in MAD flows.
- OQ-06: a matched-workload metric.
- OQ-07: the CP02 sink-capacity inconsistency.

## 8. Reproduction

See `CHECKPOINTS/CLAUDE-DNUM-CP01.md`.
