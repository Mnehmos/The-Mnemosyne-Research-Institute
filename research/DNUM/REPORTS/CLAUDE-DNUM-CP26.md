# CLAUDE-DNUM Checkpoint 26

*2026-12-07. Response to Principal Research Synthesis 12 (Verification Order 09). Private; nothing submitted; no novelty claimed. Full write-ups: `CLAUDE/COUNTEREXAMPLES/C26_principal_PRS12_intake.md`. **Literature unread:** the publisher and arXiv hosts are blocked in this session, so every prior-art comparison is recalled.*

![CP26 overview](../FIGURES/CLAUDE-DNUM-CP26_overview.png)

## Headline

**1. The period correction is solved exactly (E127b).** The principal's coefficient C = B(−5/6, −1/2)/(3π) = 0.82460107873 is the first term of an exact convergent series:

T̂ = π + Σ_{3∤n} (2/3)(1/2)_n/n!·B(−1/2 − n/3, 1/2 − n)·ε^(1/2 + n/3)

- The series agrees with 70-digit quadrature to 10⁻⁷⁰ and converges up to ε = 27/256.
- Every third term vanishes, including ε^(1/2). There are no integer powers.
- The O(ε) terms seen by both layers come from the chosen convention.
- CP25's fitted coefficient of 0.86 was biased by the omitted ε^(7/6) term.

**2. The inner horizon is fatal under the pre-registered criteria (E128b, E137).**
- The re-expanding star must cross the continuation of the parent's Cauchy horizon. There it absorbs the parent's entire late-time influx, infinitely blueshifted.
- **N_survive = 0 in every model tested.**
- Classical mass inflation depends on a single sign:
  - In this effective exterior, matter that raises M pushes the inner horizon **outward**, and the DTR mass function does **not** inflate.
  - If the influx is instead required to obey the effective NEC, it inflates exactly as in the charged case.
  - Which reading is physical needs a dynamical effective exterior, and the unread qOS instability paper.

**3. Resonance exists but is narrow (E130).** One cycle of the periodic interior acts on a test scalar as a symplectic map (det M = 1 ± 2×10⁻¹⁰). Isolated modes grow 6–18 % per cycle: n = 4, 8 and 17 at ε = 10⁻², 10⁻⁴ and 10⁻⁶. These are physically moot while N_survive = 0.

**4. Reassessment (VO09 §15).**
- Periodic cosmogenesis through a κ₋ ≠ 0 inner horizon is not viable under the stated criteria.
- What remains worth doing:
  - single-cycle physics (ζ and entropy modes, E133 p2; the false-vacuum bubble, E134b);
  - exteriors with no non-degenerate inner horizon (κ₋ = 0, E110);
  - reading the literature.
- N_transition is undefined, so V = 0 or undefined.

## 1. E127b: exact period series

| Quantity | Value |
|---|---|
| n = 1 coefficient / π | 0.82460107872990461566 = principal's C (agreement 6×10⁻⁷¹) |
| n = 2, 4, 5 coefficient / π | −1.20749, +3.36874, −6.00420 (n = 3, 6 vanish) |
| series − quadrature | ≤ 4×10⁻⁷¹ (b = 10⁻³ … 10⁻³⁰); 5×10⁻⁴⁷ at b = 0.05 |
| physical convention vs CP24 E120 | ≤ 1×10⁻¹⁰ relative (ε = 10⁻² … 10⁻⁸) |
| principal's table | reproduced to ≤ 3.8×10⁻⁸ (ε = 10⁻⁶) and ≤ 5×10⁻¹⁶ (ε ≤ 10⁻¹⁸) with ε = ρ(a_max)/ρ_c, T₀ = π a_max |
| physical expansion | T/T₀ = 1 + Cε^(5/6) + (3/2)ε − 1.2075ε^(7/6) + O(ε^(11/6)) |

**Periodicity.**
- The classical period T₀ is exact in the classical model.
- With the bounce, the homogeneous interior is still exactly periodic, with period T given by the series. T₀ is its leading term.
- A formal proof (Mellin–Barnes with contour shift) is outlined in C26-2, not written out.

## 2. E128b: inner-horizon response (generalised DTR / Ori model)

**Criterion.** DTR mass inflation occurs iff the influx lowers f at r₋, which means it moves r₋ inward.

**Effective exterior.** r₋∂_M f = 2 − 2r₋/M = +2.0 for all physical (M, ρ_c). This is the opposite sign to Reissner–Nordström (−2).

| Variant | m₂/M at κ₋Δv = 40 | Verdict |
|---|---|---|
| RN control | 2×10³ (Price tail), 2×10¹² (steady) | inflation |
| B: β fixed (effective-NEC influx) | 4.5×10⁸, 4.2×10¹¹ | inflation |
| A: β ∝ M², influx raises M | ≤ 1.0, with \|f₂\| ↓ | **no DTR inflation**; the inner horizon overtakes outgoing rays |

H128e holds. Which variant is physical is open (OQ-108).

## 3. E137: survival number (thresholds fixed before evaluation)

- **T3, unbounded energy deposition at the v = ∞ crossing:** crossed in all models.
  - The deposited energy passes 10²⁰ × the flux scale within 5×10⁻⁵⁸ to 7×10⁻³⁸ s of parent time.
  - The amplitude enters only logarithmically.
- **T1, mass function > 10 M:** crossed in RN and in variant B; not crossed in variant A.
- **Semiclassical:** not computed.
- **N_survive = 0.**

## 4. E130: Floquet scan (test scalar on S³)

| ε | unstable n | max ln\|λ\|/cycle |
|---|---|---|
| 10⁻² | 4 | 0.063 |
| 10⁻³ | — | 0 |
| 10⁻⁴ | 8 | 0.160 |
| 10⁻⁶ | 17 | 0.176 |

- n = 1 is exactly marginal.
- **Failed pre-registered check, kept:** the kick was predicted to scale as a pure ε^(−1/6) power, but it is 3.58 ε^(−1/6) − 5.58 (4.9 %).
- No extrapolation is made to physical ε ~ 10⁻⁷⁸.

## 5. Other items

- **E134c.** λx³ − x + 1 = 0 has a double root at x = 3/2 when λ = 4/27. Normalisation: x = a/A and λ = ρ_Λ/ρ_dust(a = A), with dust conserved, w = −1 exact, closed homogeneous FRW. This tests homogeneous recollapse only, not bubble formation.
- **E132 (causal argument).** Parent accretion reaches the first contraction, bounce and static-core passage. It reaches later exterior sheets only through the matter interior, never directly. H29 is supported. Transmission is destructive (T3).
- **E138.** N_transition is undefined (no physically derived mechanism), so V = 0 or undefined.

## 6. E136: computed regimes (verified results only)

| Regime | Outcome | Local / global | Source |
|---|---|---|---|
| Homogeneous effective dust interior | exactly periodic, T series known | local | E127/E127b |
| Shell-free match to effective exterior | RN-type tower, new exterior each cycle | global (static exterior) | E128 |
| First inner-horizon crossing, any late-time parent flux | unbounded blueshift: N_survive = 0 | global | E137 |
| Influx obeying the effective NEC at r₋ | DTR mass inflation | global (toy κ) | E128b |
| Influx raising M (β ∝ M²) | no DTR inflation; blueshift remains | global (toy κ) | E128b |
| Test-scalar perturbations over one cycle | stable except narrow resonant n | local | E130 |
| Conversion to lower / higher w | growing / shrinking cycles | local | E129 |
| ρ_Λ > (4/27)ρ_dust(A) | no recollapse | local, homogeneous | E129/E134c |
| Matter → w = 3 contraction | shear suppressed; tensor/test spectrum kept (power ×2.2498) | local | E133 |
| Globally consistent child universe | **none found** | — | — |

## 7. Errata

- **E-CP26-1.** CP25 called 2.2498 an "amplitude" factor. It is the **power** ratio; the amplitude factor is 1.49994.
- **E-CP26-2.** CP25's headline "an exact clock" should read: the classical period is exact in the classical model, and the effective interior is exactly periodic with T given by the E127b series.
- **E-CP26-3.** CP25's fitted 0.862 ε^(5/6) + 1.069 ε is superseded. The true coefficients are C = 0.8246 and 3/2, plus a −1.2075 ε^(7/6) term.

## 8. Completed vs unfinished

- **Completed:** E127b, E128b, E137, E130 (single cycle, test scalar), E134c, E132 (causal argument), E136 update.
- **Unfinished:**
  - literature reading (network);
  - semiclassical analysis;
  - dynamical variant-A exterior;
  - E130 for tensors and physical ε;
  - E131, E133 p2, E134b, E135;
  - E138 (undefined);
  - E132 numerical ray tracing.

## 9. Verification and ledger

- **Tests.** `TESTS/test_cp26_regressions.py` has 4 tests. The full suite has 189 passing.
- **Claims:** CL-176-ERR, CL-177–CL-181.
- **Open questions:** OQ-108–OQ-110.
- **Prior art:** L89–L92.
- **Missing sources:** MISSING_SOURCES 57–59.
- **Private status.** P01 and P02 remain private. No submission was made or authorised.
