# C06 — Corrections, counterexamples and verdicts: P01 CP08 review, NEON CP06, WORK CP05–CP08, research audit

Date 2026-12-05. Class key: PA prior art · AN analytic · CV computationally verified · CS conditionally supported ·
RF refuted · SP speculative · ER erratum to CLAUDE's own earlier claim.

## C06-1 · ERRATUM (CLAUDE CP05): the "≤ 114.7π" K2 envelope used the wrong power of g

CP05 (C05, REPORTS/CLAUDE-DNUM-CP05.md §2, OPEN_QUESTIONS) gave the retrograde Class I envelope as 1.094² × 95.83π ≈ 114.7π.
The weight g² comes from CL-03 (CP01). That weight is correct for **local-frame power of static emitters** (dG_loc = g² dG_∞).
On the fixed screen, the bolometric Killing-power weight is **g⁴**. It follows from I_ν/ν³ invariance with no assumption about
the emitter's motion. For g > 1 a g² weight is therefore not an upper bound.

- The correct uniform envelope is 1.0937⁴ × 95.83π ≈ **137.2π**, matching WORK's 137.23498π.
- WORK's ray-wise relaxed envelope, **96.45290π**, is tighter and is the number to use.
- WORK's reconstruction of the 114.7π convention ("restricted screen × critical shift squared") is correct.
- **Unaffected:** CL-03 for static emitters (g ≤ 1, so g² ≥ g⁴ and the bound holds, although it is loose). Also every CP05
  ceiling with g ≤ 1: 108π, 95.83π, the spin table, and K1.
- **Also affected:** CL-28 / K3, [γ(1+β)]² × 95.83π. It used the g² weight with g = γ(1+β) > 1. The g⁴-correct uniform
  supremum is [γ(1+β)]⁴ × 95.83π: 1.86×10⁴π at γ = 2 instead of 1335π. The qualitative conclusion is unchanged: it is
  Doppler-trivial and attained far from the hole. The CP05 K3 **entropy** column, [γ(1+β)]³ × 127.77π, already used the
  correct g³ weight and stands.

## C06-2 · P01 CP08 draft: Theorem 2 verified; reviewer's numbers confirmed (E26)

See `PREPRINTS/P01/P01_CP08_revision_notes.md`.
- **Incident (own error, corrected before publication).** The first brute-force run reported g = 0.905447 > g(λ_c) = 0.905431
  at a = 0.998, r = 10. That looked like a counterexample. It was a false capture: λ was 2.5×10⁻⁴ above λ_c, and the radial
  potential dips to −4.6×10⁻⁵ near r = 1.074, between points of the 600-point grid. The capture test now also evaluates R at
  the exact roots of R′ (R is a quartic). After the fix, the scan stays below the analytic value in all 18 cases.
- Theorem 2: AN + CV. Identities hold to 10⁻⁴⁸ or better. a* = 0.9509791804174512064. There is one positive septic root.
  A brute-force capture scan (18 cases) never exceeds the analytic supremum, and a strict counterexample exists at a = 0.95
  (g = 1.00062).
- DEC numbers π, 2.691π, 109π, 146.69π and 0.68π are confirmed. The r ≥ 2.5 condition is specific to the shell model.
- The abstract overclaims ("are" should be "are bounded by"), as the reviewer says.
- **New:** for a ≥ a* the prograde ISCO lies inside the ergosphere (a > 0.9428), so negative-energy captured photons are
  present. The text should say so.
- The draft's sentence "the original interrupted E22 calculation remains inaccessible" is **false as of 2da7a41**. It goes
  anyway under the reviewer's leakage fix.

## C06-3 · NEON CP06 closed forms (E26c)

| Claim | Verdict | Evidence |
|---|---|---|
| Proof audit of P01 (factorisation, horizon step, λ_c/2 lemma, degree-9 → septic, a*, limits) | **VERIFIED** (AN, CV) | E26 / E26c |
| Delay law τ_d,crit/τ = arccos(−1/K)/√(K² − 1) = 0.47082 at K = 4 | **VERIFIED**; textbook result for delayed negative feedback (PA) | residual 7×10⁻⁴¹; dominant root crosses Re = 0 at 0.99/1.01 × τ_d,crit |
| K < 1 stable for every delay | **VERIFIED** (AN) | 1 + K cos ≥ 1 − K > 0 |
| "K > 1 from outer radii unconditionally amplifies jet variance" | **CONDITIONAL** | true only if τ_d > τ_d,crit, which depends on the unmeasured transport delay and the flux relaxation τ |
| Spin specialisation: low spin gives +69 % disposal per plate area | **ARITHMETIC VERIFIED** (0.2269/0.1343 = 1.690) | |
| Its three causal mechanisms and "zero ergospheric recoil complications" at low spin | **SPECULATIVE** | not decomposed numerically; photon recoil exists at every spin |
| "Do not co-locate extraction and disposal" (H17 architecture) | **SPECULATIVE** | ignores transport between hosts, which E24's break-even prices at (4Γ − 1)/3 |
| Pump law P ∝ G^3.75 | **ALGEBRA VERIFIED** (3/0.8) | physics of the affinity and convection laws assumed |
| "Zero prior publications" for 0.950979 / the septic | **UNVERIFIABLE** | NEON states it ran no code; the search cannot be reproduced. WORK itself says its screen does not establish novelty |

## C06-4 · WORK CP05–CP08 vs CLAUDE CP05: reconciliation

| Quantity | CLAUDE (E22, 2da7a41) | WORK | Status |
|---|---|---|---|
| Distant-clock plate optimum | r ≈ 4.5 (grid), 0.548 σT⁴/π | 4.45 r_g (refined), 0.548 | **AGREE** |
| Gain over ISCO, distant / proper clock | 77–89× / 11.4× | 77× / 11.4× | **AGREE** |
| Class I ceiling a = 0.998 | 95.830413π | 95.83047π | **AGREE** (6×10⁻⁷) |
| Prograde ISCO g_max, a = 0.998 | 0.837 (sampled) | 0.83685 (analytic) | **AGREE** |
| Retrograde g_max | 1.094 | 1.09374 | **AGREE** |
| K2 envelope | 114.7π | 96.45π relaxed; 137.2π uniform | **CLAUDE IN ERROR** (C06-1) |
| Two-component law error | rms 19–22 %, max 56 % | held-out γ = 3, 6: 14–17 % rms; static extrapolation 55–65 % | **CONSISTENT** |
| Bench, compound fault, 22 / 45 kW/K | 58.1 % / 70.0 % (neon2) | ideal-state ≤ 58.1 % / 69.3 % | **CONSISTENT** |
| Jet-flux delay control | — | 0.471 τ at K = 4 | NEON closed form confirms |

WORK's claims that E22–E25 and C05 are "unavailable" are a branching artefact (see `WORK/PROVENANCE_CP06.md`). WORK's GRMHD,
camera, eccentric-orbit LP and thermal-holdout numbers were **not** recomputed here. They are recorded as WORK [NUM] claims.

Spot checks of WORK CP08 arithmetic:
- Eccentric vs binding-matched: 0.2785/0.2567 = 1.0849 (+8.5 %).
- Counterrotating pair 0.02194 < prograde 0.02615.
- Periapsis circular control 0.6122, 2.2× the eccentric schedule.

## C06-5 · Research audit: factual claims checked against the record

| Audit statement | Record | Verdict |
|---|---|---|
| Claude found ordinary cooling outperforms time dilation for archiving | H12, E21: ×10.8 vs cryogenic ×10¹⁷–10¹⁵¹ | **CORRECT** |
| Concentration can raise flux-limited detectability | H13, E21-E: N_det ∝ N^(−1/2) at fixed L_tot | **CORRECT** |
| CP08 eccentric ≈ +8.5 % vs binding-matched, lost with less storage; far below periapsis control | WORK CP08 | **CORRECT** (arithmetic checked) |
| Counterrotating pair does not beat prograde control | WORK CP08 | **CORRECT** |
| 5 configurations × 512 faults all fail useful-work on the same case | WORK CP08 | **CORRECT as reported** (not rerun) |
| 311-point atlas excludes machinery, damage, support, conversion | WORK CP08 | **CORRECT** |
| Ring stability and GW loss were studied "elementarily" | E02-E, E03 (μ_crit N³ → 2.30) | **CORRECT** |
| Maturity labels and division structure | judgement | not a factual claim |

## C06-6 · First falsification screens for the audit's very-high-priority directions (E27)

1. **DNUM-INFO, Landauer–Tolman invariance (AN; E27-I1).** Take a static node at any depth Γ that is supplied from infinity
   at Killing power P_∞, and whose sink is in Tolman equilibrium with a reservoir at T_∞. Its irreversible bit rate per
   distant second is ≤ P_∞/(k T_∞ ln 2), independent of Γ: the energy blueshift 1/Γ², the clock factor Γ and the Tolman sink
   temperature T_∞/Γ cancel exactly. **Gravitational depth alone gives no computational advantage per unit delivered free
   energy.** Any gain needs a sink colder than Tolman, which is the black-sky mechanism of P01 and Opatrný et al. This removes
   "computation per distant second" as an independent lever. DNUM-INFO reduces to (a) the cold-sink capture bounds already
   in P01 and (b) latency and bandwidth.
2. **DNUM-SETI, temporal separation (AN; E27-I2).** Clock dilation 1/Γ for stable circular orbits is at most 1.41 (a = 0),
   2.70 (0.9), 10.8 (0.998 Thorne), 30.5 (0.9999). Larger factors need powered hovering or spins above the Thorne limit.
   Relativistic temporal separation is therefore an O(1–10) factor. It cannot be a dominant Fermi-separation axis beside the
   orders-of-magnitude spread in civilisation lifetimes, unless powered static habitats are assumed (CP02 priced those).
3. **DNUM-ENERGY, Hawking sources (AN, order of magnitude; E27-I3).**
   - Photon-only floor: P = ħc⁶/(15360πG²M²). M = 10⁹ kg gives 3.6×10¹⁴ W, T_H = 1.2×10¹⁴ K and a lifetime of 2.7 kyr.
   - The source cannot be fed steadily below **M_bal ≈ 3.8×10¹⁰ kg** (P ≈ 2.4×10¹¹ W, kT_H ≈ 275 MeV), because the Hawking
     output exceeds the Thomson Eddington luminosity.
   - Klein–Nishina suppression loosens this and Page's species factors raise P, so it is a screen, not a bound.
   - A useful steady Hawking plant therefore delivers only about 10¹¹ W per hole, with a femtometre-scale horizon (r_s ≈ 6×10⁻¹⁷ m).
     Its fuel-injection problem has no known solution. **Counter-evidence for "artificial-BH power" as infrastructure**,
     pending a feeding mechanism.
4. **DNUM-ARCH, nested rings (AN; E27-I4).**
   - Peters inspiral time for 10 M☉ around Sgr A*: 56 yr at 10 r_g, 5.6×10⁵ yr at 100 r_g, 5.6 Gyr at 1000 r_g. Around M87*
     at 10 r_g it is 1.3×10⁸ yr.
   - The equal-ring stability cap from E03 (m/M < 2.30/N³) limits a 10 M☉ ring around Sgr A* to N ≲ 100 bodies, a total ring
     mass ≤ 2.3×10⁻⁴ M.
   - Rings that survive for Gyr around Sgr A* must sit at ≳ 10³ r_g. There the black hole's capture étendue seen from a ring
     member is small, and the members' own capture bounds (108π σT⁴ r_g,m²) scale with m², i.e. ~10⁻¹¹ of the central hole's.
   - **First screen: stellar-mass members add negligible capture capacity relative to the central hole.** Their possible
     value is as GW-quiet orbital anchors or as distributed Penrose/BZ engines, which are untested.
5. **DNUM-ENERGY, rotational stock (AN; E27-I5).** Every extraction route (Penrose, superradiance, BZ) is capped by
   1 − M_irr/M: 3.4 % at a = 0.5, 15.3 % at 0.9, 27.1 % at 0.998, 29.3 % at extremality. Per-pass superradiant amplification
   is a literature quantity and was **not** recomputed here; cite and check Teukolsky & Press (1974) before use.

**Synthesis.** The audit's central engineering hypothesis — that black holes beat stellar infrastructure at equal resource
cost — now has three exact reductions:
- E24: matched-power break-even m_g,BH ≤ m_g,★(4Γ − 1)/3.
- E27-I1: there is no clock-rate computational advantage at a Tolman sink.
- E27-I5: the extractable stock is capped at 29 % of Mc².

What remains genuinely untested is the **cold-sink + rotational-stock** combination priced with real access costs. That is
where DNUM-ECON should start, not with new physics.
