# NBS-01 first pass: nearby stars with heavy companions (2026-12-11)

**Result: no credible black-hole candidate within 200 pc from this filter.** All 14 hits are rejected,
or most likely have ordinary explanations. This is a negative result for Q1 *as a filter*. It is not
evidence that no nearby black hole exists: Q1 only sees systems that the DR4 mass pipeline already
assigned a heavy secondary.

## 1. Controls (Phase 1)

`queries/00_control_bh_catalog.sql` on the ESA archive returned the full `gaiadr4.bh_two_body_orbit`
table:

- **126 entries**: 26 at confidence level 1, 29 at level 2 and 71 at level 3, which matches the
  principal-reported 26 / 29 / 71.
- The named candidates are Gaia-BH1 to Gaia-BH26. **There is no BH27 in the table.**
- The nearest named candidate is **Gaia-BH21: parallax 4.961 ± 0.114 mas (201.6 pc, 657 ly), P = 172.8 d,
  m2 = 10.24 (9.51–11.03) M☉.** Its table note says "Visible star is a White Dwarf."
- The previously published systems are recovered by name: BH1 at 485.5 pc, BH2 at 1269 pc and BH3 at 599.4 pc (the 1/parallax values from DR4).
- The two entries nearer than BH21 (150 and 153 pc) are level 3, refuted by "bad bootstrap".

This is the negative control. The official pipeline already rejects nearby "massive companion" orbits
for fit-quality reasons.

## 2. Search query Q1 (Phase 2)

`queries/01_nearby_massive_companions.sql` selects parallax > 5 mas with parallax_over_error > 10, from
`nss_masses` with m2_lower > 3 M☉ and m2_lower > m1. It returns 14 sources, and **none is in the official
black-hole table**.

What the mass columns mean is set by `combination_method`. From the DR4 data-model documentation (read):

- **SB1_M1** (6 hits): the companion mass comes from a single-lined RV orbit with sin i = 1, so m2_lower
  is only a *minimum* mass.
- **PAIR_M1** (8 hits): the mass comes from `nss_resolved_pair`, two *separately detected* sources, so
  the "secondary" is itself a visible star.
- None of the hits uses an ORBITAL or ASTROSPECTROSB1 solution, the classes behind every confirmed Gaia
  black hole.
- 11 of the 14 carry flag **G** (an input solution has GoF > 5).

## 3. Triage

| Gaia DR4 source_id | d (pc) | G | method | m1 | m2 or m2_lower (M☉) | key evidence | verdict |
|---|---|---|---|---|---|---|---|
| 5750252784554880896 | 68.5 | 14.2 | PAIR_M1 | 0.52 | 9.81 | resolved pair, sep 17.7 AU, total mass from separation 2.2 M☉, curvature 26.6σ, RUWE — | Rejected: internally inconsistent (m2 = 9.8 M☉ but system total 2.2 M☉); secondary is a visible M dwarf. |
| 484349582303865088 | 73.1 | 8.8 | PAIR_M1 | 1.89 | 7.16 | resolved pair, sep 30.1 AU, total mass from separation 7.4 M☉, curvature 28.4σ, RUWE — | Most likely ordinary: primary is an SB2 (P = 3.66 d, K1≈K2≈75 km/s) in DR3 and DR4, DR3 RUWE 8.3 → hierarchical triple of normal stars, whose inner-binary motion would contaminate the pair fit. Not yet modelled quantitatively. |
| 5203811311033301376 | 97.9 | 13.9 | PAIR_M1 | 0.63 | 3.85 | resolved pair, sep 24.6 AU, total mass from separation 3.8 M☉, curvature 12.1σ, RUWE 9.2 | Not credible: high RUWE on the primary signals an unresolved inner companion contaminating the acceleration. |
| 1310662119949532928 | 101.2 | 15.7 | SB1_M1 | 0.34 | ≥14.59 | SB1 P=66.1 d, K=189±20 km/s, 25 good RVs, RVS S/N 7.6, Teff 3415 K | Not credible as is: faint M-dwarf-type RVS fit; minimum mass from sin i = 1. Test with archival photometry/RVs. |
| 6649242903366012032 | 104.9 | 14.3 | SB1_M1 | 0.49 | ≥27.10 | SB1 P=373.4 d, K=104±8 km/s, 17 good RVs, RVS S/N 13.6, Teff 3742 K | Not credible as is: faint M-dwarf-type RVS fit; minimum mass from sin i = 1. Test with archival photometry/RVs. |
| 1222679783610882688 | 109.6 | 15.7 | PAIR_M1 | 0.45 | 7.67 | resolved pair, sep 22.4 AU, total mass from separation 12.2 M☉, curvature 1.2σ, RUWE 1.0 | Rejected: orbital curvature not significant. |
| 1935326183571324416 | 116.7 | 15.4 | SB1_M1 | 0.45 | ≥6.88 | SB1 P=3.7 d, K=282±27 km/s, 13 good RVs, RVS S/N 9.6, Teff 3454 K | Not credible as is: faint M-dwarf-type RVS fit; minimum mass from sin i = 1. Test with archival photometry/RVs. |
| 5623661750246455808 | 122.7 | 15.6 | SB1_M1 | 0.39 | ≥3.07 | SB1 P=2.9 d, K=246±25 km/s, 19 good RVs, RVS S/N 8.3, Teff 3455 K | Not credible as is: faint M-dwarf-type RVS fit; minimum mass from sin i = 1. Test with archival photometry/RVs. |
| 1705165547668959744 | 149.5 | 12.0 | PAIR_M1 | 0.91 | 4.10 | resolved pair, sep 355.9 AU, total mass from separation 409.7 M☉, curvature 16.0σ, RUWE 3.9 | Rejected: unphysical system mass (pair solution unreliable). |
| 6105991972060330240 | 154.6 | 14.7 | SB1_M1 | 0.79 | ≥19.16 | SB1 P=95.5 d, K=137±13 km/s, 13 good RVs, RVS S/N 15.1, Teff 6507 K | Not credible as is: faint M-dwarf-type RVS fit; minimum mass from sin i = 1. Test with archival photometry/RVs. GSP-Phot Teff contradicts its colour and luminosity. |
| 5151507061859194112 | 164.7 | 15.5 | SB1_M1 | 0.51 | ≥3.49 | SB1 P=22.7 d, K=157±19 km/s, 21 good RVs, RVS S/N 7.3, Teff 3622 K | Not credible as is: faint M-dwarf-type RVS fit; minimum mass from sin i = 1. Test with archival photometry/RVs. |
| 5879045728340918144 | 166.1 | 10.2 | PAIR_M1 | 1.08 | 13.55 | resolved pair, sep 196.6 AU, total mass from separation 171.5 M☉, curvature 23.9σ, RUWE 4.2 | Rejected: unphysical system mass (pair solution unreliable). |
| 371729904801314432 | 191.7 | 11.7 | PAIR_M1 | 0.87 | 7.17 | resolved pair, sep 278.2 AU, total mass from separation 454.7 M☉, curvature 1.1σ, RUWE 3.1 | Rejected: unphysical system mass (pair solution unreliable). |
| 3043801854771080832 | 193.1 | 14.2 | PAIR_M1 | 0.71 | 4.27 | resolved pair, sep 700.0 AU, total mass from separation 1639.5 M☉, curvature 8.8σ, RUWE 2.4 | Rejected: unphysical system mass (pair solution unreliable). |

### Why the SB1 hits are not credible as they stand

All six are faint (G 14.3–15.7, G_RVS 12.7–14.0). Their RVS spectra have S/N 6–15, and they have 13–25
good RV epochs. The fitted semi-amplitudes are 104–282 km/s, with errors of 8–27 km/s. A 3–27 M☉ dark
companion around an M dwarf at 100–165 pc would be extraordinary. At P ≈ 3 d it would also produce
ellipsoidal variability that archival photometry can test.

The data are self-consistent: for 5623661750246455808 the mass function recomputed from P, K and e
(3.33 M☉) matches the catalogue. The weakness is in the inputs, not the arithmetic. These six go to a
**follow-up list**, not a candidate list:

1. TESS/ZTF light curves at the RV period, looking for ellipsoidal or reflection variation.
2. Any independent RVs (LAMOST, APOGEE, literature).
3. DR3 `nss_two_body_orbit`, checking whether the same period appears.

### The one system that looked real: 484349582303865088 (73 pc, G = 8.8)

- The pair solution is good: 28σ curvature over a 30 AU projected separation. Its system mass of
  7.4 M☉ is well above the luminous mass.
- **DR3 and DR4 both fit the primary as an SB2** with P = 3.66 d and K1 ≈ K2 ≈ 70–79 km/s: two stars of
  near-equal mass.
- The DR3 RUWE is 8.3 and the DR3 SB2 GoF is 28.8, so the photocentre is perturbed.
- The most economical explanation is a hierarchical triple of ordinary stars. The inner binary's motion
  and blended light would bias the resolved-pair acceleration fit.
- This has not been modelled quantitatively. That is open item 1 below.

## 4. Open items

1. **Model 484349582303865088 quantitatively**:
   - estimate the inner-SB2 masses from K1, K2 and P;
   - simulate the photocentre bias on the pair fit;
   - read the system's literature in SIMBAD once CDS is back.
2. **Run SIMBAD/VizieR** on all 14 once CDS is back, to find known identities and published orbits.
3. **Phase 3 query**: `nss_acceleration_astro` within 100 pc, with significant acceleration, a faint or
   low-mass primary, and no orbital solution. This is the "incomplete long-period orbit" blind spot.
4. **Lower-mass blind spot**: `ORBITAL` and `ASTROSPECTROSB1` solutions within 200 pc with 2 < m2 < 3 M☉
   and a dark-companion flux constraint. That range spans the neutron-star / black-hole boundary.
5. Read arXiv:2612.04279, especially its selection cuts, and write down exactly which cuts the blind-spot
   queries relax.

## Reproduce

```bash
cd research/NBS-01
scripts/gaia_tap.sh out_control.csv "$(cat queries/00_control_bh_catalog.sql)"
scripts/gaia_tap.sh out_q1.csv "$(cat queries/01_nearby_massive_companions.sql)"
```

The SB1, pair and DR3 follow-up queries are reproduced verbatim in `queries/02_q1_followup.sql`.
