# NBS-01 — Extending the Nosirov et al. 15 pc census to Gaia DR4, 2026-12-11

Data are in `data/2026-12-11/directive02/`. Queries ran against the ESA Gaia archive. Source-level
extraction used `scripts/split_query.py`: recursive source_id ranges to stay inside the anonymous 60 s
async limit.

## 1. Building the DR4 15 pc sample

| Set | Count | Files |
|---|---|---|
| `gaiadr4.gaia_source`, ϖ > 66.67 mas, `unreliable_astrometry = 'false'` | 943 | `dr4_15pc_part1.csv` + `dr4_15pc_part2.csv` → `dr4_15pc_all.csv` |
| NSS-based astrometry with ϖ > 66.67, from `nss_two_body_orbit` / `nss_acceleration_astro` / `nss_multiple_orbits` | 201 unique (78 also in the 943) | `nss15_*.csv` |
| **Union** | **1,066** | `dr4_15pc_comparison2.json` |

**Correction to our own first cut.** The 943 count (`NOSIROV_REPRODUCTION_2026-12-11.md` §3) misses
sources whose astrometry comes from an NSS solution. These have
`astrometry_origin = nss_*` and a **NULL** `unreliable_astrometry` flag, and include well-known stars at
2.7 and 4.3 pc (`null_check.csv`). The union is the appropriate DR4 counterpart of the DR3 sample.

A full `gaia_source` query on `astrometry_origin LIKE 'nss%'` timed out (HTTP 408; recorded in
`FAILED_dr4_15pc_nss_query.txt`), so the NSS tables were queried directly. NSS solution types not
covered by those three tables could still be missing.

## 2. DR3 (1,071) → DR4

| Outcome | N |
|---|---|
| Kept (DR4 probable match is in the 1,066) | 951 |
| DR4 counterpart flagged `unreliable_astrometry = true` | 16 (includes 4318384355378007424 and the brown-dwarf candidate 3489874340630661248) |
| No *probable_match* in `dr3_neighbourhood` | 76 |
| DR4 match exists but sits outside both sets | 28 |

**The "no probable match" group is almost entirely a cross-match-flag artefact.** Spot checks show
bright stars with DR3 parallax errors of 0.02 mas and RUWE ≈ 1, i.e. high-proper-motion stars and
re-identified pairs. Several reappear with the *same source_id* in the DR4 sample. That group includes
3 of Nosirov's 5 candidates (4269379774976572160, 4039831777499368960, 4114677389434590720), which DR4
fails or splits; see the reproduction report.

The "outside both sets" group includes candidate 2021981409373336448 (DR4 ϖ = −0.64) and stars whose
DR4 counterpart has a non-NSS NULL-flag origin.

No *astrophysical* disappearance was found. A rigorous positional re-match with PM propagation is left
as an open item.

## 3. DR4 → DR3: sources that are new to the 15 pc sample

21 DR4-reliable 15 pc sources have no DR3 15 pc counterpart by ID or by any listed neighbour
(`dr4_15pc_new.txt`). Twenty of them are **ordinary nearby stars or brown dwarfs**:
- **Bright, high-PM stars (G = 2.8–14.6, μ = 59–1438 mas/yr) whose DR3 solution lacked a parallax.**
  Most are close binaries or pairs (RUWE 3–52, ipd multi-peak up to 85%) that DR4 now solves.
- **Two threshold crossers:**
  - 2340736324254735488: G = 16.8, BP − RP = 5.2, an L-type dwarf colour; DR3 ϖ = 66.48 → DR4 66.75.
  - 5682008056323530368: BP − RP = 4.3; ϖ = 63.8 → 71.3.

**One spurious survivor of the DR4 reliability flag: 3451223174027091968.**
- ϖ = 160.9 ± 2.3 mas (6.2 pc), G = 20.41, BP − RP = 1.72, M_G = 21.4.
- Galactic latitude b = 3.1°, RUWE 3.35, ipd multi-peak 35%.
- Total proper motion **≈ 1 mas/yr**, implying a tangential velocity v_t = 4.74 μ / ϖ ≈ 0.03 km/s.
- Two DR3 sources lie 74 and 158 mas away.

A real object at 6 pc co-moving with the Sun to 0.03 km/s is implausible. M_G = 21.4 at
BP − RP = 1.7 matches no known nearby population: brown dwarfs that faint have BP − RP > 4. So this is
a crowded-field spurious parallax of the same kind as Nosirov's candidates, now inside the "reliable"
DR4 set.

It is also **not** an isolated-BH candidate:
- an accreting isolated BH at 6 pc would have a large proper motion (simulator median ≈ 1.7″/yr for
  BHs within 10 pc, fiducial);
- the luminosity expected for an isolated BH accreting in the warm LIC (slow BH, λ = 0.1, ADAF
  scaling) is ≲ 10²⁵ erg/s *in total*, more than 50× below the G-band luminosity of M_G = 21.4
  (~8 × 10²⁶ erg/s).

## 4. Conclusion

- Extending the Nosirov search to DR4 yields **no unexplained 15 pc source**.
- One DR4 "reliable" source with an implausible tangential velocity shows that the reliability flag
  is not perfect in the Galactic plane, so similar sources need the v_t test.
- In any case, a Gaia-detected optical source is not the expected signature of an isolated BH. Per the
  simulator, the most sensitive route to an isolated BH within 15 pc is astrometric microlensing of
  background stars.
