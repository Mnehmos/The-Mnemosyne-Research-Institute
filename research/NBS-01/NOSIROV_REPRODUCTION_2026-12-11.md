# NBS-01 — Reproduction of Nosirov et al. (arXiv:2601.14499) and DR4 re-test, 2026-12-11

All queries went to the ESA Gaia archive TAP. The raw results are in `data/2026-12-11/directive02/`.

## 1. Reproduction on DR3

| Step | Paper | Ours | File |
|---|---|---|---|
| `gaiadr3.gaia_source` with parallax > 66.6666667 mas | 1,071 | **1,071** | `c1.csv` |
| Their 5 candidates + 1 brown-dwarf candidate recovered by source_id, with their Table 1 parallaxes | 6 | **6 / 6** | `nos_dr3.csv` |
| SIMBAD "no entry" filter | applied | **not reproduced**: CDS (SIMBAD/VizieR) unavailable on 2026-12-11 | — |

A failed first attempt to run the count asynchronously returned an error VOTable. It is kept as
`nos_dr3_count.csv`; the count was then done with a synchronous query (`c1.csv`).

DR3 properties of the six sources:

| DR3 source_id | l, b (deg) | ϖ (mas) | G | AEN (mas) | vis. periods | ipd multi-peak % | RUWE |
|---|---|---|---|---|---|---|---|
| 2021981409373336448 | 61.6, +1.7 | 76.2 ± 2.8 | 20.70 | 4.67 | 10 | 0 | 1.29 |
| 4318384355378007424 | 51.9, −2.5 | 101.1 ± 3.5 | 20.62 | 5.93 | 9 | 1 | 1.38 |
| 4269379774976572160 | 38.6, −1.7 | 84.4 ± 2.5 | 20.03 | 7.32 | 9 | 12 | 2.21 |
| 4114677389434590720 | 1.8, +8.4 | 67.9 ± 2.7 | — | 5.96 | 11 | 35 | 1.39 |
| 4039831777499368960 | 352.7, −4.8 | 81.8 ± 2.9 | 20.04 | 4.56 | 9 | 38 | 1.73 |
| 3489874340630661248 (brown-dwarf cand.) | 292.0, +38.3 | 94.2 ± 1.1 | 20.58 | 2.16 | 12 | 0 | 1.05 |

**Warning signs already present in DR3.**
- Every candidate has a large astrometric excess noise (2–7 mas).
- Visibility periods are near the minimum (9–12).
- Four of the five lie within 5° of the Galactic plane, toward the inner Galaxy.

## 2. DR4 re-test: candidacy invalidated for all five

The match was made with `gaiadr4.dr3_neighbourhood` (file `nos_x.csv`).

| DR3 candidate | DR4 counterpart(s) | DR4 parallax (mas) | DR4 flags | Verdict |
|---|---|---|---|---|
| 2021981409373336448 | same ID, 59 mas away, probable match | **−0.64 ± 0.77** | reliable astrometry; pm 4.6 mas/yr (DR3: 104) | **Invalidated**: background star |
| 4318384355378007424 | same ID, probable match | **2.97 ± 1.00** | unreliable_astrometry = true | **Invalidated** |
| 4269379774976572160 | same ID | **0.92 ± 0.73** | unreliable_astrometry = true | **Invalidated** |
| 4114677389434590720 | nearest DR4 source at 163 mas | **1.34 ± 1.47** | blended, unreliable | **Invalidated** |
| 4039831777499368960 | **resolved into 4 sources** 0.24–1.77″ away | 7.4, 32.2, 4.3, 0.13 | blended, ipd multi-peak 57–68 % | **Invalidated**: the DR3 source was a blend |
| 3489874340630661248 (BD cand.) | same ID | **93.65 ± 0.86** | **unreliable_astrometry = true**, pm 80 mas/yr | Parallax reproduced, but DR4 flags the astrometry as unreliable. It remains a faint nearby-object candidate, not a BH candidate. |

**Conclusion.** The new observations invalidate all five isolated-BH candidates. Their DR3 parallaxes
were spurious: four are distant background sources, and one was an unresolved blend that DR4 splits
into four. This is what Nosirov et al. themselves expected.

## 3. Extending the search to DR4

**The DR4 equivalent of the input sample.**

| DR4 cut | Count | File |
|---|---|---|
| parallax > 66.67 mas (raw) | **484,581** | `c2.csv` |
| … and `unreliable_astrometry = 'false'` | **943** | `c15a.csv` |
| … and also parallax_over_error > 10 | **943** (identical) | `c15b.csv` |

Raw DR4 is dominated by spurious large parallaxes in the bulge and plane. A random sample (`s15.csv`)
is uniformly `unreliable_astrometry = true` and `all_source_astrometry` from crowded fields. So the
DR4 quality flag is what separates the two.

The comparison of the 943 reliable sources with the DR3 15 pc sample is in
`DR4_15PC_EXTENSION_2026-12-11.md`; the source-level extraction had to be split by source_id to fit
the archive's anonymous 60 s limit.
