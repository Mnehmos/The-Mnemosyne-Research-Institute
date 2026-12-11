# NBS-01 — Nearby Black Hole Search

An observational campaign, kept separate from the DNUM lineages. It started on 2026-12-11 from the
Principal's proposal.

**Objective.** Find and independently vet black-hole candidates closer than Gaia BH21 (201.6 pc in the
DR4 table). The first target is a credible candidate within 100 pc; the ambitious target is one within
15 pc.

**Rule.** This is a deterministic pipeline, not an AI's impression of the sky. Every hit is a hypothesis
until each ordinary explanation (luminous companion, triple system, spurious orbit, contamination) has
been tested and written down. Refuted candidates and failed runs are kept.

## Directive 02 (2026-12-11) — start here

Summary and status: [`DIRECTIVE02_STATUS_2026-12-11.md`](DIRECTIVE02_STATUS_2026-12-11.md)

| Report | Content |
|---|---|
| [`LITERATURE_2026-12-11.md`](LITERATURE_2026-12-11.md) | Critical reading of the DR4 BH paper, the BH27 paper (withdrawn) and Nosirov et al.; erratum to the literature list below |
| [`NOSIROV_REPRODUCTION_2026-12-11.md`](NOSIROV_REPRODUCTION_2026-12-11.md) | DR3 reproduction (1,071 sources; 6 of 6 recovered); DR4 invalidates all 5 isolated-BH candidates |
| [`DR4_15PC_EXTENSION_2026-12-11.md`](DR4_15PC_EXTENSION_2026-12-11.md) | DR4 15 pc census (1,066 sources); no unexplained source |
| [`SIMULATION_2026-12-11.md`](SIMULATION_2026-12-11.md) | Injection and recovery, population model, P(exists) vs P(detectable) per volume, channel combinations, SB1 veto, lens matched filter |
| [`CANDIDATE_C1_484349582303865088.md`](CANDIDATE_C1_484349582303865088.md) | Dynamical-mass anomaly at 73 pc. Open and unconfirmed; falsification tests listed |

New directories:
- `sim/`: simulation code and outputs;
- `data/2026-12-11/directive02/`: raw archive results, including failed-run records;
- `scripts/gaia_tap_async.sh`, `scripts/split_query.py`: async TAP and source_id-range splitting under
  the anonymous 60 s limit.

**Erratum.** In the "Literature" section below (first pass), arXiv:2612.05617 is the **Gaia BH27** paper
(129 pc; withdrawn on 7 Dec 2026), not a BH21 paper. The literature status of each item is now given in
`LITERATURE_2026-12-11.md`. The first-pass text is left unchanged as a record.

## Phases

| Phase | Goal | Status |
|---|---|---|
| 1 | Reproduce the published Gaia DR4 black-hole table (positive and negative controls) | **Done 2026-12-11**: 126 entries, 26 / 29 / 71 by confidence level, BH1–BH26 recovered |
| 2 | Search every nearby Gaia binary solution | **Started**: Q1 (≤ 200 pc, m2_lower > 3 M☉, m2_lower > m1) gives 14 hits. All 14 are rejected or explained, with none surviving; see [first pass](FIRST_PASS_2026-12-11.md) |
| 3 | Incomplete orbits and historical acceleration (DR3 → DR4, Hipparcos–Gaia) | Not started; DR3 comparison used once in Phase 2 |
| 4 | Cross-reference other archives (SIMBAD, VizieR, ZTF, LAMOST, HEASARC, MAST) | **Blocked**: CDS (SIMBAD/VizieR) returned "page unavailable" on 2026-12-11 |
| 5 | Eliminate ordinary stellar explanations | Per candidate |
| 6 | Rank survivors; plan follow-up observations | — |
| 7 | Publish reproducible findings | Via the website's papers section, with Principal approval |

## Layout

- `scripts/gaia_tap.sh` — synchronous TAP query helper; it refuses any reply that is not CSV.
- `queries/*.sql` — every ADQL query run, numbered.
- `data/<date>/` — raw query results exactly as returned.
- `FIRST_PASS_2026-12-11.md` — the first search and its triage.

## Data access (2026-12-11)

| Service | State |
|---|---|
| ESA Gaia archive TAP (`gea.esac.esa.int/tap-server/tap`) | **Working**. DR4, DR3 and the Hipparcos cross-match are available. |
| Gaia@AIP TAP (`gaia.aip.de/tap`) | The table list loads, but queries returned a maintenance page. Unused. |
| SIMBAD, VizieR (CDS) | "Page unavailable" (HTTP 404) |
| arXiv | Listings reachable. Papers below are **listed, not read**. |

## Literature (status: principal-reported, or arXiv listing seen; none read yet)

- Gaia Collaboration, *Gaia Data Release 4: Dormant black holes discovered in binaries*, arXiv:2612.04279
  (2 Dec 2026). Listing seen. This is the primary methodological reference.
- *Forming Gaia BH21 through isolated binary evolution*, arXiv:2612.11420; *A magnetic white dwarf merger
  product orbiting the nearest known black hole*, arXiv:2612.05617. Listings seen. They agree with the DR4
  table note that BH21's visible star is a white dwarf.
- Gaia BH27 (422 ly, paper withdrawn on 7 Dec): **principal-reported only**. BH27 is not in the DR4 table,
  which names BH1–BH26, and no listing was found in the arXiv searches tried.
- The remaining items in the Principal's corpus (BH1–BH3 discoveries, HGCA, OGLE-2011-BLG-0462, the
  15 pc search, the multi-wavelength search, the DR4 microlensing, reassessment and LAMOST papers):
  principal-reported.
