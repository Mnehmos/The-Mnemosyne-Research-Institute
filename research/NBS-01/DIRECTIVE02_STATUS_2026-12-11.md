# NBS-01 — Research Directive 02: status, 2026-12-11

The directive asks for one of three outcomes: (1) a defensible new BH candidate with testable
predictions, (2) quantitative constraints on the nearby BH population, or (3) a validated improved
methodology.

**Delivered:** (2) in full. (3) partly: one method is validated; one is proposed and simulated but not
yet validated on real data. (1) only as a low-prior *anomaly* candidate (C1), with explicit
falsification tests and no BH claim.

## Results

| Topic | Result | Detail |
|---|---|---|
| Literature | DR4 BH paper read (selection, occurrence). BH27 v1 read in part: 129 pc, **withdrawn 7 Dec**; our DR3→DR4 check confirms a large unmodelled orbit, but not the mass. Nosirov et al. read in full. README erratum: 2612.05617 is BH27, not BH21. | `LITERATURE_2026-12-11.md` |
| Nosirov reproduction | DR3 count 1,071 = paper; all 6 sources recovered. **DR4 invalidates all 5 isolated-BH candidates**: background stars (ϖ −0.6 to 3 mas) or a blend split into 4 sources. | `NOSIROV_REPRODUCTION_2026-12-11.md` |
| DR4 15 pc extension | 1,066 reliable-or-NSS sources. 21 new relative to DR3 are ordinary stars or BDs, except one spurious parallax (v_t = 0.03 km/s) that passes the DR4 reliability flag. No unexplained source. | `DR4_15PC_EXTENSION_2026-12-11.md` |
| Simulator | Injection and recovery on DR4-like epoch astrometry; multi-channel population model calibrated to the 5 DR4 BH binaries within 0.6 kpc; proposed lens matched filter. | `SIMULATION_2026-12-11.md`, `sim/` |
| **Population constraint** | Within 50 ly: P(≥1 BH exists) = 0.25 / **0.68** / 0.99 (low / fid / high); P(≥1 detectable with current data) = 0.002 / **0.025** / 0.18. A null result within 15 pc is **uninformative** about existence. Binary channels are 70–75% efficient per companion, but the calibrated companion fraction is ~3 × 10⁻⁴, so the nearest *detectable* binary BH is expected at a few hundred pc (consistent with BH21 and BH27). | same |
| **Validated method: coincidence veto** | Every RVS-detectable dark-companion system is also astrometrically detectable. Hence an SB1 "massive companion" with no astrometric wobble is refuted by its own orbit. **Applied: 5 of 6 retained SB1 systems refuted** (predicted RUWE 4–270 vs observed 1.0–2.3). Survivor 5623661750246455808 gets a one-night RV test (ΔRV ≳ 300 km/s in 0.7 d). | `sim/sb1_ruwe_test.md` |
| **Proposed method: lens matched filter** | Astrometric microlensing of background stars in DR4 epoch astrometry. Blind completeness 4% (10 pc), 2% (15 pc), 0.6% (25 pc), fiducial: 1–2 orders above photometric microlensing and accretion. **Not validated**: false-positive rate on real data unmeasured; epoch data not retrievable from this environment. | `SIMULATION_2026-12-11.md` §3 |
| Hierarchical triple → **candidate C1** | 484349582303865088 (73 pc): Gaia gives M_tot ≥ 7.4 M☉ with 79% on the faint side; unique among 754 controls. Independent Tycho-2 positions show a strongly curved photocentre path, favouring a heavy system (χ² 29 vs 912). A γ jump of 4.7 km/s and one close-pair artefact analogue keep systematics and an ordinary quadruple favoured a priori. Five falsification tests listed. | `CANDIDATE_C1_484349582303865088.md` |
| Q1 resolved pairs (other 7) | Unchanged from the first pass: rejected. | `FIRST_PASS_2026-12-11.md` |

## Blind spots, quantified

1. **Isolated BHs:**
   - accretion channels have completeness below 10⁻³ at all radii;
   - photometric microlensing 2 × 10⁻³ at 15 pc over 10 yr;
   - only the (unvalidated) lens matched filter reaches the percent level within 25 pc.
2. **Long-period binaries (P ≳ 3 × baseline ≈ 16 yr):**
   - need α/σ ≳ 30–100;
   - the NSS pipeline drops some even then (BH27: α/σ ≈ 270, published as a single star).
3. **Mass-ratio cuts in the DR4 BH catalogue** (M2 > 2 M1, f_M > 2) exclude mass-gap objects and BHs
   with massive companions.
4. **Resolved-pair accelerations:** for close pairs with ΔG ≳ 2, about 1 in 30 shows a mass-excess
   artefact.

## Failures and blocks (kept)

- **CDS (SIMBAD, VizieR, WDS) unavailable** all day: the SIMBAD filter step of Nosirov et al. and C1's
  speckle history are not checked.
- **Gaia DR4 epoch astrometry via DataLink:** no response or "Unknown retrieval type"
  (`data/2026-12-11/directive02/FAILED_epoch_astrometry_datalink.txt`).
- **Aborted runs:**
  - async extraction (fixed by splitting on ABORTED and resuming);
  - an NSS-origin sync query (HTTP 408; worked around);
  - a slow orbit-fit grid (killed; rerun coarser).

  See `FAILED_runs_notes.txt` and `FAILED_dr4_15pc_nss_query.txt`.
- **Our own error, corrected:** the first DR4 15 pc cut (943) omitted NSS-astrometry sources (NULL
  flag).

## Next actions (ranked)

1. When CDS returns:
   - WDS/speckle history of C1 (decides prediction 1 from archival data alone);
   - SIMBAD classification of the 1,066 DR4 15 pc sources.
2. Obtain DR4 epoch astrometry in bulk (another mirror or route):
   - fit C1's transits directly (blending test);
   - measure the lens filter's real false-positive rate on random tracks.
3. Request observations; **needs Principal authorisation**:
   - C1 speckle/AO plus γ monitoring;
   - one-night RVs of 5623661750246455808.
4. DR4 `nss_acceleration_astro` within 100 pc with no orbit, using the coincidence veto (RVS trend or
   HGCA) to control false positives.
