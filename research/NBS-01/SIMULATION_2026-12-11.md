# NBS-01 — Synthetic detection simulator and nearby-BH population constraints, 2026-12-11

Code is in `sim/` and is deterministic, with seeds fixed in each script. Reproduce with:

```
cd research/NBS-01/sim
python3 -I inject_recover.py inject_recover.csv > inject_recover.log
python3 -I pop_sim.py inject_recover.csv > pop_sim.log
python3 -I lens_sim.py                      # ~9 min, 3 models x 7 volumes x 600 BHs
python3 -I summarise.py > summary.md
python3 -I combos.py inject_recover.csv > combos.md
python3 -I sb1_ruwe_test.py > sb1_ruwe_test.md
```

**Scope.** These are deliberately simple forward models, intended to rank channels and expose blind
spots. They are not survey-grade completeness maps. Every physical input is listed with a label in the
docstrings: "read" = from a paper read this session; "recalled" = from memory, not re-read.

## 1. Astrometric injection/recovery (`inject_recover.py`)

**Simulated data.**
- DR4-like epoch astrometry: 5.5 yr, 50 visibility periods × 2–3 transits, random scan angles,
  1-D along-scan measurements, white noise σ per transit.
- 20,000 null sources set the thresholds:
  - orbit search over 334 trial frequencies: effective trials N_eff = 163; Δχ²(4 dof) > 44.1 for a
    per-source false-alarm probability of 10⁻⁶;
  - acceleration: Δχ²(2 dof) > 27.6;
  - null acceleration FAP at the χ² 10⁻³ level is 0.0009 empirically, so the Gaussian calibration
    holds.
- Injected circular orbits with isotropic orientation, 600 per cell.

**Detection efficiency (orbit or acceleration) vs period/baseline (P/T) and photocentre semi-major axis
per transit error (α/σ).**

| P/T \ α/σ | 0.7 | 1.0 | 1.5 | 2 | 3 | 5 | 10 | 30 | 100 |
|---|---|---|---|---|---|---|---|---|---|
| ≤ 0.6 | 0.03 | 0.38 | 0.95 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 1.0 | 0.03 | 0.28 | 0.76 | 0.97 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 1.5 | 0 | 0.02 | 0.28 | 0.60 | 0.85 | 0.99 | 1.00 | 1.00 | 1.00 |
| 2 | 0 | 0 | 0.03 | 0.18 | 0.62 | 0.87 | 0.99 | 1.00 | 1.00 |
| 3 | 0 | 0 | 0 | 0 | 0.02 | 0.40 | 0.88 | 0.99 | 1.00 |
| 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0.07 | 0.92 | 0.99 |
| 10 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.01 | 0.82 |
| 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.01 |

**Blind spots.**
1. **Long periods.** For P ≳ 3T (≈ 16 yr) the required wobble rises steeply: α/σ ≳ 30 at P = 5T, and
   ≳ 100 at P = 10T. Only acceleration-type detections are possible there. A correct period
   (within 10%) is recovered only for P ≲ 1.5T, which is what the DR4 BH catalogue requires.
2. **The NSS pipeline adds a further cut not modelled here.** BH27 has α ≈ 100 mas and σ ≈ 0.37 mas
   (α/σ ≈ 270), with P ≈ 3T. It is ~100% detectable in our idealised acceleration test, yet DR4
   published only a single-star solution with RUWE 6.2. Real pipeline completeness for long periods
   is therefore lower than this table.

## 2. Population model (`pop_sim.py`, `summarise.py`)

**Assumptions** (all labelled in code).

| Input | Values | Basis |
|---|---|---|
| Local BH density | low / fiducial / high = 2 × 10⁻⁵ / 8 × 10⁻⁵ / 3 × 10⁻⁴ pc⁻³ | fiducial = 10⁸ Galactic BHs (recalled) × local/total stellar mass 0.04 / 5 × 10¹⁰ (recalled); low = ×4 kick dilution; high = 3–4 × 10⁸ BHs (recalled) |
| BH mass | lognormal, median 8 M☉, 5–30 | — |
| Velocities | Maxwellian, σ₁D = 30 / 50 / 80 km/s, plus the solar peculiar motion | — |
| Companions | Kroupa-like MS (0.08–3 M☉) or, for 30%, a WD; P log-uniform 1 d – 10⁶ d; circular | — |
| Per-transit error | σ(G) anchored at 0.37 mas at G = 17.95 | BH27 paper, read |
| Other binary channels | RVS SB1 (G_RVS < 13.5, K > 10σ_RV, P < 4 yr); Hipparcos–Gaia PMa (G < 9, Δμ > 0.15 mas/yr) | — |
| Accretion | Bondi–Hoyle with λ = 0.01 / 0.1 / 1; radiatively inefficient L ∝ ṁ² below ṁ = 0.01 | recalled |
| ISM phases | Local Bubble hot gas, warm LIC-like clouds (12% filling inside 15 pc, as adopted by Nosirov et al.), sparse cold wall gas beyond 80 pc | — |
| X-ray / radio detection | eRASS1 public half-sky at 5 × 10⁻¹⁴ erg s⁻¹ cm⁻² (recalled); VLASS 0.6 mJy (recalled) via the fundamental plane (recalled) | — |
| Photometric microlensing | 10 yr of ground surveys | — |

**Calibration against data.**
- The companion fraction is not assumed. It is fitted so that the simulated DR4 binary channels
  reproduce the **5 solid DR4 BH binaries within 0.6 kpc** (2612.04279, read).
  - The allowed range comes from Poisson 90% limits (1.97–10.5) and a pipeline efficiency of 0.3–1.
  - Result, fiducial density: F_bin = **2.8 × 10⁻⁴** (1.1 × 10⁻⁴ – 2.0 × 10⁻³) over 1 d – 10⁶ d.
- This agrees with the paper's own ~10⁻⁷ dormant BH binaries per star. With ~0.1 stars pc⁻³ that is
  ~10⁻⁸ pc⁻³, versus 2.8 × 10⁻⁴ × 8 × 10⁻⁵ ÷ 3 = 0.7 × 10⁻⁸ pc⁻³ for the same two decades of period.
- Consistency check inside 200 pc: the model predicts 0.4 (≤ 2.8) DR4-like detections. Observed: BH21
  at 201.6 pc, at the boundary; BH27 at 129 pc was found outside the NSS pipeline.

**Per-channel completeness**, fiducial model. Binary channels are conditional on a companion. Isolated
channels apply to every BH.

| R (pc) | astrom. any | astrom. orbit (P to 10%) | RVS SB1 | HGCA | binary any | eRASS1 X-ray | VLASS radio | VLASS radio + PM | photo-lens 10 yr |
|---|---|---|---|---|---|---|---|---|---|
| 3.07 | 0.678 | 0.547 | 0.318 | 0.354 | 0.773 | 3 × 10⁻⁵ | 2.8 × 10⁻³ | 2.8 × 10⁻³ | 2.5 × 10⁻² |
| 10 | 0.705 | 0.568 | 0.270 | 0.159 | 0.748 | 0 | 1.5 × 10⁻⁴ | 1.2 × 10⁻⁴ | 4.4 × 10⁻³ |
| 15 | 0.711 | 0.573 | 0.246 | 0.127 | 0.745 | 0 | 1.0 × 10⁻⁴ | 1.0 × 10⁻⁴ | 2.4 × 10⁻³ |
| 25 | 0.724 | 0.582 | 0.211 | 0.101 | 0.751 | 0 | 0 | 0 | 1.1 × 10⁻³ |
| 50 | 0.730 | 0.587 | 0.161 | 0.072 | 0.750 | 0 | 0 | 0 | 3.9 × 10⁻⁴ |
| 100 | 0.672 | 0.538 | 0.107 | 0.047 | 0.687 | 1.3 × 10⁻⁴ | 2.3 × 10⁻⁴ | 0 | 1.4 × 10⁻⁴ |
| 200 | 0.522 | 0.411 | 0.071 | 0.024 | 0.530 | 1.8 × 10⁻⁴ | 1.0 × 10⁻⁴ | 0 | 5 × 10⁻⁵ |

"0" means no detection among 60,000 draws, i.e. below about 2 × 10⁻⁵.

**Isolated-BH accretion channels are negligible at every radius in all three models.** The Local Bubble
is too hot and tenuous, and nearby BHs move too fast. Only a BH sitting inside a dense cloud (rare
within 200 pc) and moving slowly would be visible. That is the main blind spot of the
X-ray/radio/IR strategy.

## 3. Proposed channel: astrometric microlensing of background stars in DR4 epoch astrometry (`lens_sim.py`)

**Idea.** A dark lens deflects every background star around its track by θ_E² / b. The constant and
linear parts are absorbed into each star's own 5-parameter solution. What survives is a
time-dependent residual, coherent across all stars near the track.

**How it was computed.**
- For each simulated BH, we compute the residual Δχ² of background stars on a grid around the track:
  - lens parallax and relative proper motion included;
  - full deflection formula;
  - per-transit errors by magnitude;
  - background density 1.8 × 10⁹ stars (recalled) with a crude latitude profile.
- Detection criteria:
  - **targeted** (track known in advance, e.g. from a candidate): at least one background star with
    Δχ² > 25;
  - **blind** (all-sky track search): **at least three** background stars each with Δχ² > 25 along one
    track, to suppress single-star false positives from ordinary binaries.

| R (pc) | targeted, fiducial | blind, fiducial | blind, low / high |
|---|---|---|---|
| 3.07 | 0.76 | 0.40 | 0.27 / 0.57 |
| 10 | 0.25 | 0.042 | 0.019 / 0.095 |
| 15 | 0.15 | 0.020 | 0.006 / 0.042 |
| 25 | 0.068 | 0.0057 | 0.0008 / 0.0096 |
| 50 | 0.018 | 2.6 × 10⁻⁴ | 1.5 × 10⁻⁵ / 4.3 × 10⁻⁴ |
| 100 | 0.0047 | 3.1 × 10⁻⁶ | — |

Within 25 pc this is the most sensitive channel for an *isolated* BH among those modelled. It is 1–2
orders of magnitude above photometric microlensing and accretion.

**Caveats (not yet tested).**
- (a) Its false-positive rate in real data is **unmeasured**. Background-star binaries, crowding and
  scan-angle artefacts all produce single-star residuals; the three-star coherence requirement is our
  mitigation, not a demonstrated one.
- (b) It needs DR4 epoch astrometry in bulk. The DataLink retrieval from this environment failed on
  2026-12-11 (timeouts, and "Unknown retrieval type" for CCD level). This failure is recorded in
  `DIRECTIVE02_STATUS_2026-12-11.md`.
- (c) The blind trials factor, from searching over tracks, is handled only through the coherence
  requirement.
- **No novelty is claimed.** Astrometric microlensing by nearby lenses is an established idea; whether
  this specific matched filter over DR4 epoch data has been run has not been checked against the
  literature.

## 4. P(exists) versus P(detectable) (`summary.md`)

P(≥1 exists) = 1 − exp(−nV). P(≥1 detectable with current data) uses:
- the calibrated binary channels; plus
- the blind lens matched filter; plus
- VLASS radio with proper motion; plus
- 10-yr photometric microlensing.

| R (pc) | P(≥1 BH exists): low / fid / high | P(≥1 detectable): low / fid / high |
|---|---|---|
| 3.07 (10 ly) | 0.002 / 0.010 / 0.036 | 0.001 / 0.004 / 0.022 |
| 10 | 0.08 / 0.28 / 0.72 | 0.002 / 0.016 / 0.12 |
| **15 (≈ 50 ly)** | **0.25 / 0.68 / 0.99** | **0.002 / 0.025 / 0.18** |
| 25 | 0.73 / 0.995 / 1.00 | 0.003 / 0.036 / 0.20 |
| 50 | 1.00 / 1.00 / 1.00 | 0.011 / 0.036 / 0.16 |
| 100 | 1 / 1 / 1 | 0.07 / 0.11 / 0.31 |
| 200 | 1 / 1 / 1 | 0.34 / 0.41 / 0.71 |

Expected numbers in the fiducial model: about 0.34 BHs within 10 pc, 1.1 within 15 pc, 42 within 50 pc
and 2,700 within 200 pc.

**Interpretation (deliverable type 2: quantitative constraints).**
1. **Existence.** Within 50 ly, a BH more likely exists than not under the fiducial density (0.68).
   The allowed range is 0.25–0.99. The median distance to the nearest BH,
   (3 ln 2 / 4πn)^(1/3), is 20 / 12.7 / 8.2 pc for the low / fiducial / high density.
2. **Detectability.** The chance that current data could reveal it is only 0.2–18% within 50 ly.
   Without the proposed lens channel it is ~0.1–1%. **A null result within 15 pc therefore says almost
   nothing about existence.** The likelihood ratio between "exists" and "absent" given a null is
   ≥ 0.82 even in the high model.
3. **Why the binary channels contribute so little.** They are highly efficient per companion
   (70–75% within 50 pc), but the calibrated companion fraction (~3 × 10⁻⁴) makes BHs with a luminous
   companion so rare that the expected number of *detectable binary* BHs is 0.0002 within 15 pc,
   0.009 within 50 pc and 0.06 within 100 pc (fiducial). The nearest *detectable* binary BH is expected
   at a few hundred pc, consistent with BH21 (≈ 200 pc) and BH27 (129 pc) being the nearest known.
4. **Consequence for strategy.** A credible BH closer than ~100 pc is overwhelmingly likely to be
   *isolated*. The only channels with non-negligible sensitivity to it are:
   - astrometric microlensing in Gaia epoch data, out to ~25 pc;
   - photometric microlensing, which is rare;
   - accretion signals, only in the rare case of a slow BH inside a cold or warm cloud.

## 5. Combining channels without increasing false discoveries (`combos.py`)

Binary BHs, fiducial, conditional on a companion:

| R (pc) | astrom. | RVS | HGCA | OR (union) | astrom. AND RVS | astrom. AND HGCA | ≥ 2 channels |
|---|---|---|---|---|---|---|---|
| 15 | 0.713 | 0.244 | 0.128 | 0.747 | 0.244 | 0.093 | 0.272 |
| 50 | 0.731 | 0.160 | 0.072 | 0.751 | 0.160 | 0.052 | 0.176 |
| 100 | 0.673 | 0.107 | 0.048 | 0.686 | 0.107 | 0.034 | 0.118 |

**Every RVS-detectable dark-companion system in the simulation is also astrometrically detectable.**
"astrom. AND RVS" equals "RVS".

This turns the coincidence requirement into a **free, near-lossless veto for spectroscopic
candidates**: an SB1 with a "massive dark companion" but no astrometric signal is refuted by its own
orbit. Applied to our six DR4 SB1 hits (`sb1_ruwe_test.md`):

| source_id | α_min (mas) | predicted RUWE, 5th / 50th pct | observed RUWE | verdict |
|---|---|---|---|---|
| 5151507061859194112 | 1.48 | 6.4 / 8.8 | 0.98 | **refuted** (0 of 4,000 draws ≤ observed) |
| 6649242903366012032 | 32.2 | 148 / 270 | 2.34 | **refuted**; P = 373 d is also the classic 1-yr alias |
| 1310662119949532928 | 8.34 | 33 / 45 | 1.01 | **refuted** |
| 6105991972060330240 | 7.52 | 44 / 61 | 1.14 | **refuted** |
| 1935326183571324416 | 0.80 | 3.9 / 5.2 | 1.06 | **refuted** |
| 5623661750246455808 | 0.48 | 2.3 / 3.0 | 3.55 | **survives**: consistent. DR4 also has OrbitalAlternative and acceleration solutions. Retained for follow-up. |

The RUWE proxy is our unit-weight error per transit, not Gaia's per-CCD RUWE. The margins (factor
4–100) are far larger than that difference.

**Prediction for the survivor 5623661750246455808.**
- P = 2.9 d, K = 246 ± 25 km/s, M dwarf at 123 pc, G = 15.6.
- Two medium-resolution spectra 0.7 d apart must show an RV change of ≳ 300 km/s. If they do not,
  refute.
- Ellipsoidal variation is expected at ≲ 0.3 mmag, below TESS/ZTF sensitivity for this star, so
  photometry cannot test it.

**False-positive control in the union.**
- An OR combination adds the channel false-positive rates.
- For astrometric orbits, the empirical rate of non-BH "massive companion" solutions is high:
  - 80% of the 103 Orbital f_M > 2 solutions in 2612.04279 were unreliable, refuted or uncertain;
  - 14 of 14 of our Q1 hits within 200 pc.
- The recommended rule is therefore:
  - require a coincidence where the physics guarantees one (SB1 ⇒ astrometric wobble; resolved-pair
    acceleration ⇒ consistent primary *and* secondary accelerations plus an RV trend);
  - use OR only for generating candidates, never for claiming them.
