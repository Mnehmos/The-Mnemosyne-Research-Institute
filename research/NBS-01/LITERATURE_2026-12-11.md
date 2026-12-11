# NBS-01 — Literature evaluation (Directive 02), 2026-12-11

**Reading status.** "Read" means the PDF text was extracted and the named sections were read during this
session; nothing else counts. The PDFs are not committed (copyright). To fetch them again:
`curl -sL https://arxiv.org/pdf/<id>` (arxiv.org is allowlisted in this environment).

**Erratum to `README.md` (2026-12-11 first pass).** The README listed arXiv:2612.05617 as being about
BH21. That is wrong. 2612.05617 *is the Gaia BH27 paper* (El-Badry et al.). v1 was submitted on
3 Dec 2026, and v2 of 7 Dec is a withdrawal notice reading "Temporarily withdrawn pending consultation
with collaborators" (abstract page read). The "principal-reported only" label on BH27 is superseded:
the v1 text has been read in part (see below).

---

## 1. Gaia Collaboration (2026), *Dormant black holes discovered in binaries*, arXiv:2612.04279

**Status.** Accepted in A&A (DR4 special issue), per the abstract page. **Read:** the abstract, Sect. 1,
Sect. 2 (2.1–2.5 selection), Sect. 3 (opening) and Sect. 6 (occurrence estimate). **Not read:**
Appendix A (bootstrap), Appendix B, the full Table 1 and the per-system notes in Sect. 4.

**What it does.** It keeps only three NSS two-body solution types: Orbital, SB1 and AstroSpectroSB1.
- **Orbital:** select f_M,a > 2 M☉, giving 103 sources. Then reject:
  - 20 by the spurious-signal cut (`astro_scanangle_ampl35_over_error` > 5 with P < 1 yr);
  - 56 by bootstrap;
  - 16 for inconsistent epoch RVs;
  - 4 for eclipses.

  This leaves 19 solid cases plus BH1 and BH2.
- **SB1:** significance > 20, `rv_n_good_obs_primary` > 20, G_RVS < 13.5, M2,min > 5 M☉,
  M2,min − 3σ > M1 + 3σ, and M2,min > 2 M1. That gives 8 systems, of which 1 is confirmed.
- **AstroSpectroSB1:** f_M,a > 2, giving 15 sources and 3 solid cases plus BH3.
- **Total:** 26 solid systems; the published table has 126 entries.

**Strengths.**
- Multiple independent spurious-orbit diagnostics.
- RV verification with FEROS, HERMES and SOPHIE.
- Explicit refuted and uncertain classes, whose numbers our Phase 1 control reproduced: 126 entries,
  26 / 29 / 71.

**Critical points relevant to NBS-01.**
1. **Channels excluded by construction.** The paper does not analyse acceleration solutions, trends,
   multiple orbits or resolved pairs, "which require an additional detailed analysis". Its own
   catalogue therefore says nothing about BHs in wide (P > baseline) or hierarchical systems. NBS-01's
   resolved-pair and acceleration searches target exactly this gap. Our simulator quantifies how much of
   the population sits there: see `SIMULATION_2026-12-11.md`.
2. **Mass-ratio cuts.** M2 > 2 M1, and f_M,a > 2 for the astrometric selection, remove BHs with massive
   luminous companions and all mass-gap objects. The paper says so itself (Wang et al. 2024 example).
3. **Pipeline-level incompleteness is not modelled.** BH27 (below) is a ~100 mas orbit that DR4 fitted
   as a single star with RUWE 6.2 and no acceleration solution. Gaia data can see such systems, but the
   NSS filters can drop them.
4. **Occurrence estimate.** About 10⁻⁷ dormant BH binaries per star in the P ≈ 2000 d range, and about
   10⁴ in the Galaxy. This is an order-of-magnitude scaling from 13 systems within 2.5 kpc under a
   thin-disc assumption, with no completeness correction.

   Our independent calibration gives a companion fraction of 2.8 × 10⁻⁴ (fiducial density;
   1.1 × 10⁻⁴ to 2 × 10⁻³ allowed) over P = 1 d to 10⁶ d. That is about 1 × 10⁻⁴ per two decades of
   period, which agrees in order of magnitude.
5. **Nearest system.** BH21 at about 200 pc: DR4 parallax 4.961 ± 0.114 mas, i.e. 201.6 pc (our Phase 1
   control).

## 2. El-Badry et al. (2026), *A magnetic white dwarf merger product orbiting the nearest known black hole* (Gaia BH27), arXiv:2612.05617

**Status.** v1 submitted 3 Dec 2026; **withdrawn** on 7 Dec ("pending consultation with collaborators").
It is unrefereed. The reason for withdrawal is not stated. **Read:** the abstract, Sect. 1, 2, 3.1 and
the opening of 3.2, and the "Several normal stars?" / "Multiple compact objects?" discussion. **Not
read:** the orbit-fit details, the WD spectroscopy section and the appendices.

**Claims as written (v1).**
- G = 17.95 blue WD (BP − RP = −0.27).
- Combined 16.3-yr orbit from Gaia DR4 epoch astrometry (114 transits) plus 3,538 ground-based
  astrometric measurements (SDSS, ZTF, Pan-STARRS1, DECam, CFHT; 1998–2026).
- An independent light-travel-time distance from a 21.7-min spin modulation in ZTF.
- M_BH = 8.9 ± 0.3 M☉, e ≈ 0.13, companion contributes < 3% of the light.
- **Distance 129 pc.**
- The authors themselves leave a BH+BH or BH+NS inner binary open.

**Our independent checks (Gaia archive, 2026-12-11).**

| | DR3 | DR4 |
|---|---|---|
| Solution | 5/6-p, RUWE 2.43 | 6-p single star, **RUWE 6.19** |
| Parallax (mas) | 8.14 ± 0.20 | 8.85 ± 0.42 |
| PM (mas/yr) | (−41.98, −78.15) | (−52.02, −66.30) |
| nss_acceleration_astro | — | none (matches the paper) |

The proper motion changes by **15.6 mas/yr** between the DR3 (2016.0) and DR4 (2017.5) single-star
solutions. That is consistent with orbital motion of order 40 mas/yr, as expected for a ~100 mas,
16-yr orbit. It is independent qualitative support for a large unmodelled orbit, but **not** for the
mass.

The single-star parallaxes (8.1 and 8.9 mas) differ from the paper's 129 pc (≈ 7.75 mas) by 2–2.6σ, as
expected when a large orbit is left unmodelled.

**Assessment.**
- The large astrometric orbit is real at the level we can check.
- The BH mass depends on the combined ground- and space-based orbit fit. That fit includes corrections
  for a bright neighbour's halo 49″ away (G = 8.3) and differential chromatic refraction of a very blue
  source, which are exactly the places where systematics hide.
- The withdrawal means the claim must not be treated as established.

**Consequence for our target.** If confirmed, BH27 (129 pc) replaces BH21 as the nearest known BH, and
"closer than BH21" stops being a sufficient bar. NBS-01 reports against both.

## 3. Nosirov, Bambi, Gao, de Bruijne, Jiang, Santangelo & Xie (2026), *Isolated black hole candidates within 15 pc in Gaia DR3*, arXiv:2601.14499 (v2, refereed)

**Read:** in full (14 pp.).

**Method.**
- All DR3 sources with ϖ > 66.67 mas: 1,071.
- Remove everything with a SIMBAD entry. This leaves 5 sources with no entry, plus one brown-dwarf
  candidate.
- Model the local clouds as 3-pc spheres filling about 12% of the volume (Zucker et al. 2025
  positions).
- Check for CatWISE, VLASS and RACS non-detections.

The authors themselves conclude that the sources are probably spurious astrometric solutions in the
crowded Galactic plane.

**Critique.**
- Selecting by "no SIMBAD entry" is a catalogue-completeness criterion, not a physical one. A faint
  source with a spurious large parallax lands in the sample by construction, and isolated BHs are
  *not* expected to be Gaia sources at all.
- The search is in effect a search for unexplained Gaia detections, not for lens or accretion
  signatures.
- Its value was as a test of DR3 astrometric reliability, which DR4 now settles.
- Reproduction and DR4 verdict: `NOSIROV_REPRODUCTION_2026-12-11.md` (all five candidates invalidated).

## 4. Literature used only as recalled background (not re-read for NBS-01)

These are labelled "recalled" wherever they are used, in `sim/pop_sim.py` and the simulation report:
- Galactic BH number ~10⁸ (e.g. Shapiro & Teukolsky; Olejak et al. 2020).
- Local stellar mass density ~0.04 M☉ pc⁻³.
- Bondi–Hoyle accretion and radiatively inefficient scaling (e.g. Agol & Kamionkowski 2002).
- Bondi suppression λ ~ 0.01–1.
- Fundamental plane (Merloni et al. 2003).
- eRASS1 and VLASS depths.
- Einstein-radius constant κ = 8.144 mas M☉⁻¹.
- Approximate MS mass–M_G relation.
