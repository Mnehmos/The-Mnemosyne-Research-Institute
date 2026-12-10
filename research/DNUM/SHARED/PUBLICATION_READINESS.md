# Publication-readiness matrix (created 2026-12-05, CLAUDE-DNUM CP07)

Status key: ✅ done · 🟡 partial · ❌ not started · ⛔ blocked. No preprint is to be submitted publicly without the
user's authorisation (Directive 12, item 3).

## P01 — Relativistic phase-space bounds on radiative capture by black holes

| Gate | Status | Evidence |
|---|---|---|
| Theorem 1 (Schwarzschild coefficients) verified | ✅ | CLAUDE E12/CP03; WORK CP08; NEON |
| Theorem 2 (a* = 0.9509791804174512) verified, 3 lineages | ✅ | WORK CP07; NEON CP06; CLAUDE E26/E26b |
| DEC-restricted numbers | ✅ | E26-C |
| External reviewer's fixes incorporated | ✅ | `PREPRINTS/P01/P01_v0.2.md` / `.pdf` (CLAUDE lineage) |
| Bibliographic verification | 🟡 | 7 of 15 references confirmed online, 1 more by arXiv only; 7 standard references not re-checked (table below) |
| Systematic prior-art review | 🟡 | scoped searches only (CP05, CP06, CP07); no citation-graph review in this lineage (WORK has a 63-record OpenAlex chain) |
| Reproducibility package | 🟡 | CLAUDE scripts E12, E22, E26, E26b in repo; WORK's theorem/screen scripts not in this repository (OQ-34) |
| Independent human mathematical review | ❌ | outstanding |
| Lineage merge of the WORK draft with v0.2 | ❌ | WORK must apply the same edits, or adopt v0.2 |

### P01 bibliography check (CP07)

| # | Reference | Status |
|---|---|---|
| 1 | Carter 1968, Phys. Rev. 174, 1559 | standard; not re-checked |
| 2 | Lindquist 1966, Ann. Phys. 37, 487 | standard; not re-checked |
| 3 | Younsi, Wu & Fuerst 2012, A&A 545, A13 | standard; not re-checked |
| 4 | Cunningham 1975, ApJ 202, 788 | cited in search results as the redshift reference; volume not re-checked |
| 5 | Bardeen, Press & Teukolsky 1972, ApJ 178, 347 | standard; not re-checked |
| 6 | Gates, Hadar & Lupsasca 2021, PRD 103, 044050 | ✅ (APS accepted-manuscript link) |
| 7 | Igata, Nakashi & Ogasawara 2020, PRD 101, 044044 | 🟡 arXiv:1910.12682 confirmed; journal citation not confirmed by search |
| 8 | Ogasawara & Igata 2022, PRD 105, 024031 | ✅ DOI 10.1103/PhysRevD.105.024031 |
| 9 | Macedo, Leite et al. 2013, PRD 88, 064033 | ✅ APS DOI; full author list not confirmed (shown as "et al.") |
| 10 | Thorne 1974, ApJ 191, 507 | standard; not re-checked |
| 11 | Wald 2001, Living Rev. Relativ. 4, 6 | standard; not re-checked |
| 12 | Gates, Hadar & Lupsasca 2020, PRD 102, 104041 | ✅ (second search) |
| 13 | Su, Guo, Yan & Chen 2024, EPJC 84, 733 | ✅ |
| 14 | Opatrný, Richterek & Bakala 2017, Am. J. Phys. 85, 14 | ✅ (added as related work) |
| 15 | Hsiao et al. 2021, MNRAS 506, 1723 | ✅ (added as related work) |

## Other tracks

| Preprint | Scope | Status |
|---|---|---|
| P02 | Compton/polarisation spectroscopy of returning radiation | 🟡 Kerr polarised transfer is the blocker (WORK CP08); CLAUDE E23 single-scattering only |
| P03 | Gravitational industrial economics (H17, H31–H36) | ❌ closed-form screens only (E24, E27–E30); needs a multiobjective break-even framework |
| P04 | Gravitational urbanisation and the Fermi paradox | 🟡 E33 population model + concealment ceiling (CP08); survey selection functions open |
| P05 | Ground thermal analogue | 🟡 unqualified; WORK hardware gate fails one preserved fault |
| P06+P09 (proposed merge) | Finite clock-domain computing: acceleration, communication and control | 🟡 E31 gives the quantitative core (mostly negative); NEON CP01 independently agrees. **Novelty frozen** until Reiss & Feng 2025 (arXiv:2510.00377) is read in full (OQ-43); NEON's Serial-Depth Theorem must carry the suspension caveat (C09-2). CP10 adds the time-scaling equivalence (CL-60), bound-unstable dilation (CL-61) and ratio emulation (CL-62); a possible earlier prior art (L27, OSF) must be checked |
| P07 | Physical limits of synthetic gravitational computing hardware | 🟡 E32 negative-results map; Hawking species factors and feeding open |
| P08 | Resource allocation in curved spacetime | ❌ no results |
| P10 | Comparative economics | ❌ no results; no costs invented |

### CP11 (2026-12-05)
- P04: E50 adds selection functions and far-IR; CL-70 narrowed. Still model-dependent; no real catalogue used.
- P06+P09: E47 gives the control cost (CL-75). Novelty is still frozen pending Reiss & Feng in full.
- P07: E46 cavity stability (CL-72–74). Idrissov 2026 is closest prior art for the single-shell threshold; publishable
  only after comparison (OQ-51).
- **No submission without explicit authorisation.**

### CP12 (2026-12-05)
- P07 (cavities): E52 adds the layered constructive example (CL-85). Still blocked on Idrissov 2026 full text (OQ-51) and non-radial stability (OQ-57).
- P06+P09 (orbital preservation): E55 shows passive Kerr orbits beat active station keeping for Gyr missions; narrows the claim.
- P01: E57 closes the ledger-level energy cycle; heat-sink identity is a candidate short note after a prior-art search.
- P04: E54 uses real survey limits but synthetic sources; real-catalogue work blocked (network).
- **No submission without explicit authorisation.**

### CP13 (2026-12-05)
- P07 (cavities): single-shell threshold reclassified as reproduced (Idrissov 2026, relayed). New core: the mass–redshift theorem (CL-97) and Newtonian non-radial thresholds (CL-98). Blocked on Idrissov eqs. 27–33 and relativistic non-radial work.
- P01 / P03: penalty function and étendue cap (CL-99, CL-100) are candidate short-note material after a prior-art search; errata CL-87-ERR and CL-79-ERR2 applied.
- P04: blind spot depends on survey coverage (CL-102); model-dependent.
- P06+P09: novelty frozen (Reiss & Feng relayed precedence).
- **No submission without explicit authorisation.**

### CP14 (2026-12-05)
- P07 (cavities): core result is now the sharp mass–redshift bound (CL-106) and the radial-pressure extension (CL-107). Finite-q shell criterion is prior art (Idrissov). Novelty check against Einstein-cluster and anisotropic-bound literature (MSR item 26) required before any claim.
- P01: normalisation reconciled (CL-109); E61 erratum CL-100-ERR applied. Candidate after a prior-art search.
- P03/P04: thermal economics (CL-111) model-dependent; NIR/optical gap (OQ-72).
- **No submission without explicit authorisation.**

### CP15 (2026-12-05)
- **Mass–redshift manuscript (proposed P10, mathematical):** premature. The DEC statement is false with radial tension (CL-114); the p_r ≥ 0 exponent ½ is proved only as ≥ ⅓ (CL-115). A paper needs (i) a sharp p_r ≥ 0 proof or (ii) a stability-restricted class (OQ-77), and (iii) reading Andréasson / Karageorgis–Stalker / 2411.14018 / gravastar literature (MSR 32). Current value: a careful note on matter-class dependence.
- P01: consistent after audit (CL-117); unchanged.
- P02-type energy note: renewable spin extraction is prior art (Li & Paczyński 2000); E75 cycles are a reproduction/extension, not a novelty claim.
- **No submission without explicit authorisation.**

### CP16 (2026-12-05)
- Mass–redshift paper: CL-114 is prior art (Lemos & Zaslavskii pits); any manuscript must centre on the matter-class map plus a proved proper-resource bound (OQ-83), not on the ADM-mass bound alone.
- **No submission without explicit authorisation.**

### CP17 (2026-12-06)
- Resource-bound note: PR02.1 identity is standard structure; PR02.2/PR02.3 bounds are correct but not sharp. A publishable result needs a proof of CL-127 (OQ-87) or an equivalent C_max-free proper-mass bound.
- **No submission without explicit authorisation.**

### CP18 (2026-12-06)
- CL-127 is now a theorem with an explicit calibration certificate (E83) — a publishable candidate (short note: C_max-free proper-mass bound for extreme redshift). Before any draft: read Visser 2003, Ivanov 2002, Andréasson 2006 in full (blocked); prove embedded thin shells directly (OQ-90).
- E84/E85 are negative or model-dependent results; suitable only as supporting material.
- **No submission without explicit authorisation.**

### CP19 (2026-12-06)
- CL-127 has a standalone proof (`MATH/CL127_proof.md`) verified independently (E86); embedded thin shells closed (OQ-90). Private outline `PREPRINTS/P02/P02_outline_PRIVATE.md`.
- Blocking items before any draft is considered submittable: full-text prior art (Visser 2003, Ivanov 2002, Andréasson 2006/2008, Karageorgis & Stalker 2008) — still blocked by the network policy; κ (OQ-89) can be stated only as bounds.
- E89–E92: model-dependent / negative results; supporting material only.
- **No submission without explicit authorisation.**

### CP20 (2026-12-06)
- P02 private draft v0.1 (`PREPRINTS/P02/P02_draft_v0.1_PRIVATE.md`): surface layers now exact via Israel conditions; κ bracket 0.354–0.497; stability-restricted shell class. Still blocked on full-text prior art and human proof check.
- E97–E101: model-dependent or bounding results; the enclosure sink bound (CL-152) and NEC criterion (CL-153) may merit short notes after prior-art review.
- **No submission without explicit authorisation.**

### CP21 (2026-12-06)
- P02 private manuscript v0.2 (`PREPRINTS/P02/P02_manuscript_v0.2_PRIVATE.md`): full hypotheses, analytic β > 0 certificate, three-line layer lemma, analytic sharpness construction (CL-162). Still blocked on full-text prior art and an independent human proof check.
- E102/E103 results (CL-154–157) are model-level; possible short note only after prior-art review (L76, L80).
- **No submission without explicit authorisation. P01 and P02 private.**
- (CP22, 2026-12-06) κ_DEC counterexample (CL-166) is numerical, triple-checked; before any write-up it needs an interval-validated certificate, a literature search on optimal DEC redshift bounds, and independent human review. P02 §10 updated. **No submission without explicit authorisation. P01 and P02 private.**
- (CP23, 2026-12-06) Closed-form counterexample interval-verified (CL-167), but: Bondi-line prior art unread (L82, MS 51), causal-material question open (OQ-102, CL-169), stability untested (E113a), no independent human review. PRS08 §VIII's suggested title is not adopted. **No submission without explicit authorisation. P01 and P02 private.**
- (CP24, 2026-12-06) E119/E120 part-1 results are model-level and likely overlap known literature (L83, L84). Nothing publishable. **No submission without explicit authorisation. P01 and P02 private.**
- (CP25, 2026-12-07) E127–E129, E133 p1 are model-level results that very likely overlap known literature (L85–L88). Nothing publishable. **No submission without explicit authorisation. P01 and P02 private.**
- (CP26, 2026-12-07) E127b (exact period series) is a clean mathematical result but its integral is likely treated in the qOS literature (L89, unread). E128b's sign criterion may overlap or conflict with EPJC 2024 (unread). Nothing publishable before reading. **No submission without explicit authorisation. P01 and P02 private.**
- (CP27, 2026-12-07) E144's proof (CL-182) is clean mathematics but likely overlaps qOS/LQG literature (L89, unread). E145/CL-183's regular DTR identity and the CP26 correction are probably standard (Ori-type analyses, L90, L93 unread). CL-187 is conditional on 2-D semiclassics. Nothing publishable without reading L93–L95. **No submission without explicit authorisation. P01 and P02 private.**
- (CP28, 2026-12-07) CP28 corrects three CP27 statements (E-CP28-1…4). Lemma W, the M_crit identity and the CI18 junction analysis are standard-technique results that very likely overlap known literature (L95, L96 unread). The central exclusion (CL-194) is conditional. Nothing publishable. **No submission without explicit authorisation. P01 and P02 private.**
- (CP29, 2026-12-07) Lemma E, Corollary T, the homogeneity lemma and X29 use standard techniques and very likely overlap Hayward 1996, Borde 1997 and the thick-wall literature (L97, unread). E-CP29-1 corrects a label in CP25–CP28. Nothing publishable. **No submission without explicit authorisation. P01 and P02 private.**
- (CP30, 2026-12-07) CP30 withdraws the CP29 causal-front claim (E-CP30-1) and fixes a memo window text (E-CP30-2). Lemma E′, Lemma W_c and Prop H are standard-technique results likely to overlap Hayward, Easson and the Einstein–Cartan literature (L98, unread); categorised in the E180 matrix (no percentages). Readiness order P02 > P03 > P01, all pending literature reading and external review. **No submission without explicit authorisation. P01 and P02 private.**
- (CP31, 2026-12-07) P02 independently re-verified (E192) and a standalone statement prepared for external expert review (`MATH/P02_standalone_statement.md`); prior art still unread. H+ classified as a reproduction of the phantom-divide mechanism (not added). Matrix 44 rows (3/8/13/6/3/1/10), potentially original 9. Order P02 > P03 > P01. **No submission without explicit authorisation. P01 and P02 private.**
- (CP32, 2026-12-07) Three errata (E-CP32-1…3), CL-215 withdrawn as a physical exclusion. CP32 results are reproductions or applications (E204 matrix 55 rows: 4/12/17/6/3/1/12; potentially original still 9). H+ stays category 2. P02 unchanged; P03 re-verified by the suite; QGC manuscript not evaluated (unavailable). Order P02 > P03 > P01. **No submission without explicit authorisation. P01 and P02 private.**
- (CP33, 2026-12-07) Four errata (E-CP33-1…4), CL-221 withdrawn. CP33 results are reproductions, applications, classifications or withdrawals (E218 matrix 69 rows: 6/17/21/6/3/3/13; potentially original still 9). QGC CP01–CP05 not supplied (MS 74), not integrated. Order P02 > P03 > P01. **No submission without explicit authorisation. P01 and P02 private. No novelty claimed.**
- (CP34, 2026-12-07) Three errata (E-CP34-1…3): CP33 "no energy bias" withdrawn; q ≥ 4 qualified; E215 terminal/sterile qualified. CL-229 upgraded to proof (principal-derived). CP34 results are reproductions, verifications or established mechanisms (E228 matrix 79 rows: 7/22/24/6/3/3/14; potentially original still 9). QGC CP01–CP08 imported as a separate lineage. Order P02 > P03 > P01. **No submission without explicit authorisation. P01 and P02 private. No novelty claimed.**
- (CP35, 2026-12-07) Four errata (E-CP35-1…4); CL-239 "radiation-driven" withdrawn (E232). CP35 results are reproductions, textbook checks or applications (E242 matrix 89 rows: 10/24/27/6/3/3/16; potentially original still 9). Radiation-pressure selection not claimed. QGC CP09–CP10 imported as a separate lineage; QGC originality audits belong to QGC. Order P02 > P03 > P01. **No submission without explicit authorisation. P01 and P02 private. No novelty claimed.**
- (CP36, 2026-12-08) Two corrections (E-CP36-1: 3D R_c = 2σ/ΔP; E-CP36-2: selection mechanism located in wall excitations); no withdrawals. CP36 results are reproductions, textbook checks, reconstructions or applications, plus one potentially original extension (E243d all-m bound, unverified) (E250 matrix 101 rows: 13/27/32/7/3/3/16; potentially original 10). PRS23 handoff not received (MS 79). Order P02 > P03 > P01. **No submission without explicit authorisation. P01 and P02 private. No novelty claimed.**
- (CP37, 2026-12-08) Corrections E-CP37-1/2/4 and one withdrawal (E-CP37-3: square suppression ≠ connectivity). CP37 results are reproductions, applications or standard GR, plus one potentially original extension (E253 low-density degeneracy rule, unverified) (E262 matrix 121 rows: 14/28/38/8/3/4/16; potentially original 11). Registered failures kept (E254b, held-out models, E255b, E256a/c, E257a/b/c, E258a). PRS25 handoff not received (MS 80). Order P02 > P03 > P01. **No submission without explicit authorisation. P01 and P02 private. No novelty claimed.**
- (CP38, 2026-12-08) Errata E-CP38-1…4 (scope extension, chart clarification, QGC17 stale-cache record, CP37 matrix total 111). CP38 results are reproductions (S(N,L), Nariai limits, thermal integrals), elementary combinatorics/locality facts likely folklore, standard GR, and model-level numerics; E265 (low-density combinatorics) remains the best-developed candidate, originality unverified (L106 unread). Matrix 123 rows 14/31/45/10/3/4/16; potentially original 13. P02 > P03 > P01 unchanged; P03 has no manuscript. **No submission without explicit authorisation. P01 and P02 private.**
- (CP39, 2026-12-08) Errata E-CP39-1 (E273 Γ is a second moment) and E-CP39-2 (registration defects). CP39 results are elementary combinatorics (torus bisection, additivity of local energies), reproductions (E288) and standard balances (bag-type shell); no new publishable claim. P02 > P03 > P01 unchanged; no submission.
- (CP40, 2026-12-08) Errata E-CP40-1 (CP39 1.7× → 1.6×) and E-CP40-2 (PRS30 vacuum-selection language → single-packet recoil). CP40 results are an exact elementary census (E293), standard Markov-chain facts applied to the model (E294), an idealised-membrane extension of a classical GR problem (E296, literature check required), driven-work bookkeeping (E299) and dimensional engineering (E300); no new publishable claim. P02 > P03 > P01 unchanged; no submission.
- (CP41, 2026-12-08) Errata E-CP41-1…5 (C7 lab estimate; E310c prediction; E306b ill-posed; E306d normalisation; invalid/failed runs kept). CP41 results are reproductions of textbook GR/astrophysics (Peters–Mathews, BPT ISCO, Penrose, Gertsenshtein, patched conic, Birkhoff) and model-level numerics (E306 back-reaction, E311 controlled shell); no new publishable claim and no novelty claimed. The engine atlas is an internal engineering survey. P02 > P03 > P01 unchanged; no submission.
- (CP42, 2026-12-09) Errata E-CP42-1…4. CP42 Track A results reproduce textbook astrodynamics, tides, lensing and linearised GR (L110, recalled); no new publishable claim. Track B: the C200_19 effect is now replicated, dt-converged, broad in (P, a_max) and carried by the friction term — a robust model-level result of a prescribed-background toy, not a cosmogenesis claim; publishable only after the CP43 theory (OQ-180) and literature check. P02 > P03 > P01 unchanged; no submission.
- (CP43, 2026-12-09) Errata E-CP43-1…3. Track A: tether Jacobi identity, moon-sink partition 1 − n/Ω and the tether-displaced co-orbital equilibrium at Io are elementary conservation/CR3BP results consistent with principal-reported literature (L111, not read); no novelty claimed. Track B: net-energy-removal hypothesis falsified; mechanism open. P02 > P03 > P01 unchanged; no submission.
- (CP44, 2026-12-09) Errata E-CP44-1…3. Track A: model-level system study (OML tether, moon choice, fleet bounds, scheduled-current stabilisation post hoc), built on recalled plasma parameters and consistent with principal-reported literature (L112, not read); no novelty claimed. Track B: matched-work control and phase scan exclude net friction work; response is not perturbative in its odd part; still a prescribed-background toy, not a cosmogenesis claim. P02 > P03 > P01 unchanged; no submission.
