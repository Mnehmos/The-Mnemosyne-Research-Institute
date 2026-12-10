# C40 — Intake of Principal Research Synthesis 32 / Verification Order 22

*CLAUDE-DNUM, 2026-12-08. Private; nothing submitted; no novelty claimed. The QGC, Claude, NEON and Principal lineages are kept separate.*

**Inputs.**
- PRS32 is archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-32.md`. No attachment arrived. The following were not received and nothing was filled in:
  - the interactive shell widget;
  - the network-comparison and physical-principle figures;
  - the §8 list of "three distinct forms of environmental protection";
  - the linked DOI and inspirehep records;
  - two pieces of inline mathematics ("decreasing approximately as ." and "surface tension ,").
- **Still missing (MS 82):**
  - PRS31 (new), PRS10, PRS14, PRS24, PRS26–28;
  - the CP17 600-run audit;
  - QGC18.

  CP40 makes no cross-lineage claim.

**Pre-registration.**
- `CLAUDE/VALIDATION/CP40_preregistration.md` was committed (fc7c8f1) before any CP40 run. E293–E301 were verified unused.
- There is no H40-8; the numbering skips it, and nothing was registered under it.

**Literature.** No external record was read in this session. Every external fact below is *recalled* or *principal-reported*, and is labelled.

**Reproducibility (PRS32 §11).** The principal could not certify CP39's 306 tests without the source package. CP40 ships a reproducibility archive: code, data, tests, figures and a `SHA256SUMS` manifest for CP39 and CP40, with a one-command test run. See §5.

---

## 1. Claim-by-claim audit of PRS32

| # | PRS32 statement | Verdict | Evidence |
|---|---|---|---|
| 1 | 306 passing regression tests | **Confirmed** (CP39 full suite) | CP40 adds `TESTS/test_cp40_regressions.py`; see the report for the new total |
| 2 | Complete cosmogenesis 0/12; reflective-wall replication 12/12 above threshold | **Confirmed** | CP39 E288 |
| 3 | k_min = L^(d−1) = N^((d−1)/d) "for the tested even-sided tori" | **Confirmed, with scope stated correctly** | CP39 E283 |
| 4 | Mean distance 16 → 5.6 at L = 32; 12/12 runs connected | **Confirmed** | CP39 E284c |
| 5 | π-flux raises P_conn "approximately 59 %" at N = 80, K₀ = 0.1 | **Confirmed** (0.3364/0.2108 = 1.596) | CP39 E285. **Erratum E-CP40-1:** CP39's own KISS line said "about 1.7×"; the correct figure is 1.6×. Data and the results line were right |
| 6 | "continued decreasing approximately as ." (exponent lost) | **N^(−1/2)** (CP39 fitted form M2) | Preserved as received |
| 7 | Short-span shortcuts preserve sharp long-wavelength modes; "the existing local energy charges the same price for every sufficiently long shortcut" | **Confirmed** (CP39 E286a post hoc, E287) | CP40 E294 now tests an intrinsic, reversible distance kernel (§3) |
| 8 | Flat-space shell: R_eq = (a/8πσ)^(1/3), E_rad = 2E_wall, E″ = 24πσ; widget R_eq = 0.3414, E_min = 4.3938, 66.67 % | **All confirmed** | Recomputed: (1/8π)^(1/3) = 0.34139; E = 4.3938; E″ = 8πσ + 2a/R³ = 24πσ. E296a reproduces the flat limit (Laplace p = 2σ/R) to 1.1 × 10⁻⁴ |
| 9 | p(T) = 4σ_SB T⁴/3c table | **Confirmed** | E300: 2.52 × 10⁻⁴, 2.52 and 2.52 × 10⁴ Pa to < 0.1 %. The 300 K row "0.000002 Pa" is 1 significant figure of 2.04 × 10⁻⁶ |
| 10 | "Trapped radiation can stabilize an idealized spherical environment against collapse" | **Confirmed in GR for the idealised membrane, with limits** | E296. Static, radially stable equilibria exist up to 2M/R = 0.51; equilibria exist only for σ ≤ 0.0174 ρ_c^(1/2). The membrane saturates the NEC and violates the SEC. Leakage shrinks the shell and lowers its compactness |
| 11 | Sorkin–Wald–Zhang 1981 is "a suitable established foundation" | **Agreed** (*principal-reported* citation; not read here) | E296's rigid-box turning point is 2M/R = 0.4926. This is consistent with the *recalled* literature value ≈ 0.49 for self-gravitating radiation in a box. No other SWZ result was compared |
| 12 | Quantum Graphity (Konopka, Markopoulou, Severini 2008) as precedent | **Agreed; comparison in §4** | *Principal-reported* citation; recalled content only |
| 13 | Cycles: 13.1 % selection reduction, 83.7 % more boundaries, 16.0 % more heating; 1/3 periods significant; energy threshold failed incl. static | **Confirmed** (CP39 E290/E291) | CP40 E297 repeats with exact discrete energy and heat-matched controls (§3) |
| 14 | "Could cyclic expansion function as a cosmic engine? … not as a demonstrated autonomous energy source" | **Agreed; E299 quantifies it** | All load work comes from the agent prescribing a(t) (§3) |
| 15 | "the established result is single-packet recoil reversal, not demonstrated ensemble selection" (VO22) | **Adopted; erratum E-CP40-2** | See §2 |

## 2. Errata and corrections

- **E-CP40-1 (Claude lineage, CP39 KISS).**
  - "About 1.7× likelier" should read **1.6×** (0.3364/0.2108 = 1.596).
  - The CP39 file is unchanged; the correction is recorded here and in the claims ledger.
- **E-CP40-2 (Principal lineage, PRS30).**
  - PRS30's "Radiation can reverse vacuum selection" is **corrected** to: *radiation packets can reverse the recoil direction of a single three-vacuum scalar-field wall* (CP37 E257, CP38 E275, CP39 E288; 12/12 above band).
  - No ensemble or quench run has shown selection reversal, and CP40 does not attempt one (registered as not attempted).
  - CP40 E295 also shows that the composite wall cannot be pinned at the E288 width within the registered κ range. The single-packet result therefore still rests on an unpinned wall.
  - The PRS30 file is unchanged.
- CP25–CP39 files are unchanged (see the manifest).

## 3. CP40 results in brief

*Each row reports the registered verdict first. Post-hoc material is labelled.*

| Exp. | Registered verdict | What it means for PRS32 |
|---|---|---|
| E293 census | thermodynamic disfavour at N = 64: **T**; H40-1 **F** | A single lattice is a minority of E_loc = 0 states for N ≥ 64 (P₁ = 0.43 → 0.06 at 144). PRS32's "formation" question has an exact thermodynamic part |
| E293 sampling | kinetic **F** (2/3 legs) | No E = 0 at N ≥ 50 and strong hysteresis (melt 1.91; cooled glassy 0.88–1.09), but tempering reached 0.12 N, under the 0.3 N floor. The torus *is* found at N = 30. Formation fails for both reasons, at different sizes |
| E294 | H40-2 **T**; E294d **F** | Reversibility enforced: the ensemble is unchanged and only the clock changes. Metric preservation = frozen dynamics. Uncapped spans forbid formation (reducible); the naive kernel is a nonequilibrium drive |
| E295 | H40-3 **F** | The plateau width is not pinned in the registered range |
| E296 (priority) | H40-4 **T** | Radially stable GR radiation shells exist to 2M/R ≈ 0.51 for an idealised membrane (SEC-violating, NEC-saturating). Leakage leads away from a horizon |
| E297 | H40-5 **F** | Cycles do not regulate selection beyond heating to the registered standard; one arm (C200_19) shows an effect whose dt-robustness is open |
| E298 | H40-6 **T** | CP39 E284 conclusions hold outside the symmetric sector (4 families) |
| E299 | H40-7 **T** | Positive load work exists, but it is **driven** by the prescribed metric. "Autonomous energy" language is not supported |
| E300 | checks **T** | Requirements table: two conventional architectures (planetary, orbital); BH sink and gravitating shells speculative |
| E301 | H40-9 **F** | No combination formed a lattice; the geometric (distance-suppression) factor makes annealing *worse* |
| Matrix | H40-0 stands | Only N = 30 formed (tempering, small and thermodynamically favourable); persistence came only from freezing |

## 4. Relation to Quantum Graphity (literature: *principal-reported* citation, *recalled* content)

- **What is recalled.**
  - Konopka, Markopoulou and Severini (2008) consider graphs on a fixed vertex set, with edges as quantum degrees of freedom.
  - Their Hamiltonian has a valence term favouring a preferred degree, terms weighting short closed paths, and interaction terms.
  - At high temperature the ground state is highly connected (close to complete). The low-temperature phase is proposed to be ordered, low-valence and local. This transition is often called "geometrogenesis".
  - Later work in that line studied the statistical mechanics and low-temperature properties. Recalled title: Caravelli and Markopoulou, "Properties of quantum graphity at low temperature", 2011. **What it concluded about reaching ordered states is not reliably recalled and is not used here.**
- **How DNUM's relational models differ (internal).**
  1. DNUM's E_loc is a *square-complex* energy: it rewards every edge lying on exactly two 4-cycles and no triangles. It does not count closed paths of all lengths.
  2. Degree is fixed by the 2-switch move set rather than by a valence potential.
  3. CP40 E293 computes the exact zero-energy census, so "formation" has a thermodynamic baseline.
  4. CP40 E294 enforces detailed balance for a distance-dependent rearrangement kernel.
- **What the comparison shows (internal).**
  - The DNUM question "does an ordered local phase form?" has two separable answers, both specific to E_loc:
    - **Kinetic:** E293 sampling (§3).
    - **Thermodynamic:** E293 census. **At N ≥ 64 a single connected lattice is not even the majority of zero-energy states:** P₁(64) = 0.43, falling to 0.06 at N = 144.
  - This thermodynamic statement is specific to E_loc's additivity over components (CP39 E287) and has no recalled QG analogue.
- **Novelty.** None is claimed. A literature check against the actual QG papers (not recalled summaries) is required before any statement of difference is used externally (MS 82).

## 5. Reproducibility archive

- **Archive:** `ARCHIVES/CLAUDE-DNUM-CP40_reproducibility.tar.gz` (15 MB, sha256 `73c0d334e26e7316a8ed9e698713c12a236bc61ed11beca9df5f91d6140668f6`).
- **Contents:** CLAUDE/ (all experiment code, pre-registrations, memos as snapshots), DATA/ (all result files; run logs stay in the repository under `DATA/logs/`), TESTS/, and QGC/ and MATH/ (read by two legacy tests). It also contains `README_REPRO.md` and `SHA256SUMS` covering every member.
- **One-command check:** `tar -xzf CLAUDE-DNUM-CP40_reproducibility.tar.gz && cd dnum && sha256sum -c SHA256SUMS && python3 -m pytest -q TESTS`.
- **Result on extraction:** 316 pass in a fresh directory (numpy, scipy, mpmath, matplotlib, pytest; no network). This answers PRS32's note that the 306-test claim could not be certified without the source package.
- **Builder:** `CLAUDE/EXPERIMENTS/make_repro_archive_cp40.sh` (deterministic: sorted names, fixed mtime and owner; self-verifies by extraction).

## 6. Missing inputs (MS 82)

- PRS31.
- The §8 three-form protection list; E301 used the directive's "geometric, thermal and temporal".
- The figures and the widget.
- The DOI and inspirehep records.
- PRS10, PRS14, PRS24, PRS26–28.
- The CP17 600-run audit.
- QGC18.
