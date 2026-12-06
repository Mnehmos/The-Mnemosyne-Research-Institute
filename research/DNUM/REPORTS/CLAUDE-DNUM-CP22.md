# CLAUDE-DNUM Checkpoint 22

*2026-12-06. Verification of Principal Research Synthesis 07 and first results of Verification Order 07. Private; nothing submitted; no novelty claimed.*

![CP22 overview](../FIGURES/CLAUDE-DNUM-CP22_overview.png)

## Headline

**The conjecture κ_DEC = 4/(5 ln 5) is false.** This is a numerical result: three independent computations agree, but it is not validated with interval arithmetic.

The counterexample is a static, spherical configuration satisfying the DEC everywhere:
- a pressure-dominated shell at the cavity wall;
- a thin anisotropic envelope (Δr ≈ 0.096 R_c) whose tangential pressure nearly equals its energy density;
- a second, nearly saturated shell;
- vacuum outside.

It gives κ = 0.494202 at saturation. A strict-interior certificate, with every DEC margin ≥ 4×10⁻⁴, gives κ = 0.494524. The single-shell value is 0.497068.

The bracket is now **0.35355 ≤ κ_DEC ≤ 0.494202**. The exact value is open. The principal's hypothesis in PRS07 §I.01 is falsified. The write-up is `MATH/kappa_DEC_counterexample.md` (PDF).

## 1. VO07 E112: global cavity constant

**Part 1 (post-CP21): theorem.** Every finite tower of DEC thin shells separated by vacuum satisfies M_p ≥ (4/(5 ln 5)) R_c ln D (CL-164). The theorem still stands. The counterexample needs continuous matter, which the theorem excludes.

**Part 2: E104 hybrid search, run 3.** The rejection criteria were fixed in C22-3 before the result was read.

| Family | Seed | κ (E104) | κ (E112b) | E112c (Einstein tensor) | Verdict |
|---|---|---|---|---|---|
| free | 1 | 0.4970674 | 0.4970674 | — | admissible, κ ≥ κ₀ − 10⁻⁶ |
| free | 2 | **0.4942016** | 0.4942016 | κ agrees to 10⁻¹², DEC holds | **counterexample** |
| free | 3 | **0.4942023** | 0.4942023 | agrees, DEC holds | **counterexample** |
| tension | 1 / 2 | 0.4971279 | 0.4971279 | — | admissible, κ > κ₀ |
| pressure | 1 | **0.4942831** | 0.4942831 | agrees, DEC holds | **counterexample** |
| pressure | 2 | **0.4942053** | 0.4942053 | agrees, DEC holds | **counterexample** |
| stiff | 1 / 2 | 0.4945272 / 0.4945257 | reproduced | — | κ < κ₀, but one tangential knot sits exactly on its search bound (4.0); excluded by the pre-set strict-bounds rule |

Points to note:
- Four seeds in two families (free and pressure) independently converge to the same structure.
- The metric-level check (E112c) rebuilds the metric, recovers ρ, p_r and p_t from the Einstein tensor to ≤ 2×10⁻⁵ of the peak density, and recomputes the shell stresses from the jump in extrinsic curvature.
- The stiff family lands at 0.4945 as well, but under the pre-set rule it does not count. The rule was not relaxed.

**Failed methods, all kept:**
- Run 1: an unbounded Nelder–Mead polish produced spurious κ of 0.29–0.42.
- Run 2: hard-clamp chattering in the tension family left those jobs still in their initial population after 3 h; the run was stopped and its results lost (C22-5).
- The quick shell-tower search hit round-off at R ~ 10¹⁴.
- E112b initially re-encoded a neighbouring configuration through the discontinuous q₊ grid index. It was amended to verify the claimed q₊, and this is documented in C22-6.

**Part 3 (queued):**
- more knots and layers;
- an interval-validated certificate;
- a variational analysis of the thin-envelope structure;
- stability of the minimiser.

## 2. PRS07 verification issues

| Issue | Outcome |
|---|---|
| E107: 5.95 vs 5.879 M⊕/Gyr | **Our defect.** Floating-point round-off: ΔM/M ~ 2×10⁻¹⁴ was integrated in absolute M. v2 integrates offsets and gives 5.8793 = P·t/c² to 4×10⁻¹⁶; the other rows are unchanged to ≤ 3×10⁻¹⁰. Erratum CL-160-ERR; v1 output preserved. |
| E104 incomplete | Completed (run 3); see §1. |
| "Galaxy-integrated searches cannot detect" too categorical | Accepted. Narrowed to bolometric, galaxy-integrated photometry (CL-161-ERR). Spectral, resolved and time-domain detection were not modelled. |
| Blank in PRS07 §I.02 | R ≈ 4.26 M at the E105 boundary 2M/R = 0.469. |
| EHT rings | Status moved from *recalled* to *principal-verified*; the primary papers are still unread. |
| Inner-extremal semiclassical instabilities | Recorded as prior art (L81, MISSING_SOURCES 49). Supports "necessary, not sufficient". |
| Two byte-identical audit PDFs | Agreed: one audit. |

The arithmetic re-checks are in C22-0: the widget values, the 59 % and 43× figures in E106, and the 26.09 kyr latency.

## 3. VO07 E117: self-powered starved hosts

The rejection criteria (R1–R4) were fixed in advance, and none fires (CL-165):
- **Flux supply (R1).** 10²⁶ W of Blandford–Znajek power from a magnetically arrested inflow needs only λ ≈ 3×10⁻¹⁶ – 8×10⁻¹⁵ Eddington for a 10⁹ M☉ host. That is at least 7 orders of magnitude below E106's assumed natural inflow.
- **Inflow radiation (R4).** The inflow's own radiation is negligible.
- **Spin (R3).** Spin persists far beyond 1 Gyr for λ ≤ 10⁻⁵; the e-fold time is at least 4×10¹¹ yr.
- **Flux held without inflow (R2).** This needs B_H ≈ 50–70 T, i.e. ~GPa confinement, at 10 M☉, but at most 10⁻⁴ T for supermassive hosts.

The open problem is coupling the load to a jet or BZ circuit (OQ-101), not supply. The GRMHD coefficients were recalled, not re-read (MISSING_SOURCES 50).

## 4. Status of the rest of VO07

E113–E116 and E118–E121 are queued:
- E119 and E120 are critical.
- E121's literature audit is blocked by the source restrictions (arxiv.org is refused).
- An independent human proof check cannot be done by this layer.

## Integrity

**Tests:** `TESTS/test_cp22_regressions.py` has 5 tests:
- the E107 v2 exact deposit;
- the E112b checker;
- the E117 rejection tests;
- the E104 tension no-chatter case;
- the κ counterexample certificate, re-evaluated and re-checked.

The full suite passes: 172 tests. That includes the E104 test, which had been pending at CP21.

**Ledgers:**
- claims CL-160-ERR, CL-161-ERR, CL-165, CL-166;
- OQ-89 updated; OQ-101 opened;
- MISSING_SOURCES 49–50; PRIOR_ART L81;
- registry entries for E104 run 3, E107 v2, E112b, E112c, E117 and T-CP22.

**P02 (private).** §10 is updated to state that the conjecture is false, with the narrowed bracket. Nothing has been submitted and no novelty is claimed.
