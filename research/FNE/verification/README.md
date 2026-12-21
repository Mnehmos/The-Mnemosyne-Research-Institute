# FNE-V: independent mathematical verification campaign (Claude lineage)

This is an independent referee audit of the Fermionic Negative Energy claims in the Ernest archive and the Campaign II
reports. The implementation and the derivations are my own. Agreement with another lineage is recorded, but is never
used as evidence. Nothing here is submitted or published, and no merge is requested.

## Contents

| file | content |
|---|---|
| `VERIFICATION_RECORDS.md` | per-claim referee records VR-01 … VR-14, with verdicts and an access register |
| `PROOFS.md` | independent proofs: spin decoupling, quasi-free bounds, transverse averaging, reflected sheets, the temporal-UV unboundedness theorem, moment restoration |
| `DEPENDENCIES.md` | dependency graph (mermaid) linking each claim to its assumptions and support |
| `lean/` | Lean 4 + Mathlib (v4.36.0): 10 machine-checked lemmas, no `sorry`, standard axioms only (`results/v04_lean_axioms.txt`) |
| `code/v01_cp084_certificate.py` | interval-arithmetic verification of the CP084 rational certificate |
| `code/v02_symbolic_identities.py` | sympy checks S1–S6 |
| `code/v03_iso4d_particle.py`, `v03b_m2_refine.py`, `v03c_sector_traces.py` | isotropic 4-D Gaussian, particle sector: calibration, mass scan, grid refinement |
| `code/v03d_full_bdg.py` | independent full-Fock (BdG) infimum including pair creation |
| `code/v05_cp085_operator_inequality.py` | CP085 operator inequality K ≥ −Q and the constants C_n, C_p, C* |
| `results/` | JSON outputs and logs for every run |

## Headline verdicts

| # | claim | verdict |
|---|---|---|
| VR-01 | CP084 DSNEC counterexample and rational certificate | **VERIFIED** (interval arithmetic; all printed digits reproduced) |
| VR-02 | Exact spin decoupling | **CONFIRMED**: independent proof; core identities Lean-checked |
| VR-03 | Full-Fock BdG trace formula | **REPAIRABLE**: correct in finite dimension; the continuum needs HS and trace hypotheses |
| VR-05 | Rank-4 covariance not sufficient | **CONFIRMED** for the unbounded rows (Theorem 5) |
| VR-06 | f_t ∈ H² necessary for boundedness | **NOT ESTABLISHED**: Ḣ^{3/2} is proven necessary, and the checkpoint's own rates fit H^{3/2}; α ∈ (2, 5/2] is open |
| VR-07 | 4-D Gaussian optimum −2.3242e-4 | pair sector **CONFIRMED** (0.06%); particle sector **DISCREPANT** (8.6%); my total is −2.4643e-4 |
| VR-08 | particle backflow ∼ e^{−c(mσ)⁴}; pair creation dominates for mσ ≳ 1 | **REFUTED**: an explicit m = 2 eigenvalue is 6×10⁶ times the claimed particle-sector total; pairs are about 1% at m = 2, and the checkpoint's pair values themselves agree with mine |
| VR-10 | moment restoration (p ≥ 3) | necessity **CONFIRMED** (Lean); sufficiency **NOT ESTABLISHED** |
| VR-11 | "3D anisotropy subtlety" | **REFUTED**: the missing-transverse and missing-longitudinal cases are interchanged |
| VR-15 | CP085 energy-constrained bound, C* = 0.02298 | **VERIFIED**: independent re-derivation; the key operator inequality gets an exact proof (Lemma 7) |
| VR-14 | FNE-001–014, G01–G04, CII-04, universal checkpoint | **NOT AUDITED**: not present in the repository |

## Original contributions

1. **Theorem 5 (temporal-UV criterion).** If ∫ω³|f̂_t(ω)|² dω = ∞, under a mild regularity hypothesis, then T_vv(f)
   is unbounded below on finite-particle states, for any mass. The proof uses explicit BCS packet products and covers
   box, cusp, two-pole, S³ and Gamma (α ≤ 2) sampling.
2. **Transverse-averaging lemma.** Omitting a transverse direction keeps the one-particle infimum bounded by the 2-D
   DSNEC one-particle value. This gives the correct missing-direction classification.
3. **Lean formalization** of the Dirac good-component identities behind spin decoupling, valid for every momentum and
   mass, together with the algebraic lemmas used in the bounds.
4. **Independent full-Fock 4-D Gaussian computation**, evaluated with E0 = −Tr(P₊M⁻P₊) − Tr(P₋M⁺P₋), which needs no
   divergent sea subtraction.

## Reproduction

```bash
cd research/FNE/verification/code
python3 v01_cp084_certificate.py ../results/v01_cp084_certificate.json
python3 v02_symbolic_identities.py ../results/v02_symbolic_identities.json
python3 v03_iso4d_particle.py ../results/v03_iso4d_particle.json
python3 v03b_m2_refine.py ../results/v03b_m2_refine.json
python3 v03c_sector_traces.py ../results/v03c_sector_traces.json   # ~40 min on 4 cores
python3 v03d_full_bdg.py ../results/v03d_full_bdg.json 0,1,2       # ~1.5 h on 4 cores
python3 v05_cp085_operator_inequality.py ../results/v05_cp085_operator_inequality.json
cd ../lean && lake exe cache get && lake build && lake env lean Check.lean
```

Versions: Python 3.13.18, numpy 2.5.3, scipy 1.18.1, sympy (see `VERSIONS.txt`), mpmath 1.3.0, Lean 4.36.0,
Mathlib v4.36.0.

---

## Addendum, 13 Dec 2026: status reclassification and second audit

- **Status labels.** Labels in this file and in `VERIFICATION_RECORDS.md` / `PROOFS.md` ("VERIFIED", "CONFIRMED",
  "PROVEN (sketch)") are superseded by `CLAIM_LEDGER.md`. It uses the classes ESTABLISHED, PROVEN-INTERNAL,
  PROOF-DRAFT, NUMERICAL, HYPOTHESIS, EXPERIMENTAL-PROPOSAL, EXTERNALLY-VERIFIED and RETRACTED. For example, Theorem 5
  and Proposition 4 are PROOF-DRAFT. **Nothing here is peer reviewed.**
- `VERIFICATION_RECORDS_02.md`: VR-16 … VR-24. These cover FNE-003, -004 and -005, T01, T02, CII-03/04/06, and the
  Fragoso–Guo v2 text, which has now been read.
- `REPORT_FNE-V2.md`: technical report plus a plain-language summary, including the interacting-QED scoping (§7).
- New code: `v06_fne003_identities.py`, `v07_fne005_two_electron.py` (rigorous enclosure, n = 200, about 20 s),
  `v08_fne005_cii04_constants.py` (about 95 s), `v09_witness_robustness.py`.
