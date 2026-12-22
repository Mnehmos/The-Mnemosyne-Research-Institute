# MPL: gravitational identification and equivalence

`review_2026-12-21/` holds an internal, AI-assisted review of MPL25 and the corrected MPL Papers I to III. **It is not
peer review.** The manuscripts and source ledgers under review are not in this repository.

| file | content |
|---|---|
| `MPL25_vs_NAVARRO_COMPARISON.md` | MPL25 against arXiv:2612.23408; two follow-on theorems, status PROOF-DRAFT |
| `MPL_PAPERS_I-III_REVIEW.md` | findings and edits for Papers I to III |
| `MPL_LEDGER_ADDENDUM_26.csv` | proposed ledger rows |
| `code/`, `results/` | exact finite-field and numerical checks |

Run from `review_2026-12-21/`: `python3 code/c01_jets.py 11 mpl` (about 5 minutes), `python3 code/c01_jets.py 5 low`,
`python3 code/c01_jets.py 5 poly`, `python3 code/c02_checks.py`. Needs numpy and sympy.

`rigidity_2026-12-21/` continues that work: `RIGIDITY_NOTE.md` (three results, status PROOF-DRAFT), its ledger rows, and
`code/r01_checks.py` (a few seconds; run from that directory).

`manuscript/` holds version 2 of MPL25 (`MPL25_v2.pdf`, `.tex`) and `CHANGES_v2.md`. It is a review draft, not a submission.
