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

`manuscript/` holds MPL25 version 3 (`MPL25_v3.pdf`, `.tex`, `CHANGES_v3.md`) and the earlier version 2. It is a review draft, not a submission.

`witness_2026-12-22/` checks the rational witness (`w01_witness.py`, about 10 seconds) and reviews two companion notes.

`projection_2026-12-22/` asks whether a law without an action can be the visible part of a larger one with an action (`q01_projection.py`, about 2 seconds).

`priority_2026-12-22/PRIORITY_NOTE.md` checks the projection results against the literature: what is already published (much of it in arXiv:2612.23408) and what may be new.
`priority_2026-12-22/EXTENSIONS_NOTE.md` (PROOF-DRAFT) extends the hidden-field obstruction to gauge and Proca sectors and shows minimally coupled matter cannot produce the rival off-shell (`code/m01_weights.py`, `code/m02_symbol.py`, a few seconds each).
`priority_2026-12-22/BRANE_NOTE.md` (PROOF-DRAFT): extra dimensions and non-tachyonic continua cannot produce the rival exactly; `code/m03_symbol_exact.py` certifies EXTENSIONS Theorem 3 exactly (under a second).
`priority_2026-12-22/APPROX_NOTE.md` (PROOF-DRAFT): the rival is not an approximate term from heavy hidden fields (any background, all orders), nor from any non-tachyonic sector at low frequency in flat space or at high frequency; `code/m04_heavy_toy.py` (about 1 s).
`manuscript/MPL25_hidden_origins.tex`/`.pdf`: review-draft paper (6 pp.) collecting the priority_2026-12-22 results; `priority_2026-12-22/LOWFREQ_NOTE.md` treats the massless low-frequency case.
`priority_2026-12-22/NONMINIMAL_NOTE.md` (PROOF-DRAFT): nonminimal couplings of metric order ≤ 6 (incl. f(R)L_m) and 4-form couplings cannot produce the rival; `code/m05_null_tt.py`. Paper updated to draft 2.
