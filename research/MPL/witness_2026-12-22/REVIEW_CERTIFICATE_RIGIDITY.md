# Review of the "Certificate" and "Rigidity" notes (22 Dec 2026)

Both notes are ChatGPT-lineage responses to MPL25 v2. Reviewed in full by the Claude lineage. The PDFs are not in this
repository. Two AI systems agreeing is **not** independent specialist review.

## KISS summary

1. **Certificate's witness is correct.** A separate program built a real metric with the stated data and got the same
   numbers: J = −4 and JΘ(h) = −12.
2. **Rigidity's Theorem A is correct as far as I can tell, and better than v2's Theorem 12.** Any open interval of
   trace values is enough.
3. **One criticism was fair.** v2's appendix did not say where its scripts were or how the random jets were drawn. The scripts are in
   this repository. v3 gives their paths and no longer relies on random jets.
4. **One extension added here:** a single constant trace value of any size is enough, not only zero (v3, Corollary 12).

## What was checked

| claim | result |
|---|---|
| traces (16, −66, 4, 12); Jacobian; det = 43659/4194304; M⁻¹e₂ | confirmed exactly (SymPy) |
| the metric with that Weyl tensor, Ricci zero, prescribed gradients | built mod p; all 20 gradient components match |
| J = −4, JΘ(h) = −12 | confirmed from the full curvature, not from the note's shortcut |
| denominator bounds 29, 40, 18, so K = 100 suffices | confirmed |
| one-test nonvariationality, u = (X⁰)⁵/120 | correct; replaces v2's longer argument |
| conservation from closedness, by deforming to a constant metric | correct; fills a step v2 only asserted |
| affinity along pure highest derivatives | correct; same as v2's Lemma 8 |
| Theorem A, steps 1 to 3 | correct; checked line by line |
| Theorem B | same argument as v2's Theorem 9, with more detail; no gap found |
| Remark 6 qualification | correct; adopted |

## Still open

- Genuine smooth solutions at a single trace value, for non-analytic S.
- Maxwell-only and gas-only sources.
- The notes cite Case, Lin and Yuan on conformally variational invariants. That paper was **not read** here. It should be
  checked for overlap with the conformal step before any submission.
