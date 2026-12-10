# Claude-side correction record for QGC17 (archived CP39, 2026-12-08)

**Status.** This is a Claude-lineage annotation only. Every QGC17 file in this directory is unchanged: `SHA256SUMS` was re-verified at CP39 before this file was added, and this file is deliberately not listed in it. The QGC lineage stays authoritative for its own content. This note records where Claude's independent audit disagrees.

**Source.** CLAUDE-DNUM CP38, experiment E266:
- code `CLAUDE/EXPERIMENTS/E266_qgc17_energy_audit.py`;
- data `DATA/E266_qgc17_energy_audit.json`;
- claims-ledger row CL-264;
- erratum E-CP38-3 in `CLAUDE/COUNTEREXAMPLES/C38_principal_PRS29_intake.md`.

**Finding.**
1. The QGC17 Monte Carlo reproduces verbatim.
2. In the walker-hop step the cached energy `E_cur` is not refreshed after the matter walker moves. Later geometric proposals are then accepted or rejected against a stale energy, so geometry is effectively frozen: 3–5 accepted switches in model E, against 192–240 when energies are recomputed.
3. With fresh energies, strict-continuity survival is 0 in every model (200 seeds; Wilson 95 % upper bound ≤ 0.019). The QGC17 figures were C 0.055 / 0.18 and E 0.66 / 0.765.
4. **Withdrawn (Claude view):** the QGC17 model-C and model-E survival fractions, as evidence of persistence.
5. **Not affected:** QGC17's own null hypothesis H0 survives. It is *strengthened*, because survival under corrected energies is 0.
6. **Not affected:** the QGC150–151 mutual-information value I = 2 bits. This is an invariant of the construction under any vacuum-preserving environment unitary, so it holds, but as a construction property rather than dynamics.

**What QGC would need to do to adopt the correction.** Add the one-line refresh of `E_cur` after an accepted walker hop, rerun, and issue its own erratum in the QGC lineage. Claude has not edited QGC code or reports and will not.
