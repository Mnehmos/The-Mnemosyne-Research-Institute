# Claim ledger, addendum V4: campaign narrowed to Papers II–IV (13 Dec 2026)

This addendum extends `CLAIM_LEDGER.md` and `CLAIM_LEDGER_ADDENDUM_V3.md`. Both are left unedited.

The research director's directive "FNE-V — Mathematical Verification and Publication Campaign" was received on
13 Dec 2026. The V3 package (commit b16fb3d) is accepted, and all of its correction records are preserved.

## Scope changes

- **Suspended** and preserved for later papers:
  - QED calculations (H-QED1, H-QED2, form factors);
  - experimental design;
  - quantum-stability optimisation (v10b, v12, v12b).
- **Not pursued now:** the universal noise ceiling (0.0581), and the 0.042 vs 1.2–1.6 SNR discrepancy. The director
  notes these concern different models and optimisation procedures. The discrepancy is recorded as *not established
  to be a contradiction*.
- **Active:** mathematical verification of Paper II (replacement inequalities), Paper III (resource-constrained
  inequalities) and Paper IV (sampling regularity). The audit lives in `../audit_P2-P4/`.

## Reclassifications per the director

| item | V3 class | class now | action |
|---|---|---|---|
| two-electron factor [1.86256, 1.87746] (W4) | PROVEN-INTERNAL (computer-assisted) | computer-assisted certificate; alternative to Paper I's simpler rational certificate | retained |
| massive single-electron counterexample (W3+) | PROVEN-INTERNAL | computer-assisted result, **pending a normalisation and threshold re-check** | re-check in audit record A-01 |
| v12b refined-grid convergence | NUMERICAL | numerical verification, accepted within the tested cutoff | — |
| continuum convergence of v12 | not claimed | not established | to be audited under Paper II |
| joint fluctuation suppression (N-J1, N-J2) | NUMERICAL | numerical evidence, archived for Paper V | suspended |
| universal noise ceiling | HYPOTHESIS | unproven | not pursued |
| v10 energies and SNRs | SUPERSEDED | **RETRACTED** (the correction record is preserved; the file is kept) | — |

## Paper I (counterexample)

- The principal's preference is for Fragoso and Guo to evaluate the counterexample independently and, if they
  confirm it, to lead any correction or subsequent publication, with appropriate acknowledgment.
- The manuscript (`../manuscript/`) is retained with both certified constructions. The simpler rational certificate
  stays primary unless the stronger construction proves equally transparent.
- **Nothing is to be submitted, merged or distributed externally without authorisation.** No contact with any author.

## Source availability for the audit

| source | where | status |
|---|---|---|
| FNE-004 Gaussian rank classification | upload (PDF) | available |
| **FNE-U26 continuum proof** | not found on any branch or in any upload | **UNAVAILABLE**: not to be reconstructed from summaries |
| THEOREMS_2D, THEOREMS_ENERGY, PAPER3_DRAFT | branch `claude/fne-paper3` (de8436c) | available |
| FNE-T02 | upload (PDF) | available |
| Paper IV draft and records | branch `claude/fne-paper4` (b10c03f) | available |

**Lineage note.** The Paper III and IV branches were produced by other Claude-lineage sessions. An audit by this
session is an *internal cross-check within one lineage*. It is not independent in the sense the taxonomy requires,
and it **cannot promote** any claim to EXTERNALLY-VERIFIED.

## Audit outcomes (added 21 Dec 2026)

| item | outcome |
|---|---|
| W3+ re-check (A-01) | **passed**; the pending condition above is discharged. Class: PROVEN-INTERNAL (computer-assisted) |
| H-LT1, Paper III Conjecture 3.3 | proven in `../audit_P2-P4/AUDIT_PAPER3.md`; originality unchecked; PROVEN-INTERNAL |
| Paper III, attainability in A2 | gap found and repaired (same file) |
| Paper IV open list (γ = 2, sharp edges, Sobolev sufficiency) | covered by FNE-T02 under its hypotheses; the draft must be updated |
| Paper II, essential self-adjointness and domains | **unverified**: source unavailable, and an independent attempt did not close |
| Paper II, rank-four "if and only if" | **unverified**: depends on FNE-002 |
