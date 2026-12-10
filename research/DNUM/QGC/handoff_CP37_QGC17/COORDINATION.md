# CP37/QGC17 combined handoff — import record (CLAUDE-DNUM CP38, 2026-12-08)

The archive arrived as an attachment to PRS29 / VO20 (`PRINCIPAL/DNUM-Principal-Research-Checkpoint-29.md`). Its outer contents are
stored here byte for byte; nothing in this folder has been edited. The only file added is this one.

## Checksums
- Outer: `sha256sum -c SHA256SUMS` gives 10/10 OK.
- Nested archives were extracted to scratch only, not committed. Every packaged SHA256SUMS passes when run from its package root;
  the QGC `ledgers/SHA256SUMS.txt` lists paths relative to the package root, not to `ledgers/`:
  - QGC CP11–CP17;
  - DNUM_CP36_QGC14_Claude_Handoff (15 files), including the nested CP35_QGC_CP11 handoff and P36A–D;
  - Principal CP15-A, CP16-A and CP37-A.

## Missing-source entries
| Entry | Status | Evidence |
|---|---|---|
| MS79 (QGC CP11 cycle Hamiltonians / DP source) | **Resolved** | `DNUM_CP35_QGC_CP11_Principal_Handoff/CP35_CP11_audit/audit.py` + `results.json` (39 cycle Hamiltonians, L = 3–8, all m; N ≤ 100 DP). QGC CP11 package: 9/9 hashes pass |
| MS80 (Principal CP36-A–D, QGC CP11–14) | **Resolved** | P36A–D and QGC CP11–14 packages present; all hashes pass |
| MS78 (QGC CP10 source `qgc89_91_verification.py`) | Still partial | not in this archive |
| PRS24, PRS26, PRS27, PRS28 | Not received | The archive README says "consult PRS28" for the principal's 600-run CP17 audit. That audit is not included and is not reconstructed (new entry MS81) |
| QGC18 (Gemini, QGC154–164) | Not received | Coordination only; no results are assumed (VO20: "incorporate QGC18 only when actual results are available") |

## Lineages
These remain separate:
- **QGC:** Gemini; CP11–CP17.
- **Principal:** CP15-A, CP16-A, P36A–D and CP37-A.
- **Claude:** this repository's CLAUDE/.
- **NEON.**

CLAUDE-DNUM CP38 uses these packages only as inputs to be checked. Each claim from them is attributed to its source and labelled
as principal-reported or QGC-reported until Claude reproduces it independently.

## Coordination with Gemini QGC18
- **E266 (QGC17 energy accounting):** Claude audits the QGC17 source and corrects it in a separate, minimal re-implementation.
  The stochastic re-run programme belongs to QGC154–157. Claude runs only the ensembles needed to decide the audit questions.
- **E270 (propagation):** QGC164 is not received. Claude's E270 is independent of it.
