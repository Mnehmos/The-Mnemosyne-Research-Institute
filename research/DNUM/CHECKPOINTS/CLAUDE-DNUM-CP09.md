# CLAUDE-DNUM Checkpoint 09 — execution record (2026-12-05)

**Trigger:** the user pasted NEON Checkpoints 01–02 (Directive 14 and Addendum D). Addendum D itself was not supplied.

## Commands
```
python3 CLAUDE/EXPERIMENTS/E35_neon_d14_checks.py   # writes DATA/E35_neon_d14_checks.json and FIGURES/CLAUDE-DNUM-CP09_disk_control.png
python3 REPORTS/build_cp09_pdf.py                   # writes REPORTS/CLAUDE-DNUM-CP09.md and CLAUDE-DNUM_Checkpoint_09.pdf (3 pages)
```

## Internal checks (E35)
- Disk-capture ray tracing: 0 anomalous rays.
- The Page–Thorne flux integral reproduces 1 − E_ISCO to 10⁻⁵ at every spin.
- The Thorne 1974 maximum efficiency is reproduced: 0.304 vs 0.30.

## Incidents
- arXiv and ar5iv are unreachable (DNS), so the literature checks rest on search abstracts and publisher records.
- Reiss & Feng 2025 was not read in full (OQ-43).
- The Crane & Westmoreland mass comes from secondary sources only.
- One report number was printed as "1e-05"; it now renders as 10⁻⁵.

## Outputs (SHA-256)
```
8c4cfc3f066f50caf1a5ab9bd9e8865c47009a8e2f2c3f6345a599ca212df875  DATA/E35_neon_d14_checks.json
d7d3103e3cfcbe136fc9038e8b4d9d322e1aaa1a71b8bd70040d6455efa89507  FIGURES/CLAUDE-DNUM-CP09_disk_control.png
e67a6f5d2987b30e010279b2f135486d758a1b57efa306a055c570884d550437  REPORTS/CLAUDE-DNUM_Checkpoint_09.pdf
```

## Ledger entries
- CLAIMS_LEDGER: CL-55..59, CL-41-ERRATUM, NEON-SDT.
- EXPERIMENT_REGISTRY: E35.
- OPEN_QUESTIONS: OQ-43, OQ-44.
- PRIOR_ART_RCE: L18 corrected; L20–L25 added.
- PUBLICATION_READINESS: P06 and P09 novelty frozen.
- Nothing has been submitted.
