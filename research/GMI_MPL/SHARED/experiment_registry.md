# CLAUDE-GMI experiment registry

| ID | Checkpoint | Script | Pre-registered | Outcome |
|---|---|---|---|---|
| G01 | CP01 | `CLAUDE/EXPERIMENTS/G01_memory_certificate.py` | yes | PASS (a–d) |
| G01e | CP01 | `G01e_posthoc_threshold.py` | post hoc | 0.968 and 0.9677 certified. The 0.967 branch was stopped by us without a certificate (log kept). |
| G01f | CP01 | `G01f_posthoc_control.py` | post hoc | Consistent with k_c |
| G02 | CP01 | `G02_memory_stationary.py` | yes | PASS |
| G03 | CP01 | `G03_maintenance.py` | yes | PASS. In G03b, one threshold case was misclassified by our test rule; that was a test-design fault. |
| G03f | CP01 | `G03f_posthoc_exact_tau.py` | post hoc | Run 1 superseded: N ≥ 60 was ill-conditioned. Run 2 added a residual filter. |
| G04 | CP01 | `G04_turning.py` | yes | PASS |
| G05 | CP01 | `G05_projection.py` | yes | PASS (c is an illustration only) |
| G06 | CP01 | `G06_rigidity.py` | yes | PASS (a–d). G06e was not run (optional). |
| G07 | CP01 | `G07_ledger_audit.py` | yes | PASS, plus a finding |
