# CLAUDE-DNUM CP01 — Reproducibility record

**Executed:** 2026-12-04 · Python 3.13.18 · NumPy 2.5.3 · SciPy 1.18.1 · Matplotlib 3.11.2 · Linux x86-64, 4 cores.

## Commands (run from `research/DNUM/CLAUDE/EXPERIMENTS/`)
| step | command | wall time |
|---|---|---|
| 1 | `python3 ../VALIDATION/neon_cp01_suite_verbatim.py` | 2 s |
| 2 | `python3 E01_vacuum_transport.py` | 429 s |
| 3 | `python3 E01E_polar_cap_robust.py` | ~3 min |
| 4 | `python3 E01T_scattering_transport.py` (4 worker processes) | ~25 min |
| 5 | `python3 E02_etendue_thermo.py` | ~2 min |
| 6 | `python3 E02F_synchrotron_absorption.py` | < 1 s |
| 7 | `python3 E03_ring_stability.py` | ~14 min |
| 8 | `python3 E06_thermal_audit.py` | ~1 min |
| 9 | `python3 make_figures.py` | < 5 s |
| 10 | `cd ../.. && python3 -m pytest -q TESTS` | 3 s (12 pass) |

Each script also accepts `--quick` (E01, E01T) for a reduced run. Seeds are fixed in code and listed in `SHARED/EXPERIMENT_REGISTRY.md`.
E01T assigns per-chunk seeds as seed×1000003 + start index, so its results are independent of process scheduling.
Logs are in `DATA/*.log`.

## Output checksums (SHA-256)
```
20fa5ea4dfd0e266340f74184c1da60569ef0d2e442293077453b80dfed8fb45  DATA/E01E_polar_cap_robust.json
9cf040cc5dd9e9c2eb1f8330b9a670e8714a98e2830b8507135cc4724b91e4c8  DATA/E01T_scattering_transport.json
5e6b5b8bb6551942b3ead1e59572ac6f7f927338f46beba884bad27bc89b45ad  DATA/E01_vacuum_transport.json
731e512c1b021f16d90314d159d4b78f18dc532ab3880f0ad70a736983300d12  DATA/E01_vacuum_transport_quick.json
0e7b40308977c6898faba94fc4c9f16925349bd3d96843231c6c6275f335f53c  DATA/E02F_synchrotron_absorption.json
7e06aab1d33ff0856176293b4b2450a38b549a59cfb0e828038434ac26ead09a  DATA/E02_etendue_thermo.json
8aad180f690cf74d606eb4d7b72f1c1b9ad6cad0c3b1dacd7ca34734cc813d49  DATA/E03_ring_stability.json
1d9b5bad0ec680cd1649b3047f20cb819aebede84b6b9d806b5fedb5ee662ce5  DATA/E06_thermal_audit.json
```

## Known deviations and failures
- E01-E v1 (Nelder–Mead) superseded → F01. The v1 output is retained inside `E01_vacuum_transport.json`.
- Bugs caught by unit controls before any physics run → F02.
- `DATA/E01_vacuum_transport_quick.json` predates the backward-fate fix (F02-4). Its `Pi_best_infinity_connected` values are invalid; it is kept for audit.

## Continuation (CLAUDE-DNUM CP02 plan)
1. Full Monte Carlo multiple-scattering transport, including SSA and re-emission, at ṁ₀ = 10⁻⁴…0.15 (OQ-04).
2. Prescribed MAD-like velocity fields: leakage versus held-gas fraction (OQ-05).
3. Horizon-born capture étendue, numerically, to bound OQ-01 from the computational side.
4. 1PN ring and cusp dynamics with Peters decay (OQ-08).
5. EHT public-visibility injection (E05), and E04 once NEON defines the workload metric.
