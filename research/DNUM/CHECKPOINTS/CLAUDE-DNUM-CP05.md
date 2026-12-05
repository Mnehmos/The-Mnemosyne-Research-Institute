# CLAUDE-DNUM CP05 — run record (2026-12-05)

Environment: Python 3.13 / NumPy (versions recorded in each JSON). No GPU. Seeds fixed in each script.

| Experiment | Command (from `research/DNUM/`) | Runtime | Output |
|---|---|---|---|
| E22 Kerr kinematic families | `python3 CLAUDE/EXPERIMENTS/E22_kerr_kinematic_families.py` | ≈ 140 s | `DATA/E22_kerr_kinematic_families.{json,log}` |
| E23 Tail-On / polarization | `python3 CLAUDE/EXPERIMENTS/E23_tail_on_polarization.py` | ≈ 100 s | `DATA/E23_tail_on_polarization.{json,log}` |
| E24 frame accounting, H17–H21 | `python3 CLAUDE/EXPERIMENTS/E24_h17_h21_bounds.py` | < 1 s | `DATA/E24_h17_h21_bounds.{json,log}` |
| E25 bench v2.0 | `python3 CLAUDE/EXPERIMENTS/E25_benchtop_v2.py` | ≈ 3 min | `DATA/E25_benchtop_v2.{json,log}` |
| Figure | `python3 CLAUDE/EXPERIMENTS/make_figures_cp05.py` | — | `FIGURES/CLAUDE-DNUM-CP05_overview.png` |
| PDF | `python3 REPORTS/build_cp05_pdf.py` | — | `REPORTS/CLAUDE-DNUM_Checkpoint_05.pdf` |

## Validation and incidents
- **E23 polarization transport unit test.** Static, cold electrons with an inward beam reproduce Q/I = −(1−μ²)/(1+μ²) to
  < 0.2 %, with U = 0. At γ = 5 the boosted result (−0.0177 at μ ≈ 0.075) matches the hand-computed fluid-frame aberration
  (−0.0176).
- **E23 import.** E18 has no `__main__` guard, so its MJ sampler was copied into E23 instead of being imported (importing would
  re-run E18). E23's body was put under a main guard so its functions can be imported for tests.
- **E25 appended block.** `required_G_steady` was first computed by importing E25's functions and patching the existing JSON
  (no re-simulation). The script now also computes it in a second `__main__` block, so a fresh run reproduces both.
- **Background launch.** `cd … && nohup … &` runs the `cd` inside the background subshell, so a relative `cat` of the logs
  failed once. The logs were read by absolute path; nothing was lost.
- **Session restart.** The worker restarted after the report was written. All files were verified on disk before continuing.

## SHA-256 of outputs
```
19ed1b8df221aadff8e350bc67e5d58c7679268465a2b748ea3b425078e28dfe  DATA/E22_kerr_kinematic_families.json
5907ee56e532c235e1f983fc221b56c7d91061e79ccf2e1c72fced7bbd57e963  DATA/E23_tail_on_polarization.json
773adb00e0a9138d4f1c24556596da8b3bc210beb42edb4d9d872adf98df0049  DATA/E24_h17_h21_bounds.json
548613397a75bf00e1d34cef47af3fc168171deb1ea5e4dc7dbb4d541518c630  DATA/E25_benchtop_v2.json
c39ba03435291a748630573ae8e14628d52d015e823d0e0f243b484681937014  FIGURES/CLAUDE-DNUM-CP05_overview.png
20bc5a50df2b9e8dd5e0fcde8e3d44e31e298ee3a727430d4b46a398b4d81669  NEON/THEORY/NEON-DNUM_Checkpoint_05.pdf
182f5af25017aff19927fb0b5d6ca6e80a9c8d178b07266d1ba6264e97533492  NEON/THEORY/NEON-DNUM_Checkpoint_03_rerender.pdf
```
