# CLAUDE-GMI Checkpoint 01 — manifest

- **Date:** 2026-12-24
- **Base:** master at ac4adb9
- **Pre-registration commit:** 4da7f99
- **Lineage:** CLAUDE-GMI, separate from DNUM

## Reproduce

Run from `research/GMI_MPL/`:

```
python3 CLAUDE/EXPERIMENTS/G01_memory_certificate.py DATA/G01_results.json        # ~10 s
python3 CLAUDE/EXPERIMENTS/G01e_posthoc_threshold.py DATA/G01e_results.json       # post hoc; the 0.967 branch is slow (stopped, see log)
python3 CLAUDE/EXPERIMENTS/G01f_posthoc_control.py DATA/G01f_results.json         # post hoc control
python3 CLAUDE/EXPERIMENTS/G02_memory_stationary.py DATA/G02_results.json         # ~1 min
python3 CLAUDE/EXPERIMENTS/G03_maintenance.py DATA/G03_results.json               # ~1 min
python3 CLAUDE/EXPERIMENTS/G03f_posthoc_exact_tau.py DATA/G03f_results.json       # post hoc
python3 CLAUDE/EXPERIMENTS/G04_turning.py DATA/G04_results.json                   # ~1 min
python3 CLAUDE/EXPERIMENTS/G05_projection.py DATA/G05_results.json
python3 CLAUDE/EXPERIMENTS/G06_rigidity.py DATA/G06_results.json
python3 -I CLAUDE/EXPERIMENTS/G07_ledger_audit.py PRINCIPAL/MASTER_LEDGER.csv DATA/G07_results.json
python3 CLAUDE/EXPERIMENTS/make_figures_cp01.py
python3 -m pytest TESTS/test_gmi_cp01.py                                          # 11 passed
sh CHECKPOINTS/make_repro_archive_cp01.sh
```

The dependencies are numpy, scipy, sympy, matplotlib and pytest. No network access is needed.

## Kept failed, stopped and superseded runs

- `DATA/logs/G01e_run1.log`: the k₀ = 0.967 branch, stopped by us after about 15 minutes without a certificate.
- `DATA/logs/G03f_run1_superseded_N120_illconditioned.log`: the first exact-τ run. N ≥ 60 was ill-conditioned there, so it was replaced by run 2 with a residual filter.

## Archive

`ARCHIVES/CLAUDE-GMI-CP01_reproducibility.tar.gz` contains PRINCIPAL, CLAUDE, DATA, TESTS, FIGURES, SHARED, the report markdown and the README. Its tests pass after extraction: 11 passed.

## Checksums (sha256)

```
7299234baaf53316fa193fd8446c885197263cf63f6e8034dd5725c81a3b2e0f  ARCHIVES/CLAUDE-GMI-CP01_reproducibility.tar.gz
80b864803d10b4687d20b41df9c36d82dcc7a62da9502b0bc33138bb43e1f8f6  REPORTS/CLAUDE-GMI-CP01.md
64466291a553d270a3da020c4efbacec6006c6143bd7e8412e93e59dd72ba6a0  REPORTS/CLAUDE-GMI_Checkpoint_01.pdf
1661935e498eb434dd284984b0f581dc2c9e903561f2d58d233471615fc7a13f  FIGURES/G_CP01_fig1_memory_threshold.png
f71799674922b82901f4f43422933a116cdad6e9b87101db7172985239de3172  FIGURES/G_CP01_fig2_turning_separation.png
d2b7746466ae2f688d246d23353642abbd4ca4846bc2014a4c0ed0b8da9b2ff6  FIGURES/G_CP01_fig3_finiteN_extinction.png
cce518e1aba3ca7f7a69aa018413dc03dc97adb0184a467d8c4df219aacf39ac  TESTS/test_gmi_cp01.py
ab036ffcfcb3ebb10d67361a5f057f708862e89816ce6bcc330804cb22d08944  CLAUDE/EXPERIMENTS/G01_memory_certificate.py
f74899e1e1652b8d7d296fcb110ca3de5d71e6314b7f40209215123017824cd8  CLAUDE/EXPERIMENTS/G01_memory_certificate_lib.py
3724d4c1ba286f71bce6d6befc7253a6882754c9c5799b831aa028b445b459a3  CLAUDE/EXPERIMENTS/G01e_posthoc_threshold.py
ca78cedfc391705816ba73591f54167ac05b2e425a062594c99c1bd74b8bd11a  CLAUDE/EXPERIMENTS/G01f_posthoc_control.py
370126d198562e4e98c8b965130dab65c50de3fea777216d69cd7545cd9c4693  CLAUDE/EXPERIMENTS/G02_memory_stationary.py
57e497ea6e8bd7ab40e9c39921f097249189049a239ecfc90c50b749612f847e  CLAUDE/EXPERIMENTS/G03_maintenance.py
0dc2ca2f5424eea0ffd39fa9cb533c60ffe8d66131d03dd79cf9c947d02af55d  CLAUDE/EXPERIMENTS/G03f_posthoc_exact_tau.py
3c7c51d073b0879457ff0d8879bd9b5287269a58c9ca12bfcbe3feb2b9c5dfc4  CLAUDE/EXPERIMENTS/G04_turning.py
0bb04e708a3f2fd24c8c914516802df5e477406828a1425cd2968be967b1ba4b  CLAUDE/EXPERIMENTS/G05_projection.py
7b8583cd7056f30e0ef98094d7be8b7de70f92f2097f503c6479bc3fa94fbfe7  CLAUDE/EXPERIMENTS/G06_rigidity.py
2e348c94ae976987f31245b3a9a343091959c2e72a229e398133785b2c648494  CLAUDE/EXPERIMENTS/G07_ledger_audit.py
fa7392a878f6ab6bb50b254ac6c790953abede5b19b1a3b9ba57385e65498506  CLAUDE/EXPERIMENTS/make_figures_cp01.py
58340fc3b7e39b6c24462d6e4423ed1bc0c1de2898bd22a3a3edef70b61b2248  CLAUDE/VALIDATION/CP01_preregistration.md
0c1a954d546ffa94d31f172d4b9ec7e449ce9ef590f075c6077ae89e2497fcee  DATA/G01_results.json
4fab1c3c3fc24051333bda9d33d20e740a84cde6a96f2daa89b5c2606ef09fe8  DATA/G01e_results.json
c3c6fa3b42b7a2e37fa85660ca88b062ca939ffc6a2a9798ec307031324c41b1  DATA/G01f_results.json
b32a1c07d07dcc75fdc09ac1352391c99ca56b763546b09722d5df730032f19e  DATA/G02_results.json
09555614479bd45c3223b34745d422da7e8411b0f349e967169a084de16fe7a2  DATA/G03_results.json
53b6ee81df4976d631ea6b9c1770ab635d77c2e6521cb271f2c169953f941503  DATA/G03f_results.json
dc89f634452e022791bcbeec0310a3b8216790e2d93a46022ef2b961cfc6fccb  DATA/G04_results.json
932379b6710bba10ebef28ee6b4efd1e4bc50491ede6a7752afd9ba5b0302fc1  DATA/G05_results.json
45331e61a416c391aea02c530e59c4403ccba62d228f40f3cac27b5f493661e2  DATA/G06_results.json
8e75cd93d2e7997a698f4220bee7e090ff932f6cfcba7f05bdb2a38ac837aa9c  DATA/G07_results.json
2f824e6afc2d12b602e228138445f3084299010c3cbe81ba8bedd8e8f5da7152  SHARED/claims_ledger.md
f9def756f718399f44f9ad40589004a0a1c075878eef9ac8ab2d71dbc027f79e  SHARED/experiment_registry.md
700686e319e6d69c5cda24123ffdf485df06452675277b939c2b8a8bf7e991d0  SHARED/open_questions.md
e34d0552e1fd2593710ab1d7b55729349b1283f4215f005f2dec129496e8b81d  PRINCIPAL/Final_Synthesis.pdf
c25b715eae542938d5aa347af422a43e5d431cdb31abccc4ad26a19447b1e5c8  PRINCIPAL/MASTER_LEDGER.csv
887636a165116922d5e254100e4a95b548cebdf8f6a018335db5254c316cf106  PRINCIPAL/Maintenance.pdf
64786ebc03aab326d80065660b41cc3d5dfac4179c82d78f4e675f271eabacd6  PRINCIPAL/Memory.pdf
e43b840745191a5f18e77287519aa9d03795365c6cc45827e66359f1a80a0c1c  PRINCIPAL/Projection.pdf
c1c8f43eece6502c945e4ffeabf0be0cca6d4c35be59a908e179b7935cc7aff6  PRINCIPAL/Rigidity.pdf
b0cc615550378afe92a2e9c5f690f54693c6c43b0a77eba7fc9e3a28fa1434a4  PRINCIPAL/SHA256SUMS
b9629519bff509ae737ebda9564bea91d6006b1a86c2a11c063f41498147d201  PRINCIPAL/Turning.pdf
```
