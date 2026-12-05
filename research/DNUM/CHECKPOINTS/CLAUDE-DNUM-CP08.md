# CLAUDE-DNUM CP08 — execution record (2026-12-05)

Input: DNUM Universal Research Directive 14 with Addenda A and B (assigned to NEON), archived as
`NEON/DIRECTIVES/DNUM-Directive-14_and_Addenda-A-B.md`. CLAUDE-DNUM executed the computational-verification share.

## Commands (from research/DNUM)
    python3 CLAUDE/EXPERIMENTS/E31_rce_clock_domains.py           # ~5 s; seeded (14)
    python3 CLAUDE/EXPERIMENTS/E32_synthetic_bh_feasibility.py
    python3 CLAUDE/EXPERIMENTS/E33_fermi_concealment.py           # seeded (1414)
    python3 CLAUDE/EXPERIMENTS/E34_orbiting_radiators_nested.py   # 8e5-direction quadrature, convergence recorded
    python3 REPORTS/build_cp08_pdf.py
Re-running E31 and E33 reproduced the JSON hashes below byte for byte.

## Incidents
- E31 feedback simulation, first version: direct control diverged even at D = 1 because the gain was fixed and too high for
  the delay. The result would have exaggerated the clock-domain penalty. It was replaced by the discrete-time optimal gain
  for each (λh, delay) case, plus a deterministic stability threshold (D = 14 in the test case). No result from the first
  version was used.
- Open-question inventory Q04 first said the Sgr A* round trip "erases the gain for jobs ≲ 1 day". That is wrong at
  D = 10.8. It was replaced with the exact condition t_job > t_rt/(D − 1) before commit.
- E34: a keyword containing a decimal point caused a syntax error; renamed.
- E32 figure: legend and labels overlapped; repositioned.
- The arXiv and ar5iv hosts are not reachable from this environment (DNS). The prior-art matrix rests on search abstracts,
  and Aaronson's energy argument was not read.
- Bondi rates in dense cores exceed Eddington, where the Bondi formula is invalid. This is flagged in the report, not used.

## SHA-256
    7636a4467398b750e8f8f65705f2de12f2b07922891620d47beb326b7663d113  DATA/E31_rce_clock_domains.json
    82c095337d255afe71c24abeca90f91cdcf6a4e8bcddd3fe003aa90b81572a4e  DATA/E32_synthetic_bh_feasibility.json
    ef3fcece2759c1f6cd115dfc60835d58bf90c5fe87ba34d16a841ce30327fc55  DATA/E33_fermi_concealment.json
    7f2ec06f01a98671b6a04737c17bcad270e8c24aebb59468e7d1f0a42efb2e15  DATA/E34_orbiting_radiators_nested.json
    51b5bb4d333b2a54c20b912ca7c8ccca388070e182a37a89eec98cdb15b8734c  FIGURES/CLAUDE-DNUM-CP08_microBH.png
    f020bd775170df853cb03540ce05cef5775c70a08a788ca9e7f47646d00f1bb5  REPORTS/CLAUDE-DNUM_Checkpoint_08.pdf
