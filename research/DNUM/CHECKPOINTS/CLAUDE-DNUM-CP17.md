# CLAUDE-DNUM Checkpoint 17 · 2026-12-06
- Input: DNUM Principal Research Checkpoint 02 (generalized resource bounds and causal access costs) + Verification Order 02, archived in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-02.md`
- Report: `REPORTS/CLAUDE-DNUM-CP17.md` (sha256 2f2b6e6d460c472df8146fcad5075b58ba92b995ff581c2a2e977cc1dc3635c8) · PDF `REPORTS/CLAUDE-DNUM_Checkpoint_17.pdf` (sha256 0efd2939f10af91d5df2296844df74f5308e9d6bc30c6c3746a72614cba0500e), built by `REPORTS/build_cp17_pdf.py`
- Experiment: E82 (`CLAUDE/EXPERIMENTS/E82_principal_PR02_verification.py`), data `DATA/E82_principal_PR02_verification.json`, figure `FIGURES/CLAUDE-DNUM-CP17_overview.png` (`CLAUDE/EXPERIMENTS/make_figures_cp17.py`)
- Tests: `TESTS/test_cp17_regressions.py` (7 new; 126/126 pass)
- Audit: `CLAUDE/COUNTEREXAMPLES/C17_principal_PR02_audit.md`. PR02.1 identity exact (thin shells add ½ln[(1−x_in)/(1−x_out)]; one DEC shell ≤ 24/25, separated shells D = 5ⁿ); PR02.2 and PR02.3 bounds verified, not sharp; W ∝ (ln D)² in E74; candidate C_max-free bound CL-127 ln D ≤ 2√2∫dM_p/r (conjecture, adversarial max 0.961); cavity access verified, envelope adds 3–70 D R_c/c
- Claims CL-126–CL-129; relabel CL-125-RELABEL (0.304 escaping vs 0.321 binding); erratum CP16-MSG-ERR (signal time 1.536e-7 s; CP16 PDF correct, chat message wrong); open questions OQ-86–OQ-88; prior art L70; missing source item 35
- Parallel programme items not advanced beyond access rules; carried forward. Addendum D still not received.
- Source caveat: arXiv/ADS HTTP 000; literature from web-search snippets only.
- No submission made or authorised.
