# CLAUDE-DNUM CP06 — execution record (2026-12-05)

## Commands
    python3 CLAUDE/EXPERIMENTS/E26_p01_review_checks.py      # ~4 min; writes DATA/E26_p01_review_checks.json and the transition figure
    python3 CLAUDE/EXPERIMENTS/E26b_counterexample_refine.py # run from research/DNUM
    python3 CLAUDE/EXPERIMENTS/E26c_neon_cp06_checks.py
    python3 CLAUDE/EXPERIMENTS/E27_audit_triage_bounds.py
    python3 REPORTS/build_cp06_pdf.py                       # writes the PDF and REPORTS/CLAUDE-DNUM-CP06.md

## Incidents
- E26 brute-force scan, first run: a false capture at a = 0.998, r = 10 (g 0.905447 > 0.905431). The 600-point radial grid missed
  an R dip of −4.6×10⁻⁵ at r ≈ 1.074. Fixed by evaluating R at the exact roots of R′. All 18 cases now lie below the analytic value.
- The first version of the transition figure had a glyph warning on the logit axis and kinks from sparse log sampling. Replaced by a
  log(1 − a) axis with 421 log-spaced points.
- The audit-screen table first described the K3 entropy column as wrong; it already used the g³ weight. Corrected in C06-1 before
  publication.

## SHA-256
    871d524b6caabaa4fa9e8e39a7597571d36cbb9fa2931fb16080161364e0e886  DATA/E26_p01_review_checks.json
    9f60a908e4170ae34b6126689c91538ddbbebe9b3afcd5ec09c70f8dbf7a12f4  DATA/E26b_counterexample_refine.json
    3fcd33afe0621bafb921c631b539dc00bd04e8fd4b8832a536d7048316b17449  DATA/E26c_neon_cp06_checks.json
    58e302dbbe95c82b1cced6fa69a299731155f516b769dc545f738fd4bc2a3958  DATA/E27_audit_triage_bounds.json
    5162ea784b5b3af63c481ff1adc9dd0deb193f821d66b5d18401b42838782bd2  FIGURES/CLAUDE-DNUM-CP06_P01_transition.png
    5fc0ebe1ad0ce767858037995b5895b5d4698412d550b7899759d9684bf12a8d  REPORTS/CLAUDE-DNUM_Checkpoint_06.pdf
