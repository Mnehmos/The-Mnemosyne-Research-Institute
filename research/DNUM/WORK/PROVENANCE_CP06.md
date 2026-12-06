# Provenance — inputs received 2026-12-05 (CLAUDE-DNUM CP06)

All PDFs are byte copies of the user's uploads, mode 444. Text extractions (`pdftotext -layout`) sit beside each PDF.

| File | SHA-256 | Author / lineage |
|---|---|---|
| `NEON/THEORY/NEON-DNUM_Checkpoint_06.pdf` | 3034e07fb604e576475c7c5dd4e95c287296162470846324f5778fa83ee35471 | NEON (analytical; no code executed) |
| `WORK/REPORTS/DNUM_WORK_CP05_Recovery.pdf` | daed941133238ab0a444bf4266753a29360da03437ad7d0f2d8a051497146ff4 | DNUM/WORK continuation agent |
| `WORK/REPORTS/DNUM_WORK_CP06_Report.pdf` | 730eeabf80b51d8bea71bc6172434b542ccde1e1caf5508578bff30dd5b8bb7c | DNUM/WORK (Directive 08) |
| `WORK/REPORTS/DNUM_WORK_CP07_Report.pdf` | 0175ea71c3de807750f1c2f43f70d5b92718f996c95717ad05d28f1862ee050f | DNUM/WORK (Directive 09) |
| `WORK/REPORTS/DNUM_WORK_CP08_Report.pdf` | e0dcdbe6b72571bd7c055f9258d307b68d529078552e09b1ca4853851474a378 | DNUM/WORK (Directive 10) |
| `PREPRINTS/P01/INCOMING/DNUM_P01_Continuation_Draft.pdf` | d897b37e673bcb587da4460b82f1454a394b66617c33971b79c99a80a27f7f85 | WORK P01 lineage |
| `PREPRINTS/P01/INCOMING/DNUM_P01_CP06_Qualified_Draft.pdf` | 2bed8d2e0e3aaf560dded26e1abfb5934e2b3db5cb9389de63af40eca11c187e | WORK P01 lineage |
| `PREPRINTS/P01/INCOMING/DNUM_P01_CP07_Preprint_Draft.pdf` | bef7e13720abe9f4aa489eaec0bdaeb4f6bec891607ece321618d2215b792a74 | WORK P01 lineage |
| `PREPRINTS/P01/INCOMING/DNUM_P01_CP08_Review_Draft.pdf` | bd0cf30b63baccd4743ecc2563dca21a4ffe06b6464ba42967af71989c5a0128 | WORK P01 lineage (latest) |

Also received as pasted text: an external review of the P01 CP08 draft, and "DNUM research audit: Neglected and
underdeveloped directions". Both are transcribed in `NEON/DIRECTIVES/P01-CP08-Review_and_Research-Audit.md`.

## Lineage notes

- The WORK commits these reports name (5ffa76a, c38f110, c1588ce) are **not in this repository**: `git fetch` shows only
  `master`, `gh-pages` and `claude/dnum-verification-suite-rgbam4`. WORK's branch point was this branch's 5f08afa
  (2026-12-05 00:48Z).
- WORK CP05–CP08 repeatedly state that CLAUDE's E22–E25, C05 and the P01 v0.1 draft are "inaccessible". They have been on
  `claude/dnum-verification-suite-rgbam4` (draft PR #11) since commit 2da7a41, 2026-12-05 03:39Z. WORK evidently branched before it.
  The CLAUDE CP06 report reconciles the two lineages.
- Two NEON numbering gaps remain: NEON CP04 has never been supplied.
