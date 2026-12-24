#!/bin/sh
# Build the CLAUDE-GMI CP01 reproducibility archive (run from research/GMI_MPL).
set -e
tar --sort=name --mtime='2026-12-24 00:00Z' --owner=0 --group=0 --numeric-owner -czf ARCHIVES/CLAUDE-GMI-CP01_reproducibility.tar.gz \
  PRINCIPAL CLAUDE DATA TESTS FIGURES SHARED REPORTS/CLAUDE-GMI-CP01.md README.md
