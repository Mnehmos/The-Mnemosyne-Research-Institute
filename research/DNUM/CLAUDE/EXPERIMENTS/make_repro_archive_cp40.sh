#!/usr/bin/env bash
# CLAUDE-DNUM CP40 reproducibility archive (PRS32 request: the principal could not certify the test suite without the source package).
# Builds ARCHIVES/CLAUDE-DNUM-CP40_reproducibility.tar.gz: CLAUDE/ (code, validation, memos), DATA/*.json and data files (logs excluded),
# TESTS/, QGC/ and MATH/ (read by two legacy tests), plus README_REPRO.md and SHA256SUMS of every member.
# Deterministic: sorted names, fixed mtime/owner. Verifies by extracting to a temp dir and running the full suite there.
set -euo pipefail
cd "$(dirname "$0")/../.."                      # research/DNUM
OUT=ARCHIVES/CLAUDE-DNUM-CP40_reproducibility.tar.gz; STAGE=$(mktemp -d); trap 'rm -rf "$STAGE"' EXIT
mkdir -p ARCHIVES "$STAGE/dnum"
tar --exclude='__pycache__' --exclude='DATA/logs' --exclude='*.pdf' -cf - CLAUDE DATA TESTS QGC MATH | tar -xf - -C "$STAGE/dnum"
cat > "$STAGE/dnum/README_REPRO.md" <<'EOF'
# CLAUDE-DNUM reproducibility package (as of Checkpoint 40)

Requirements: Python 3.11+, numpy, scipy, mpmath, matplotlib, pytest. No network access needed.

    sha256sum -c SHA256SUMS          # integrity
    python3 -m pytest -q TESTS       # full regression suite (expected: all pass; count in CHECKPOINTS/CLAUDE-DNUM-CP40.md)

Experiments are in CLAUDE/EXPERIMENTS/ (one script per experiment; parts are command-line arguments, see each docstring).
Pre-registrations are in CLAUDE/VALIDATION/. Tests read DATA/*.json and re-run fast pieces of the code.
Run logs are not included (they are in the repository under DATA/logs/). Private; not for redistribution.
EOF
( cd "$STAGE/dnum" && find . -type f ! -name SHA256SUMS -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS )
tar --sort=name --mtime='2026-12-08 00:00Z' --owner=0 --group=0 --numeric-owner -C "$STAGE" -cf - dnum | gzip -n -9 > "$OUT"
sha256sum "$OUT" | tee "$OUT.sha256"
V=$(mktemp -d); tar -xzf "$OUT" -C "$V"; ( cd "$V/dnum" && sha256sum -c --quiet SHA256SUMS && python3 -m pytest -q -p no:cacheprovider TESTS 2>&1 | tail -1 ); rm -rf "$V"
