#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
w=$(mktemp -d);trap 'rm -rf "$w"' EXIT
sha256sum -c SHA256SUMS
python log_ode.py > "$w/r"
cmp log_results.json "$w/r"
echo "CP218 exact replay verified"
