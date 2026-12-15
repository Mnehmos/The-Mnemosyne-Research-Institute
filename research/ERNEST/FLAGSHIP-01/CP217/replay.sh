#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
w=$(mktemp -d);trap 'rm -rf "$w"' EXIT
sha256sum -c SHA256SUMS
python action_geometry.py > "$w/g"
python turning_ode.py > "$w/t"
cmp geometry_results.json "$w/g"
cmp turning_results.json "$w/t"
echo "CP217 exact replay verified"
