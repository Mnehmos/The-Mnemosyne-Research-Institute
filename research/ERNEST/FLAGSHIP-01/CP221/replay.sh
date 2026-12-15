#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
w=$(mktemp -d);trap 'rm -rf "$w"' EXIT
sha256sum -c SHA256SUMS
python radial221.py > "$w/stellar"
python flat.py > "$w/flat"
cmp out.json "$w/stellar"
cmp flat.json "$w/flat"
echo "CP221 exact stellar-wall and flat replay verified"
