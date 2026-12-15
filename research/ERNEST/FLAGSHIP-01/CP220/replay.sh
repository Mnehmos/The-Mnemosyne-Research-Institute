#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
w=$(mktemp -d);trap 'rm -rf "$w"' EXIT
sha256sum -c SHA256SUMS
python run220.py > "$w/out"
cmp out.json "$w/out"
echo "CP220 exact fresh-unzip replay verified"
