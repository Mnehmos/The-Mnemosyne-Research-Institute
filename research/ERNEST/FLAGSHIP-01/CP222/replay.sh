#!/bin/bash
set -eu
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS >/dev/null
export OPENBLAS_NUM_THREADS=1
f="$(mktemp -d)"
trap 'rm -rf "$f"' EXIT
cp pulse.py "$f/"
(cd "$f" && python pulse.py)
cmp results.json "$f/results.json"
echo "CP222 exact signed-spectrum replay passed."
