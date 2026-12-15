#!/bin/bash
set -eu
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS >/dev/null
export OPENBLAS_NUM_THREADS=1
f="$(mktemp -d)";trap 'rm -rf "$f"' EXIT
cp endpoint.py "$f/"
(cd "$f" && python endpoint.py)
cmp results.json "$f/results.json"
echo 'CP223 exact endpoint replay passed.'
