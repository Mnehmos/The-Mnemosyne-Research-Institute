#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
h="$(mktemp -d)"
trap 'rm -rf "$h"' EXIT
cp sector_cp082.py mix.py physical.py witness.py split.py "$h"
export OPENBLAS_NUM_THREADS=1
(cd "$h"; python mix.py > data.json; python physical.py > physical.json; python witness.py > witness.json; python split.py)
for f in data-*.json witness.json; do diff -u "$f" "$h/$f"; done
