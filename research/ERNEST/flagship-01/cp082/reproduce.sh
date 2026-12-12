#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
h="$(mktemp -d)"
trap 'rm -rf "$h"' EXIT
cp audit.py multimode.py split.py "$h"
export OPENBLAS_NUM_THREADS=1
(cd "$h"; python audit.py > audit.json; python multimode.py > multimode.json; python split.py)
for f in data-*.json multimode.json; do diff -u "$f" "$h/$f"; done
