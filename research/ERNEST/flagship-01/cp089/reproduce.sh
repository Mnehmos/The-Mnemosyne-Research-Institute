#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
h="$(mktemp -d)"
trap 'rm -rf "$h"' EXIT
cp audit.py lower.py lowmass.py cp088_control.py split.py "$h"
export OPENBLAS_NUM_THREADS=1
(cd "$h"; python audit.py > audit.json; python lower.py > lower.json; python lowmass.py > lowmass.json; python split.py)
for f in data-*.json lower.json lowmass.json; do diff -u "$f" "$h/$f"; done
