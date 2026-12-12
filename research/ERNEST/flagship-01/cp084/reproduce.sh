#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
tmp="$(mktemp)"
trap 'rm -f "$tmp"' EXIT
OPENBLAS_NUM_THREADS=1 python audit.py >"$tmp"
diff -u audit.json "$tmp"
