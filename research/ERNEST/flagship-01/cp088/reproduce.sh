#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
h="$(mktemp)"
trap 'rm -f "$h"' EXIT
OPENBLAS_NUM_THREADS=1 python audit.py >"$h"
diff -u audit.json "$h"
