#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python audit.py > audit.reproduced.json
diff -u audit.json audit.reproduced.json
