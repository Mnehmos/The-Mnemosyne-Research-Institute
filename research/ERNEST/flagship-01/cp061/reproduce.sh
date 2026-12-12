#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python scout.py
python scout_shell.py
for k in 0 1 2 3 4; do python certify.py "$k"; done
python certify.py 1 112 24
python certify.py 4 112 24
python negative.py
