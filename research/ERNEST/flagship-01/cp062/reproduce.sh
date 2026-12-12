#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python scout.py
python witnesses.py
for k in 0 1; do
  python certify.py "$k" out
  python certify.py "$k" free
done
python certify.py 1 free 112 10 156
