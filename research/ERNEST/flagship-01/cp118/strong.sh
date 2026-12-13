#!/bin/bash
set -u;cd "$(dirname "$0")";export OPENBLAS_NUM_THREADS=1
for args in \
'rlateSplit1024 --n 1024 --t .71 --energy split' \
'rlateHeat512 --n 512 --warm .012 --t .72' \
'rlateHeat1024 --n 1024 --warm .012 --t .72' \
'glateHeat1024 --n 1024 --warm .012 --t .72 --mode gr'; do
  set -- $args;python pg_scalar.py "$@" >"log_$1.txt" 2>&1 &
done;wait
