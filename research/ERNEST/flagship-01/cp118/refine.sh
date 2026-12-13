#!/bin/bash
set -u;cd "$(dirname "$0")";export OPENBLAS_NUM_THREADS=1
for args in \
'flWideH --case flrw --n 2048 --R 8. --t .65' \
'flWide --case flrw --n 1024 --R 8. --t .65' \
'rc2048 --n 2048 --tag control --t .79 --launch .71' \
'gc2048 --n 2048 --mode gr --tag control --t .79 --launch .71' \
'rlate2048 --n 2048 --t .70' \
'rhigh1024 --n 1024 --A .23 --L 1.50 --t .56 --launch .47' \
'ghigh1024 --n 1024 --A .23 --L 1.50 --mode gr --t .56 --launch .47' \
'rrays1024 --n 1024 --t .66 --launch .603 --lr .53'; do
 set -- $args;python pg_scalar.py "$@" >"log_$1.txt" 2>&1 &
done;wait
