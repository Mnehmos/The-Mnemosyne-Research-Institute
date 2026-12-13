#!/bin/bash
set -u; cd "$(dirname "$0")";export OPENBLAS_NUM_THREADS=1
cc -O3 -fPIC -shared metric.c -o metric.so
for args in \
'r256 --n 256' 'r512 --n 512' 'r1024 --n 1024' 'r2048 --n 2048' \
'g512 --n 512 --mode gr' 'g1024 --n 1024 --mode gr' 'g2048 --n 2048 --mode gr' \
'rwide --n 1280 --R 7.' 'rwider --n 1480 --R 8.09375' 'rdt --n 512 --cfl .10' \
'rs512 --n 512 --energy split' 'rs1024 --n 1024 --energy split' \
'fl256 --case flrw --n 256 --R 2.4 --t .43' 'fl512 --case flrw --n 512 --R 2.4 --t .43' \
'fl1024 --case flrw --n 1024 --R 2.4 --t .43' 'flWide --case flrw --n 1024 --R 8.0 --t .65' \
'flGr --case flrw --n 512 --R 2.4 --t .43 --mode gr' \
'rc512 --n 512 --tag control --t .79 --launch .71' 'rc1024 --n 1024 --tag control --t .79 --launch .71' \
'gc1024 --n 1024 --mode gr --tag control --t .79 --launch .71' \
'rmid1024 --n 1024 --A .18 --L 1.42 --t .73 --launch .67' 'gmid1024 --n 1024 --mode gr --A .18 --L 1.42 --t .73 --launch .67' \
'rlate512 --n 512 --t .74' 'rlate1024 --n 1024 --t .74' 'glate1024 --n 1024 --t .74 --mode gr'; do
  set -- $args;python pg_scalar.py "$@" >"log_$1.txt" 2>&1 &
done;wait
