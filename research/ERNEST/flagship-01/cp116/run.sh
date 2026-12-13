#!/bin/bash
set -u; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
for args in \
 'fix512 near --heat .01 --n 512 --t .86 --rayL 1 --rayR 2.25 --ra .14' \
 'fix1024 near --heat .01 --n 1024 --t .86 --rayL 1 --rayR 2.25 --ra .14' \
 'fixwide1280 near --heat .01 --n 1280 --R 7 --t .86 --rayL 1 --rayR 2.25 --ra .14' \
 'fixwide1480 near --heat .01 --n 1480 --R 8.09375 --t .86 --rayL 1 --rayR 2.25 --ra .14' \
 'f1601024 near --heat .01 --n 1024 --t .86 --cfl .16 --rayL 1 --rayR 2.25 --ra .14' \
 'f1201024 near --heat .01 --n 1024 --t .86 --cfl .12 --rayL 1 --rayR 2.25 --ra .14' \
 'f0601024 near --heat .01 --n 1024 --t .86 --cfl .06 --rayL 1 --rayR 2.25 --ra .14' \
 'adapt512 near --heat .01 --n 512 --t .86 --cflmode adaptive --rayL 1 --rayR 2.25 --ra .14' \
 'adapt1024 near --heat .01 --n 1024 --t .86 --cflmode adaptive --rayL 1 --rayR 2.25 --ra .14' \
 'adapt2048 near --heat .01 --n 2048 --t .86 --cflmode adaptive --rayL 1 --rayR 2.25 --ra .14' \
 'adaptwide1280 near --heat .01 --n 1280 --R 7 --t .86 --cflmode adaptive --rayL 1 --rayR 2.25 --ra .14' \
 'adaptwide1480 near --heat .01 --n 1480 --R 8.09375 --t .86 --cflmode adaptive --rayL 1 --rayR 2.25 --ra .14' \
 'adaptsplit1024 near --heat .01 --n 1024 --t .86 --cflmode adaptive --energy split --rayL 1 --rayR 2.25 --ra .14' \
 'adaptGR1024 near --heat .01 --n 1024 --t .86 --cflmode adaptive --gravity gr --rayL 1 --rayR 2.25 --ra .14' \
 'adaptD1024 dense --heat .02 --n 1024 --t .12 --cflmode adaptive' \
 'adaptDGR1024 dense --heat .02 --n 1024 --t .12 --cflmode adaptive --gravity gr'; do
  set -- $args;python scalar.py "$@" > "log_$1.txt" 2>&1 &
done
wait
