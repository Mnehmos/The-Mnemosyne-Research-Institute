#!/bin/bash
set -u; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
for args in \
 'alignR1024 near --heat .01 --n 1024 --t .86 --cflmode adaptive --rayL 1 --rayR 2.25 --ra .14 --align-ray' \
 'alignG1024 near --heat .01 --n 1024 --t .86 --cflmode adaptive --rayL 1 --rayR 2.25 --ra .14 --align-ray --gravity gr' \
 'alignF1024 near --heat .01 --n 1024 --t .86 --cfl .12 --rayL 1 --rayR 2.25 --ra .14 --align-ray' \
 'chartR512 dense --heat .02 --n 512 --t .42 --cflmode adaptive' \
 'chartG512 dense --heat .02 --n 512 --t .42 --cflmode adaptive'; do
  set -- $args;python scalar.py "$@" > "log_$1.txt" 2>&1 &
done
wait
