#!/bin/bash
set -u; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
for args in \
 'nlate512 near --heat .01 --n 512 --t 1.25 --cflmode adaptive --rayL 1 --rayR 2.25 --ra .50' \
 'nlateGR512 near --heat .01 --n 512 --t 1.25 --cflmode adaptive --rayL 1 --rayR 2.25 --ra .50 --gravity gr' \
 'dlate512 dense --heat .02 --n 512 --t .42 --cflmode adaptive' \
 'dlateGR512 dense --heat .02 --n 512 --t .42 --cflmode adaptive --gravity gr' \
 'f160wide near --heat .01 --n 1280 --R 7 --t .86 --cfl .16 --rayL 1 --rayR 2.25 --ra .14' \
 'f120wide near --heat .01 --n 1280 --R 7 --t .86 --cfl .12 --rayL 1 --rayR 2.25 --ra .14'; do
  set -- $args;python scalar.py "$@" > "log_$1.txt" 2>&1 &
done
wait
