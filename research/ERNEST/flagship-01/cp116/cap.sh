#!/bin/bash
set -u; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
# Preserve chart-limit diagnostics and the last admissible slice, not just a crash.
for args in \
 'chartRfine1024 dense --heat .02 --n 1024 --t .42 --cflmode adaptive' \
 'chartGfine1024 dense --heat .02 --n 1024 --t .42 --cflmode adaptive --gravity gr' \
 'ncap512 near --heat .01 --n 512 --t 1.25 --cflmode adaptive --rayL 1 --rayR 2.25 --ra .50 --align-ray' \
 'ncapGR512 near --heat .01 --n 512 --t 1.25 --cflmode adaptive --rayL 1 --rayR 2.25 --ra .50 --align-ray --gravity gr'; do
  set -- $args;python scalar.py "$@" > "log_$1.txt" 2>&1 &
done
wait
