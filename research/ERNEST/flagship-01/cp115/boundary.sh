#!/bin/bash
set -u; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
for args in \
 'nearLateWide1280 near --heat .01 --n 1280 --R 7. --t .86 --rayL 1.0 --rayR 2.25 --ra .14' \
 'nearLateWideSplit1280 near --heat .01 --n 1280 --R 7. --t .86 --rayL 1.0 --rayR 2.25 --ra .14 --energy split' \
 'nearLateWider1480 near --heat .01 --n 1480 --R 8.09375 --t .86 --rayL 1.0 --rayR 2.25 --ra .14'; do
  set -- $args; python scalar.py "$@" >"log_$1.txt" 2>&1 &
done;wait
