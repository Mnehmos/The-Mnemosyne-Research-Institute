#!/bin/bash
set -u; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
for args in \
 'nearLate1024 near --heat .01 --n 1024 --t .86 --rayL 1.0 --rayR 2.25 --ra .14' \
 'nearLateG1024 near --heat .01 --n 1024 --t .86 --rayL 1.0 --rayR 2.25 --ra .14 --gravity gr' \
 'nearLate512 near --heat .01 --n 512 --t .86 --rayL 1.0 --rayR 2.25 --ra .14' \
 'deep1024 deep --n 1024 --t .63' 'deepG1024 deep --n 1024 --t .63 --gravity gr' \
 'denseSplit1024 dense --heat .02 --n 1024 --t .12 --energy split' \
 'deepHotSplit512 deep --heat .005 --n 512 --t .70 --energy split'; do
  set -- $args; python scalar.py "$@" >"log_$1.txt" 2>&1 &
done;wait
for args in \
 'nearLateSplit1024 near --heat .01 --n 1024 --t .86 --rayL 1.0 --rayR 2.25 --ra .14 --energy split' \
 'nearLateRerun1024 near --heat .01 --n 1024 --t .86 --rayL 1.0 --rayR 2.25 --ra .14' \
 'nearExtra1024 near --heat .019 --n 1024 --t .76 --rayL 1.0 --rayR 2.25 --ra .14 --cfl .12'; do
  set -- $args; python scalar.py "$@" >"log_$1.txt" 2>&1 &
done;wait
