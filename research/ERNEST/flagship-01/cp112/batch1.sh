#!/bin/bash
set -eu; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
for args in 'f0 --case FLRW --eos switch --outer 4.0 --t .55 --N 400' 'f1 --case FLRW --eos control --outer 4.0 --t .55 --N 400' \
 'ms --case moderate --t 1.5 --N 600' 'mc --case moderate --eos control --t 1.5 --N 600' \
 'ts --case thin --t 1.6 --N 600' 'tc --case thin --eos control --t 1.6 --N 600' \
 'ss --case strong --t 1.35 --N 750' 'sc --case strong --eos control --t 1.35 --N 750' \
 'as --case already --t 1.6 --N 600' 'cs --case compact --t 1.3 --outer 6.8 --N 800'; do
 set -- $args; python run.py "$@" >"log_$1.txt" 2>&1 &
done
wait
