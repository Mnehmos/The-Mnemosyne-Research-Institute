#!/bin/bash
set -eu; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
for args in 'as_f --case already --t 1.0 --N 1050' 'ac_f --case already --eos control --t 1.0 --N 1050' \
 'as_a --case already --t 1.0 --N 1050 --atm 1e-6' 'as_w --case already --t 1.0 --N 1320 --outer 7.04' \
 'ss_bg --case strong --t 1.0 --N 950 --atm .014' 'sc_bg --case strong --eos control --t 1.0 --N 950 --atm .014' \
 'ms_l --case moderate --t 1.0 --N 1050 --cfl .14' 'ms_x --case moderate --t 1.0 --N 1060 --order 6 --direct --ko .36' \
 'ss_x --case strong --t .36 --N 1250 --flux' 'ms_mid --case moderate --t 1.0 --N 800 --atm .001'; do
 set -- $args; python run.py "$@" >"log_$1.txt" 2>&1 &
done
wait
