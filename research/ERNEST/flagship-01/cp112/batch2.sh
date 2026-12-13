#!/bin/bash
set -eu; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
for args in 'ms_f --case moderate --t 1.5 --N 1050' 'ms_w --case moderate --t 1.5 --N 1320 --outer 7.04' \
 'ms_a --case moderate --t 1.5 --N 1050 --atm 1e-6' 'ms_s --case moderate --t 1.5 --N 950 --seed screen' \
 'mc_f --case moderate --eos control --t 1.5 --N 1050' \
 'ss_f --case strong --t 1.35 --N 1350' 'ss_a --case strong --t 1.35 --N 1150 --atm 1e-6' \
 'ss_d --case strong --t 1.35 --N 1200 --direct --order 6 --ko .40' \
 'cs_f --case compact --t 1.3 --outer 6.8 --N 1350' \
 'ts_f --case thin --t 1.6 --N 1050'; do
 set -- $args; python run.py "$@" >"log_$1.txt" 2>&1 &
done
wait
