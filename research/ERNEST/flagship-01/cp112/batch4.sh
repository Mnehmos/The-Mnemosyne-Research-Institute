#!/bin/bash
set -eu; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
for args in 'as_late --case already --t 1.25 --N 1200 --outer 6.3 --ray-at .72' \
 'as_gr --case already --t 1.25 --N 1200 --outer 6.3 --ray-at .72 --gr' \
 'as_gr_f --case already --t 1.17 --N 1700 --outer 6.3 --ray-at .72 --gr' \
 'ac_late --case already --eos control --t 1.25 --N 1250 --outer 6.3 --ray-at .94' \
 'ac_gr --case already --eos control --t 1.25 --N 1250 --outer 6.3 --ray-at .94 --gr' \
 'ss_bg_f --case strong --t .94 --N 1480 --outer 5.6 --atm .014 --ray-at .48' \
 'ss_bg_gr --case strong --t .94 --N 1480 --outer 5.6 --atm .014 --ray-at .48 --gr' \
 'as_se --case already --t 1.0 --N 1100 --outer 6.0 --ray-at .72 --seed screen'; do
 set -- $args; python run.py "$@" >"log_$1.txt" 2>&1 &
done
wait
