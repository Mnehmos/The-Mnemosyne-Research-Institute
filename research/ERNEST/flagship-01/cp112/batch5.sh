#!/bin/bash
set -eu; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
for args in 'g_as --case already --t 1.05 --N 1200 --outer 6.3 --ray-at .72' \
 'g_gr --case already --t 1.05 --N 1200 --outer 6.3 --ray-at .72 --gr' \
 'g_cn --case already --eos control --t 1.18 --N 1200 --outer 6.3 --ray-at .72' \
 'g_ms --case moderate --t .65 --N 1000' 'g_fl --case FLRW --outer 4.0 --t .50 --N 600' \
 'g_bo --case strong --t .82 --N 1200 --atm .014 --ray-at .48'; do
 set -- $args; python run.py "$@" >"log_$1.txt" 2>&1 &
done
wait
