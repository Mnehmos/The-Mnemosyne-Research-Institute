#!/bin/bash
set -eu; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
for args in 'g_as_f --case already --t .99 --N 1950 --outer 6.3 --ray-at .72 --order 6 --direct --ko .36' \
 'g_gr_f --case already --t .99 --N 1950 --outer 6.3 --ray-at .72 --order 6 --direct --ko .36 --gr' \
 'g_cn_f --case already --eos control --t 1.16 --N 1880 --outer 6.3 --ray-at 1.12 --order 6 --direct --ko .36' \
 'g_bo_full --case strong --t .94 --N 1400 --outer 5.6 --atm .014 --ray-at .86'; do
 set -- $args; python run.py "$@" >"log_$1.txt" 2>&1 &
done
wait
