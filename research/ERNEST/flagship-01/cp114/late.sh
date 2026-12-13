#!/bin/bash
set -eu; cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
for args in 'late256 strong --n 256 --t 1.55 --isentropic --save --ray-at .55' 'late512 strong --n 512 --t 1.55 --isentropic --save --ray-at .55' \
'late1024 strong --n 1024 --t 1.55 --isentropic --save --ray-at .55' 'late2048 strong --n 2048 --t 1.55 --isentropic --save --ray-at .55' \
'late_w1024 warm --n 1024 --t 1.55 --isentropic --save --ray-at .55'; do
 set -- $args; python sphere.py "$@" >"result_$1.log" 2>&1 &
done
wait
