#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python optimize.py > replay-predecessor.log
pids=()
for code in dual spectrum_audit rankfour flat_uv uv_candidate sweep; do
 python -u "$code.py" > "replay-$code.log" & pids+=("$!")
done
for args in 'parent 14 .010 14 18.0 a-' 'mixpi 18 .010 13 19.0 a-' 'mixplus 18 .004 15 19.5 b-' 'mixI 18 .010 15 19.5 b-' 'mixplus 30 .008 14 19.5 hi-' 'short 30 .020 12 19.5 hi-'; do 
 set -- $args; python -u design.py "$@" > "replay-$6$1-$2-$3.log" & pids+=("$!")
done
code=0; for p in "${pids[@]}"; do wait "$p" || code=1; done
test "$code" = 0
pids=()
python -u uv_block.py > replay-uv_block.log & pids+=("$!")
for args in '12 124 19.5 .004' '12 124 21 .004' '18 124 19.5 .004' '12 124 19.5 .003 short' '12 124 21 .003 short'; do
 set -- $args; python -u uv_fixed.py "$@" > "replay-uv-$1-$2-$3-$4.log" & pids+=("$!")
done
for d in .12 .22; do python -u flat_ray.py "$d" > "replay-flat-$d.log" & pids+=("$!"); done
code=0; for p in "${pids[@]}"; do wait "$p" || code=1; done
test "$code" = 0
python summarize.py
sha256sum -c DATA_SHA256SUMS
