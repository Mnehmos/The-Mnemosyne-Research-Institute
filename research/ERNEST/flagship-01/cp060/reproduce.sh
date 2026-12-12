#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python certify.py 1 .985 .2 5.3 > cover100.jsonl &
p1=$!
python certify.py .75 .985 .2 7.5 > cover075.jsonl &
p2=$!
wait "$p1"
wait "$p2"
python verify_cover.py
python controls.py
python probe_extra.py
