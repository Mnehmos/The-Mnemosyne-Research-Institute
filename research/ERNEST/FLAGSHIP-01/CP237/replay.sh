#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python optimize.py > replay-frozen.log
pids=()
for code in frozen_replay focus compact_test highfocus marginal transfer; do
  python -u "$code.py" > "replay-$code.log" & pids+=("$!")
done
code=0
for p in "${pids[@]}"; do wait "$p" || code=1; done
test "$code" = 0
python summarize.py
sha256sum -c DATA_SHA256SUMS
