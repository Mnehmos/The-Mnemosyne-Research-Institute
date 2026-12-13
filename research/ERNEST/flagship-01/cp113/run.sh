#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python shock.py | tee taub.log
for tag in switch control; do
  for n in 128 256 512 1024 2048; do
     python evolve.py "$n" "$tag" 2. > "run_${tag}_${n}.json"
  done
  python evolve.py 512 "$tag" 2. --cfl .19 > "run_${tag}_dt.json"
  python evolve.py 1024 "$tag" 5. > "run_${tag}_strong.json"
done
