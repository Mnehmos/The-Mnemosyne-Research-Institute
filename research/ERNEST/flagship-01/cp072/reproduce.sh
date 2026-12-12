#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python run.py > results.jsonl
python verify.py > errors.jsonl
python witness.py > witness.jsonl
python center.py > center.jsonl
python adapt.py > adaptive.jsonl
python free_control.py > free.jsonl
