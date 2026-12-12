#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python audit.py > local.json
python regional_run.py > regional.jsonl
python improved_run.py > improved.jsonl
python uniform_run.py > uniform.jsonl
python split.py
