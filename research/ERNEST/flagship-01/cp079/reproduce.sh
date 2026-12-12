#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python run.py > data.jsonl
python spectral.py > spectral.json
python regulator.py > regulator.json
python lightresponse.py > lightresponse.json
python beam.py > beam.json
python complement.py > complement.json
python split.py
