#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python evolve.py weak > weak.jsonl
python evolve.py strong > strong.jsonl
python evolve.py refine refinement_cases.json > refine.jsonl
python audit.py
