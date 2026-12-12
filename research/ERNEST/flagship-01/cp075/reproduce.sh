#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python pauli.py > pauli.json
python stress.py > stress.json
python tests.py > bounds.jsonl
python controls.py > controls.jsonl
python cross.py > cross.json
