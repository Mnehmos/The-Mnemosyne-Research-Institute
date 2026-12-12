#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python interior.py > interior.jsonl
python refine.py > refine.jsonl
python wider_1800.py > wider_1800.jsonl
python pauli.py > pauli.json
python normalize.py > normalization.json
