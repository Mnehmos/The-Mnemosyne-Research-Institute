#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python pairing.py > pairing.json
python frozen.py > frozen.json
python tests.py > bounds.jsonl
python match.py > match.json
