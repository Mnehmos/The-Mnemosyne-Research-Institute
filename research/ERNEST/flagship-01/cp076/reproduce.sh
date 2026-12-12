#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python wick.py > wick.json
python caps.py > caps.json
python frozen.py > frozen.json
python tests.py > bounds.jsonl
python cross.py > cross.json
