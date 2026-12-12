#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python rays.py > rays.json
python controls.py > controls.json
python family.py > family.json
