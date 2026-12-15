#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1
python run.py
python selfsolve.py
python verify.py
sha256sum -c NUMERICAL.sha256
MPLCONFIGDIR="$(mktemp -d)" python plot.py
