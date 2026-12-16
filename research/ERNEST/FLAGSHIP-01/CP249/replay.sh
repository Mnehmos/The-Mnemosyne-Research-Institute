#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/cp249_mpl}"
python collapse.py > replay.log
python verify.py >> replay.log
python plot.py
sha256sum -c SCIENCE.sha256
