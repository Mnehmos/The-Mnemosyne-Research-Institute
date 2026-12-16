#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/cp250-mpl}"
sha256sum -c SHA256SUMS
python band.py > band_replay.log
python fullcheck.py > fullcheck_replay.log
python plot.py
sha256sum -c SCIENCE.sha256
