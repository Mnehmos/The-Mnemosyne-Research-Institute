#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python run247.py
python report_data.py
sha256sum -c SCIENCE.sha256
