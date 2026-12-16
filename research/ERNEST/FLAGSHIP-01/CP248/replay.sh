#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
export MPLCONFIGDIR=/tmp/cp248mpl
python symbolic.py
python coupled_jets.py
python shell_check.py
python short_ray.py
sha256sum -c SCIENCE.sha256
