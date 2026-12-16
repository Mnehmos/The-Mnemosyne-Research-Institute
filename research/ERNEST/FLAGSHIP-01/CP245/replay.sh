#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
export MPLCONFIGDIR="${MPLCONFIGDIR:-$PWD/mplconfig}"
[ -f runs.json ] || tar -xzf outputs.tar.gz
mkdir -p expected
for f in algebra.json runs.json time_series.csv joint_caps.png; do cp "$f" expected/; done
python check.py
python replay.py
python figure.py
for f in expected/*; do cmp "$f" "${f#expected/}"; done
echo 'Scientific replay byte-exact.'
