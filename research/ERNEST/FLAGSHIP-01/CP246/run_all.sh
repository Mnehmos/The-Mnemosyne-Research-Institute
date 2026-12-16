#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
export MPLCONFIGDIR="${MPLCONFIGDIR:-$PWD/mplconfig}"
tar -xzf parent/outputs.tar.gz -C parent
if [ ! -f runs.json ]; then tar -xzf scientific_outputs.tar.gz; fi
files=(initial_checks.json onset_checks.json reverse_checks.json flavor_checks.json runs.json pairs.json summary.csv rays.csv phase_pair.png)
mkdir -p compare
for f in "${files[@]}"; do [[ ! -f $f ]] || cp "$f" compare/; done
python init.py
python onset.py
python flavor.py
python evolve.py
python report_fig.py
for f in compare/*; do cmp "$f" "${f#compare/}"; done
echo 'Fresh replay is byte-exact for all archived science outputs.'
