#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1
python slopes.py > slopes.replay.json
cmp slope_results.json slopes.replay.json
python shell_quadrature.py > rows.replay.json
cmp row_results.json rows.replay.json
python coherent.py > coherent.replay.json 2> coherent.replay.log
cmp coherent_results.json coherent.replay.json
python resonance.py > resonance.replay.json
cmp resonance_results.json resonance.replay.json
