#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1
python schur_test.py > schur_replay.json
cmp schur_results.json schur_replay.json
python deep_test.py > deep_replay.json
cmp deep_results.json deep_replay.json
python transport.py > transport_replay.json
cmp transport_results.json transport_replay.json
