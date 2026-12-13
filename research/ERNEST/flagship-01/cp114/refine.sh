#!/usr/bin/env bash
set -eu; cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python sphere.py late4096 strong --n 4096 --t 1.55 --isentropic --save --ray-at .55
python sphere.py late8192 strong --n 8192 --t 1.55 --isentropic --save --ray-at .55
python sphere.py late4096early strong --n 4096 --t 1.48 --isentropic --save --ray-at .55
