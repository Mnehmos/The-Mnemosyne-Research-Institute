#!/bin/bash
set -eu
cd "$(dirname "$0")"
sha256sum -c INPUT_SUMS >/dev/null
OPENBLAS_NUM_THREADS=1 python certify.py >/dev/null
python endpoint.py >/dev/null
sha256sum -c EXPECTED
