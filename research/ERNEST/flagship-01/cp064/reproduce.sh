#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
python spectra.py
python mass.py 1/200 1/20 narrow
python mass.py 1/400 1/20 narrow
CP064_DEGREE=18 CP064_PANELS=144 CP064_CACHE=coeffs_alt.json python spectra.py
CP064_DEGREE=18 CP064_PANELS=144 CP064_CACHE=coeffs_alt.json python mass.py 1/800 1/100 narrow
# Optional reproduction of the failed stronger assertions on the broad family:
# python mass.py 1/200 1/20 broad
