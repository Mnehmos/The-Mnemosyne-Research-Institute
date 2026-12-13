#!/usr/bin/env bash
# FNE cycle-1 reproducibility: rerun every experiment into a temp dir, then compare the numeric
# leaves of each JSON with the committed results (relative tolerance 1e-8, absolute 1e-15).
set -eu
cd "$(dirname "$0")/code"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-4}"
python3 e01_position_space_reproduction.py "$tmp/e01_position_space.json"
python3 e02_averaging_dimension.py "$tmp/e02_averaging_dimension.json" > /dev/null
python3 e03_minimal_counterexample.py "$tmp/e03_minimal_counterexample.json" > /dev/null
python3 e04_timelike_and_txy.py "$tmp/e04_timelike_and_txy.json" 2>/dev/null
python3 e05_energy_constrained.py "$tmp/e05_energy_constrained.json" > /dev/null
python3 e06_constants_and_validation.py "$tmp/e06_constants_and_validation.json" > /dev/null
python3 e06b_t3_band_corrected.py "$tmp/e06b_t3_band_corrected.json" > /dev/null
python3 e06c_direct4d_convergence.py "$tmp/e06c_direct4d_convergence.json" > /dev/null
python3 - "$tmp" ../results <<'PY'
import json, sys, os, math
new, old = sys.argv[1], sys.argv[2]
def leaves(x, p=''):
    if isinstance(x, dict):
        for k, v in x.items(): yield from leaves(v, p + '/' + str(k))
    elif isinstance(x, list):
        for i, v in enumerate(x): yield from leaves(v, p + f'[{i}]')
    elif isinstance(x, (int, float)): yield p, float(x)
bad = 0
for f in sorted(os.listdir(new)):
    a = dict(leaves(json.load(open(os.path.join(new, f))))); b = dict(leaves(json.load(open(os.path.join(old, f)))))
    for k in b:
        if k not in a or not math.isclose(a[k], b[k], rel_tol=1e-8, abs_tol=1e-15):
            bad += 1; print('MISMATCH', f, k, a.get(k), b[k])
    print('checked', f, len(b), 'numbers')
sys.exit(1 if bad else 0)
PY
echo "FNE cycle 1: all results reproduced."
