#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python audit.py > results.json
python -c 'import audit,json;print(json.dumps(audit.run(750,184,.045,.0007),indent=2))' > refine.json
python gate.py
