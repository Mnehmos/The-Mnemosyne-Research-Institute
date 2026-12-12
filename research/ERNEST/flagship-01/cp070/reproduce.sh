#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python audit.py > results.json
python asymptotic.py > asymptotic.json
python - <<'PY'
import json
d=json.load(open('results.json'))
for k in ['coarse','fine']:
 for i in range(0,len(d[k]),5):
  with open(f'{k}-{i//5+1}.json','w') as f: json.dump(d[k][i:i+5],f,separators=(',',':'))
with open('counts.json','w') as f: json.dump(d['counts'],f,indent=2)
PY
