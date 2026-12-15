#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d="$(mktemp -d)"
trap 'rm -rf "$d"' EXIT
cp *.py "$d"
if [ -f summary.json.gz ]; then gzip -dc summary.json.gz >"$d/expected.json"; else cp summary.json "$d/expected.json"; fi
(
 cd "$d"
 python mass_identity.py
 python pulse.py > pulse.replay.log
 python follow.py > follow.replay.log
 python broad.py > broad.replay.log
 python analyze.py > analysis.replay.log
 python - <<'PY'
import json,math
a=json.load(open('summary.json'));b=json.load(open('expected.json'))
def cmp(a,b):
 if isinstance(a,dict):
  assert a.keys()==b.keys()
  for k in a:cmp(a[k],b[k])
 elif isinstance(a,list):
  assert len(a)==len(b)
  for a0,b0 in zip(a,b):cmp(a0,b0)
 elif isinstance(a,float):
  assert math.isclose(a,b,rel_tol=1e-8,abs_tol=1e-8),(a,b)
 else:assert a==b,(a,b)
cmp(a,b)
print('Reproduced all',len(a['runs'])+len(a['broad']),'nonlinear runs, analytic roots, mesh/box/cfl checks, first marginal brackets and constraint residuals.')
PY
)
