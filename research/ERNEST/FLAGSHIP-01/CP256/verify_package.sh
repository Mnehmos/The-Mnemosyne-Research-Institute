#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
mode="${1:-fast}"
if [[ -f SHA256SUMS.txt ]]; then sha256sum -c SHA256SUMS.txt; else sha256sum -c SHA256SUMS-git.txt; fi
keep=$(mktemp -d)
trap 'rm -r "$keep"' EXIT
prods=(certificates.json witnesses.json collars.json diagnostics.json mixture_exact.json mixture_collar.json)
for p in "${prods[@]}"; do cp "$p" "$keep/$p"; done
python exact.py >/dev/null
python witness.py >/dev/null
python collar.py >/dev/null
python diagnostics.py >/dev/null
python mixture_exact.py >/dev/null
python mixture_collar.py >/dev/null
for p in "${prods[@]}"; do cmp "$p" "$keep/$p"; done
# Ensure exact witness coefficients are the same as the interval verifier's rational decimal codes.
python - <<'PY'
import json,re
from fractions import Fraction as F
data=json.load(open('mixture_exact.json'))
c=[F(x)*100000 for row in data['coefficients'] for x in row]
d=[F(x)*10 for x in data['widths']]
for path in ['slab_certificate.cpp','slab_fast.cpp']:
 text=open(path).read()
 cc=list(map(int,re.findall(r'-?\d+',text.split('int k[2][8]=',1)[1].split(';',1)[0])))
 dd=list(map(int,re.findall(r'-?\d+',text.split('int W[]=',1)[1].split(';',1)[0])))
 # Also verify the exact integer divisors used in the two versions.
 assert cc==c and dd==d and ('100000' in text) and ('951,500' in text)
PY
if [[ $mode == standard ]]; then cpp=slab_certificate.cpp; else cpp=slab_fast.cpp; fi
"${CXX:-g++}" -std=c++20 -O3 -ffp-contract=off -fno-fast-math "$cpp" -o "$keep/verify_slab"
"$keep/verify_slab" > "$keep/verified_slab.json"
cmp "$keep/verified_slab.json" slab_certificate.json
echo "Exact algebra, independent quadrature and compact slab verification passed."
