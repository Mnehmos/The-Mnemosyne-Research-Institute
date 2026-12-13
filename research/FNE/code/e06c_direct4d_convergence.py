#!/usr/bin/env python3
"""FNE E06c: discretization and truncation convergence of the direct (non-frozen) 4D particle-sector
negative trace (one spin) at L = 1, sigma_u = sigma_v = 1, m = 0. Uses direct_4d from e06."""
import json, sys
from e06_constants_and_validation import direct_4d
out = []
for na, nb, amax, bmax in [(20, 40, 6.0, 10.0), (28, 50, 6.0, 10.0), (28, 70, 6.0, 14.0), (36, 50, 8.0, 10.0)]:
    v = direct_4d(1.0, bmax, na=na, nb=nb, amax=amax)
    out.append({'na': na, 'nb': nb, 'amax': amax, 'bmax': bmax, 'negtrace_one_spin': v}); print(out[-1], flush=True)
json.dump(out, open(sys.argv[1], 'w'), indent=1, default=float)
