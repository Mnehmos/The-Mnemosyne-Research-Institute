"""X006: (i) pair-block trace norm ||B||_1, B = P+ M P-, per angular channel, to test the S001 sandwich bound
2 Tr(A^-) <= |E0| <= 2 Tr(A^-) + 2 ||B||_1;  (ii) fixed x_perp (L=0, only channel n=0, H=1): does Tr(A^-) and E0 grow
with the b cutoff (unbounded particle sector) while ||B||_1 stays finite?  Usage: python3 x006_pair_tracenorm.py OUT.json"""
import sys, json
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x001_full_fock_4d as X
res = dict(L1=[], L0=[])
def one(L, n, Amax, Bmax, na, nb):
    aa, bb, ww = X.grid(Amax, Bmax, na, nb); pos = aa > 0
    M = X.channel_matrix(aa, bb, ww, n, L, 1.0, 1.0)
    tr = X.traces(M, pos)
    B = M[np.ix_(pos, ~pos)]
    tr['B_trace_norm'] = float(np.sum(np.linalg.svd(B, compute_uv=False)))
    tr.update(L=L, n=n, Amax=Amax, Bmax=Bmax, na=na, nb=nb)
    return {k: (float(v) if isinstance(v, (np.floating, float)) else v) for k, v in tr.items()}
for n in range(0, 7):
    r = one(1.0, n, 8.0, 16.0, 24, 36); res['L1'].append(r); print(r, flush=True)
for Bmax in [8.0, 16.0, 32.0, 64.0]:
    r = one(0.0, 0, 8.0, Bmax, 24, int(2.5*Bmax)+10); res['L0'].append(r); print(r, flush=True)
json.dump(res, open(sys.argv[1], 'w'), indent=1)
