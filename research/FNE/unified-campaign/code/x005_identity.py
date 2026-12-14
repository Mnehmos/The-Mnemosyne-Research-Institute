"""X005: check the S001 identity E0 = Tr[M(1_{M<0}-P_-)] = -Tr(P+ M^- P+) - Tr(P- M^+ P-), the C-symmetry
Tr(P+ M^- P+) = Tr(P- M^+ P-), and the lower bound Tr(P+ M^- P+) >= Tr((P+ M P+)^-), on one angular channel
of the x001 discretisation. Usage: python3 x005_identity.py OUT.json"""
import sys, json
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x001_full_fock_4d as X
out = []
for n in [0, 1, 3]:
    aa, bb, ww = X.grid(6.0, 12.0, 14, 20)
    M = X.channel_matrix(aa, bb, ww, n, 1.0, 1.0, 1.0)
    pos = aa > 0
    ev, U = np.linalg.eigh(M)
    Mm = (U * np.maximum(-ev, 0)) @ U.T; Mp = (U * np.maximum(ev, 0)) @ U.T
    Pi = (U * (ev < 0)) @ U.T
    Pm = np.diag((~pos).astype(float))
    E0 = np.trace(M @ (Pi - Pm))
    tp = np.trace(Mm[np.ix_(pos, pos)]); tm = np.trace(Mp[np.ix_(~pos, ~pos)])
    A = M[np.ix_(pos, pos)]; trAm = -np.sum(np.minimum(np.linalg.eigvalsh(A), 0))
    out.append(dict(n=n, E0=E0, minus_tp_minus_tm=-tp-tm, tp=tp, tm=tm, trAminus=trAm, ratio_tp_over_trAm=tp/trAm))
    print(out[-1])
json.dump(out, open(sys.argv[1], 'w'), indent=1)
