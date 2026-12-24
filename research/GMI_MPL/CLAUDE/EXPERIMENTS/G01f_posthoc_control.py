"""G01f (POST HOC control, replaces the slow k0=0.967 branch of G01e):
For k0 below k_c, evaluate every witness polynomial of the strengthened certificate EXACTLY at the
rational point X0 = 2*mu_c (mu_c ~ 0.06738 from G02c). If no witness is positive there, no subdivision
can certify [0,1] with indices <= J. For k0 above k_c the same point must have a positive witness."""
import json, sys
from fractions import Fraction as Fr

def P_seq(k0, jmax, X):
    P = [Fr(1), Fr(2, 9)]
    for j in range(1, jmax):
        lin = Fr(11, 9) * X + (Fr(20, 9) * k0 / j if j % 2 else 0)
        P.append((1 - X) * P[j - 1] - lin * P[j])
    return P

def witnesses_positive(P, J):
    w = []
    for j in range(2, J + 1):
        if j % 2 == 0:
            if -P[j] > 0: w.append('-P%d' % j)
        else:
            if P[j] - 1 > 0: w.append('P%d-1' % j)
            for ip in range(0, j, 2):
                if P[j] - P[ip] > 0: w.append('P%d-P%d' % (j, ip)); break
    return w

out = {}
for X0 in (Fr(13476, 100000), Fr(1348, 10000), Fr(135, 1000)):
    for k0 in (Fr(967, 1000), Fr(9675, 10000), Fr(96755, 100000), Fr(9677, 10000), Fr(968, 1000)):
        P = P_seq(k0, 400, X0)
        w = witnesses_positive(P, 400)
        out['X0=%s,k0=%s' % (X0, k0)] = dict(any_positive_witness_J_le_400=bool(w), first=w[:3])
        print(X0, k0, bool(w), w[:2], flush=True)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
