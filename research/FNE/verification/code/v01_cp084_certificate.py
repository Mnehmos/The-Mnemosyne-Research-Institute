#!/usr/bin/env python3
"""V01: independent rigorous (interval-arithmetic) check of the CP084 two-bin certificate.
Reduced one-particle matrix (CP084 README; independently re-derived as FNE cycle-1 C2 and reproduced in E01):
  K_ij = B_J/(4 pi^2 sqrt(|I_i||I_j|)) * int_{I_i} int_{I_j} (a+a') sqrt(a a') exp(-(a-a')^2/2) da da'
  B_J  = int_0^1 int_0^1 exp(-(b-b')^2/2) db db'
Trial c = (3,-1)/sqrt(10).  Claimed: c^T K c <= -1173005129/12500000000000000.
Method: split each bin into N cells, enclose the integrand on every cell pair with mpmath.iv, sum.
All arithmetic is outward-rounded interval arithmetic, so the enclosure is rigorous (modulo mpmath.iv correctness)."""
import json, sys
from fractions import Fraction
from mpmath import iv, mp
iv.dps = 40; mp.dps = 40

def cells(lo, hi, N):
    lo, hi = iv.mpf(lo), iv.mpf(hi); h = (hi - lo) / N
    return [iv.mpf([(lo + k * h).a, (lo + (k + 1) * h).b]) for k in range(N)], h

def I(binA, binB, N):
    ca, ha = cells(*binA, N); cb, hb = cells(*binB, N); s = iv.mpf(0)
    for x in ca:
        for y in cb:
            s += (x + y) * iv.sqrt(x * y) * iv.exp(-(x - y) ** 2 / 2)
    return s * ha * hb

def BJ(N):
    c, h = cells(0, 1, N); s = iv.mpf(0)
    for x in c:
        for y in c:
            s += iv.exp(-(x - y) ** 2 / 2)
    return s * h * h

if __name__ == '__main__':
    I1 = ('0.099', '0.101'); I2 = ('0.299', '0.301'); w = iv.mpf('0.002')
    out = {}
    for N in (16, 48):
        i11, i12, i22 = I(I1, I1, N), I(I1, I2, N), I(I2, I2, N)
        S = (9 * i11 - 6 * i12 + i22) / 10            # c^T (unnormalized integrals) c
        b = BJ(4 * N)
        val = b * S / (4 * iv.pi ** 2 * w)
        claimed = iv.mpf(Fraction(-1173005129, 12500000000000000).numerator) / iv.mpf(12500000000000000)
        out[N] = {'BJ': [str(b.a), str(b.b)], 'expectation_enclosure': [str(val.a), str(val.b)],
                  'certificate_holds': bool(val.b <= claimed.a)}
        print(N, out[N], flush=True)
    # non-rigorous high-precision 2x2 minimum for comparison with the reported -2.311783713e-7
    f = lambda A, B: mp.quad(lambda x: mp.quad(lambda y: (x + y) * mp.sqrt(x * y) * mp.exp(-(x - y) ** 2 / 2), [mp.mpf(B[0]), mp.mpf(B[1])]), [mp.mpf(A[0]), mp.mpf(A[1])])
    bj = mp.quad(lambda x: mp.quad(lambda y: mp.exp(-(x - y) ** 2 / 2), [0, 1]), [0, 1])
    K = mp.matrix([[f(I1, I1), f(I1, I2)], [f(I1, I2), f(I2, I2)]]) * bj / (4 * mp.pi ** 2 * mp.mpf('0.002'))
    ev = mp.eigsy(K, eigvals_only=True)
    out['twobin_min_eig'] = mp.nstr(min(ev), 12)
    out['trial_31'] = mp.nstr((9 * K[0, 0] - 6 * K[0, 1] + K[1, 1]) / 10, 12)
    print(out['twobin_min_eig'], out['trial_31'])
    json.dump(out, open(sys.argv[1], 'w'), indent=1)
