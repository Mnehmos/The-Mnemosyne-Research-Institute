"""X009 (S002): interval-arithmetic certificates for the CP084 preprint.
One-particle reduced form at fixed x_perp, m=0, unit-SD Gaussians in u, v (archive/ernest-cp084 README; K001):
  <T_vv> = B_b /(4 pi^2) * sum_ij c_i c_j / sqrt(|I_i||I_j|) * int_{I_i} int_{I_j} (a+a') sqrt(a a') exp(-(a-a')^2/2)
with B_b = (1/W) int int_{[0,W]^2} exp(-(b-b')^2/2) for a normalised box of width W in b.
Part 1 (H2.2): ERNEST two-bin state. Part 2 (H2.1): two fermions (opposite good-component spin) in one orbital with a
binned a-profile. Interval enclosure: each bin split into k cells; cell integral in area x f(cell) using mpmath.iv.
Usage: python3 x009_certify.py OUT.json"""
import sys, json
import numpy as np
from mpmath import iv, mp, mpf
iv.dps = 30; mp.dps = 30
def f_iv(a, ap):
    return (a + ap) * iv.sqrt(a * ap) * iv.exp(-(a - ap)**2 / 2)
def cells(lo, hi, k):
    lo = iv.mpf(lo); hi = iv.mpf(hi); h = (hi - lo) / k
    return [iv.mpf([(lo + i*h).a, (lo + (i+1)*h).b]) for i in range(k)], h
def bin_matrix(bins, k):
    """interval enclosure of M_ij = int_{I_i} int_{I_j} f / sqrt(|I_i||I_j|)"""
    C = [cells(lo, hi, k) for lo, hi in bins]; n = len(bins); M = [[None]*n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            s = iv.mpf(0)
            for x in C[i][0]:
                for y in C[j][0]:
                    s += f_iv(x, y)
            s = s * C[i][1] * C[j][1] / iv.sqrt((iv.mpf(bins[i][1]) - bins[i][0]) * (iv.mpf(bins[j][1]) - bins[j][0]))
            M[i][j] = M[j][i] = s
    return M
def quad_form(M, c):
    s = iv.mpf(0)
    for i in range(len(c)):
        for j in range(len(c)):
            s += iv.mpf(c[i]) * iv.mpf(c[j]) * M[i][j]
    return s
def B_box_lower(W):
    W = iv.mpf(W)  # (2/W) int_0^W (W-t) e^{-t^2/2} dt >= sqrt(2pi)(1-e^{-W^2/2}) - (2/W)(1-e^{-W^2/2})
    return (iv.sqrt(2*iv.pi) - 2/W) * (1 - iv.exp(-W**2/2))
pi2 = 4 * iv.pi**2
bound = -1 / (96 * iv.pi**3)
out = {}
# Part 1: ERNEST CP084 two-bin
B1 = 2*(iv.sqrt(iv.pi/2)*iv.mpf(mp.erf(1/mp.sqrt(2))) - (1 - iv.exp(-iv.mpf(1)/2)))  # unit box, (erf from mp, 30 digits)
bins1 = [('0.099', '0.101'), ('0.299', '0.301')]
M1 = bin_matrix(bins1, 40)
c1 = [3/np.sqrt(10), -1/np.sqrt(10)]
E1 = B1 / pi2 * quad_form(M1, [iv.mpf(3)/iv.sqrt(10), iv.mpf(-1)/iv.sqrt(10)])
out['ernest_two_bin'] = dict(enclosure=[str(E1.a), str(E1.b)], certificate='-1173005129/12500000000000000',
                             cert_value=float(mpf(-1173005129)/mpf(12500000000000000)),
                             below_cert=bool(E1.b <= iv.mpf(-1173005129)/iv.mpf(12500000000000000)))
print(out['ernest_two_bin'], flush=True)
# Part 2: binned a-profile from the float eigenvector, rounded to 6-digit rationals
amax, nb = 8.0, 40
edges = np.linspace(0, amax, nb+1); bins = [(iv.mpf(i)*int(amax)/nb, iv.mpf(i+1)*int(amax)/nb) for i in range(nb)]
# float matrix for the eigenvector (Gauss-Legendre 12 points per bin)
xg, wg = np.polynomial.legendre.leggauss(12)
Mf = np.zeros((nb, nb)); h = amax/nb
pts = [(edges[i] + h*(xg+1)/2, wg*h/2) for i in range(nb)]
for i in range(nb):
    for j in range(nb):
        A, Ap = np.meshgrid(pts[i][0], pts[j][0], indexing='ij')
        Mf[i, j] = np.einsum('i,j,ij->', pts[i][1], pts[j][1], (A+Ap)*np.sqrt(A*Ap)*np.exp(-(A-Ap)**2/2)) / h
ev, U = np.linalg.eigh(Mf); v = U[:, 0]; v = v / np.linalg.norm(v)
c = [float(round(float(x), 6)) for x in v]
norm2 = sum(iv.mpf(repr(x))**2 for x in c)
M2 = bin_matrix([(e0, e1) for e0, e1 in bins], 12)
q = quad_form(M2, [repr(x) for x in c]) / norm2
W = 40
Bw = B_box_lower(W)
E_one = q / pi2 * Bw   # q < 0, Bw lower bound -> upper bound on E_one is (q.b/pi2.a)*Bw.a ... use interval product, then take .b
E_two = 2 * E_one
out['two_fermion'] = dict(a_bins=nb, a_max=amax, b_box_width=W, float_lambda_min_binned=float(ev[0]/(4*np.pi**2)),
                          coeffs=c, one_particle_enclosure=[str(E_one.a), str(E_one.b)],
                          two_particle_enclosure=[str(E_two.a), str(E_two.b)],
                          bound=[str(bound.a), str(bound.b)], certified_violation=bool(E_two.b < bound.a),
                          note='first-order cell enclosure too wide (strong cancellation); see x010')
print({k: v for k, v in out['two_fermion'].items() if k != 'coeffs'}, flush=True)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
