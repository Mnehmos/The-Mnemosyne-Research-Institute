"""X010 (S002): two-fermion violation of 2405.10228v2 Eq. 50 with a closed-family trial state, high precision.
Fixed x_perp, m=0, unit-SD Gaussians in u, v. One-particle orbital: a-profile phi(a) = psi(a)/sqrt(a) with
psi(a) = sum_{n=1..N} c_n a^n e^{-tau a} (norm int psi^2/a da), b-profile a normalised box of width W (factor B_W).
<T_vv>_1 = B_W/(4 pi^2) * int int (a+a') psi(a) psi(a') e^{-(a-a')^2/2} / int psi^2/a.
Two fermions: same orbital, the two orthogonal good-component spin vectors (spin acts as identity: cross terms vanish).
Matrix elements reduced to 1D (inner d-integral in closed form with erf), mpmath at 40 digits with two quadrature schemes (tanh-sinh, Gauss-Legendre); the c_n are rounded to
8-digit rationals before the final evaluation, so the reported value is that of an explicit state.
Usage: python3 x010_two_fermion_hp.py OUT.json"""
import sys, json
import numpy as np
from mpmath import mp, mpf, quad, exp, erf, sqrt, pi, factorial, binomial, matrix, eigsy, inf
mp.dps = 40
def Mk(k, s):
    # int_{-s}^{s} d^k e^{-d^2/2} dd
    if k % 2: return mpf(0)
    if k == 0: return sqrt(2*pi)*erf(s/sqrt(2))
    return -2*s**(k-1)*exp(-s**2/2) + (k-1)*Mk(k-2, s)
def num_entry(m, n, tau, method):
    # int_0^inf int_0^inf (a+a') a^m a'^n e^{-tau(a+a')} e^{-(a-a')^2/2}; s=a+a', d=a-a', da da' = ds dd/2
    def inner(s):
        t = mpf(0)
        for i in range(m+1):
            for j in range(n+1):
                if (i+j) % 2: continue
                t += binomial(m, i)*binomial(n, j)*(-1)**j * s**(m+n-i-j) * Mk(i+j, s)
        return t / 2**(m+n)
    return quad(lambda s: s/2*exp(-tau*s)*inner(s), [0, 1, 4, 12, 40, inf], method=method)
def gram(m, n, tau):  # int a^{m+n-1} e^{-2 tau a} da
    k = m + n - 1
    return factorial(k) / (2*tau)**(k+1)
def build(N, tau, method):
    Nm = matrix(N, N); G = matrix(N, N)
    for i in range(N):
        for j in range(i, N):
            Nm[i, j] = Nm[j, i] = num_entry(i+1, j+1, tau, method)
            G[i, j] = G[j, i] = gram(i+1, j+1, tau)
    return Nm, G
def rq(c, Nm, G):
    num = sum(c[i]*c[j]*Nm[i, j] for i in range(len(c)) for j in range(len(c)))
    den = sum(c[i]*c[j]*G[i, j] for i in range(len(c)) for j in range(len(c)))
    return num/den
out = dict(runs=[])
W = mpf(40); BW = sqrt(2*pi)*erf(W/sqrt(2)) - (2/W)*(1 - exp(-W**2/2))
bound = -1/(96*pi**3)
from mpmath import cholesky, inverse
for (N, tau) in [(6, mpf(3)), (8, mpf(4)), (10, mpf(5))]:
    Nm, G = build(N, tau, 'tanh-sinh')
    Lc = cholesky(G); Li = inverse(Lc)
    E, Q = eigsy(Li * Nm * Li.T)
    k = min(range(N), key=lambda i: E[i])
    cv = Li.T * Q[:, k]; mx = max(abs(cv[i]) for i in range(N))
    c = [mpf(round(float(cv[i]/mx), 8)) for i in range(N)]
    q_ts = rq(c, Nm, G)
    Nm2, _ = build(N, tau, 'gauss-legendre'); q_gl = rq(c, Nm2, G)
    E1 = BW/(4*pi**2)*q_ts; E2 = 2*E1
    r = dict(N=N, tau=str(tau), coeffs=[str(x) for x in c], gen_eig_min=str(E[k]), rq_tanh_sinh=str(q_ts),
             rq_gauss_legendre=str(q_gl), rel_diff=float(abs((q_ts - q_gl)/q_ts)), one_particle=str(E1),
             two_particle=str(E2), bound=str(bound), two_over_bound=float(E2/bound), one_over_bound=float(E1/bound),
             one_over_bound_wide_b_limit=float(sqrt(2*pi)/(4*pi**2)*q_ts/bound))
    out['runs'].append(r); print({k2: v for k2, v in r.items() if k2 != 'coeffs'}, flush=True)
out['B_W'] = str(BW); out['W'] = 40
json.dump(out, open(sys.argv[1], 'w'), indent=1)
