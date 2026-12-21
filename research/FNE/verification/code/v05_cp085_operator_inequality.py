#!/usr/bin/env python3
"""V05: direct numerical test of the CP085 operator inequality K >= -Q on L^2(0, inf; da)  (L_v = 1; G_u >= 0 factors out),
  K(a,a') = (a+a') sqrt(aa') exp(-(a-a')^2/2),
  Q(a,a') = 2 sqrt(aa') int_0^inf s h(a+s) h(a'+s) ds,  h(x) = (2/pi)^{1/4} exp(-x^2),
  and check Tr Q = sqrt(2/pi)/24. Nystrom on Gauss-Legendre grids of [0, A]; reports lambda_min(K + Q) / lambda_max(K)."""
import json, sys, numpy as np
from scipy.linalg import eigh
from scipy.special import erfc

def Qker(a, b):
    # int_0^inf s h(a+s) h(b+s) ds, h^2 normalization: h(x)h(y) = sqrt(2/pi) exp(-x^2-y^2)
    # exponent -(a+s)^2-(b+s)^2 = -2(s+c)^2 + (a-b)^2/2*... with c = (a+b)/2
    c = (a + b) / 2; d2 = (a - b) ** 2 / 2
    # int_0^inf s e^{-2(s+c)^2} ds = e^{-2c^2}/4 - c*sqrt(pi/8)*erfc(sqrt2 c)
    I = np.exp(-2 * c ** 2) / 4 - c * np.sqrt(np.pi / 8) * erfc(np.sqrt(2) * c)
    return np.sqrt(2 / np.pi) * np.exp(-d2) * I

out = []
for A, n in [(6, 80), (10, 120), (16, 200), (16, 320)]:
    u, w = np.polynomial.legendre.leggauss(n); a = A / 2 * (u + 1); w = A / 2 * w
    sa = np.sqrt(a); K = np.add.outer(a, a) * np.outer(sa, sa) * np.exp(-np.subtract.outer(a, a) ** 2 / 2)
    Q = 2 * np.outer(sa, sa) * Qker(a[:, None], a[None, :])
    sw = np.sqrt(w); Kn = sw[:, None] * K * sw[None, :]; Qn = sw[:, None] * Q * sw[None, :]
    lK = eigh(Kn, eigvals_only=True); lKQ = eigh(Kn + Qn, eigvals_only=True)
    r = dict(A=A, n=n, lam_min_K=float(lK[0]), lam_min_K_plus_Q=float(lKQ[0]), lam_max_K=float(lK[-1]),
             trace_Q=float(np.trace(Qn)), trace_Q_claim=float(np.sqrt(2 / np.pi) / 24))
    out.append(r); print(r)
json.dump(out, open(sys.argv[1], 'w'), indent=1)

# constants: C_n = C 2^{3/4}/(3 pi^{1/4}),  C_p = 2 C sqrt(2 * sqrt(pi)/60)  (pair part: 2 sqrt(P_u) ||F/sqrt(b+b')||_HS,
# squared HS norm = C^2 * 2N * sqrt(pi)/(60 L_v^6 L_u)), C = 1/(4 pi^2); claim C_* = 0.0229800022507
from mpmath import mp, mpf, pi, sqrt, quad
mp.dps = 30
C = 1 / (4 * pi ** 2)
Cn = C * mpf(2) ** (mpf(3) / 4) / (3 * pi ** (mpf(1) / 4))
Cp = 2 * C * sqrt(2 * sqrt(pi) / 60)
t_int = quad(lambda t: (2 * t - 1) ** 2 * t * (1 - t), [0, 1])
consts = dict(C_n=str(Cn), C_p=str(Cp), C_star=str(Cn + Cp), C_star_claim='0.0229800022507', a_fraction_integral=str(t_int))
print(consts)
out.append(consts); json.dump(out, open(sys.argv[1], 'w'), indent=1)
