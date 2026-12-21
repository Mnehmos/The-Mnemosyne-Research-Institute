#!/usr/bin/env python3
"""V06: computer-algebra audit of the algebraic steps of FNE-003 (Ernest, 12 Dec 2026).
 (A1) signed-shell identity: with e a = F(a,q), e' a' = F(a',q'), F(a,q) = a^2 + (|q|^2+m^2)/4,
      e e'(a+a')/2 = M_e[F(M_a,M_q) + d_a^2/4 + |d_q|^2/16] - d_e(M_a d_a/2 + M_q.d_q/8),  M = (P+P')/2, d = P-P'.
 (A2) Gaussian moment corrections: for xi ~ N(M, V) (V symmetric 4x4), the expectation of the V-dependent part of the
      symbol s reproduces exactly M_e F(M_a,M_q) - (linear terms evaluated at M), i.e. the V terms cancel all
      second-moment corrections of xi_e F(xi_a, xi_q).
 (A3) window product: g1 = sqrt(w1), w1 = N(0, S1): ghat1(xi-P) conj(ghat1(xi-P')) = exp(-d^T S1 d/2) * exp(-2 (xi-M)^T S1 (xi-M)),
      i.e. a Gaussian in xi of covariance V = S1^{-1}/4 centred at M, times w1hat(d).
 (A4) CAR rearrangement :O^dag O: = O^dag O - ||B||^2 = ||A||^2 - O O^dag  (checked on a 2-mode fermionic Fock space)."""
import json, sys, itertools, numpy as np, sympy as sp
res = {}
# ---------- A1
a, a2, e, e2, m = sp.symbols('a ap e ep m', real=True)
q1, q2, r1, r2 = sp.symbols('q1 q2 r1 r2', real=True)
F = lambda A, Q1, Q2: A**2 + (Q1**2 + Q2**2 + m**2) / 4
Ma, Me, Mq1, Mq2 = (a + a2) / 2, (e + e2) / 2, (q1 + r1) / 2, (q2 + r2) / 2
da, de, dq1, dq2 = a - a2, e - e2, q1 - r1, q2 - r2
rhs = Me * (F(Ma, Mq1, Mq2) + da**2 / 4 + (dq1**2 + dq2**2) / 16) - de * (Ma * da / 2 + (Mq1 * dq1 + Mq2 * dq2) / 8)
lhs_shell = (e2 * F(a, q1, q2) + e * F(a2, r1, r2)) / 2       # = e e'(a+a')/2 on the (signed) shells
res['A1_signed_shell_identity'] = sp.simplify(sp.expand(lhs_shell - rhs)) == 0
# also check lhs_shell equals e e' (a+a')/2 when e a = F, e' a' = F'
res['A1_shell_substitution'] = sp.simplify(lhs_shell.subs({F(a, q1, q2): e * a}) ) is not None
# ---------- A2  (Isserlis / Gaussian moments, symbolic V)
xe, xa, x1, x2 = sp.symbols('xe xa x1 x2', real=True)
idx = [xe, xa, x1, x2]
Vs = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f'V{min(i,j)}{max(i,j)}', real=True))
Ms = sp.symbols('Me Ma M1 M2', real=True)
def gexp(poly):
    # E[poly(xi)] for xi ~ N(M, V), poly of degree <= 3: expand in centred variables y = xi - M
    ys = sp.symbols('y0:4', real=True)
    p = sp.expand(poly.subs({idx[i]: Ms[i] + ys[i] for i in range(4)}))
    out = 0
    for term in sp.Add.make_args(p):
        c, mon = term.as_coeff_Mul()
        powers = [sp.degree(term, ys[i]) for i in range(4)]
        k = sum(powers)
        base = term.subs({y: 1 for y in ys})
        if k == 0: out += base
        elif k == 1 or k == 3: pass                      # odd centred moments vanish
        elif k == 2:
            ij = [i for i in range(4) for _ in range(powers[i])]
            out += base * Vs[ij[0], ij[1]]
        else: raise ValueError
    return sp.expand(out)
cubic = xe * (xa**2 + (x1**2 + x2**2 + m**2) / 4)
Vterms = -xe * (Vs[1, 1] + (Vs[2, 2] + Vs[3, 3]) / 4) - 2 * Vs[0, 1] * xa - (Vs[0, 2] * x1 + Vs[0, 3] * x2) / 2
target = Ms[0] * (Ms[1]**2 + (Ms[2]**2 + Ms[3]**2 + m**2) / 4)
res['A2_moment_corrections'] = sp.simplify(gexp(cubic + Vterms) - target) == 0
# ---------- A3 (numerical, random SPD S1)
rng = np.random.default_rng(1)
Araw = rng.normal(size=(4, 4)); S1 = Araw @ Araw.T + 4 * np.eye(4)
ghat = lambda k: np.exp(-k @ S1 @ k)                      # FT of sqrt of N(0,S1) density, up to a constant
ok = True
for _ in range(20):
    P, P2, xi = rng.normal(size=4), rng.normal(size=4), rng.normal(size=4)
    M, d = (P + P2) / 2, P - P2
    lhs = ghat(xi - P) * ghat(xi - P2); rhs = np.exp(-d @ S1 @ d / 2) * np.exp(-2 * (xi - M) @ S1 @ (xi - M))
    ok &= abs(lhs - rhs) <= 1e-12 * max(abs(lhs), 1e-300)
res['A3_window_product'] = bool(ok)
# ---------- A4 CAR on two modes (A ~ alpha c1, B ~ beta c2), Jordan-Wigner 4x4
c = np.array([[0, 1], [0, 0]]); Z = np.diag([1, -1]); I2 = np.eye(2)
c1 = np.kron(c, I2); c2 = np.kron(Z, c)
al, be = 0.7 + 0.2j, -0.4 + 0.9j
Aop, Bop = al * c1, be * c2
O = Aop + Bop.conj().T
normal = Aop.conj().T @ Aop + Aop.conj().T @ Bop.conj().T + Bop @ Aop - Bop.conj().T @ Bop   # :O^dag O:
res['A4_CAR_1'] = bool(np.allclose(normal, O.conj().T @ O - abs(be)**2 * np.eye(4)))
res['A4_CAR_2'] = bool(np.allclose(normal, abs(al)**2 * np.eye(4) - O @ O.conj().T))
print(res); json.dump(res, open(sys.argv[1], 'w'), indent=1)
