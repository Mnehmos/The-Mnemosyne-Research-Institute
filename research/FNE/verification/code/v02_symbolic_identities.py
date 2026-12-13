#!/usr/bin/env python3
"""V02 (computer algebra, sympy; not a formal proof): identities used by the spin-decoupling lemma and the
temporal-UV theorem, for the Dirac representation and symbolic (p_x, p_y, p_z, m).
 (S1) A Lambda_+(p) A = (a/E) A,                         A = (1 - alpha_z)/2, Lambda_+ = (1 + H(p)/E)/2
 (S2) A Lambda_v(q) A = (a_q/E_q) A,                     Lambda_v(q) = (1 - H(-q)/E_q)/2
 (S3) A alpha_x A = A alpha_y A = A beta A = 0,  alpha_z A = -A
 (S4) Tr[Lambda_+(p) A Lambda_v(q) A] = 2 a_p a_q/(E_p E_q)  (any m; reduces to 1b of the Campaign II ledger at m = 0)
 (S5) two-sheet 2x2 eigenvalue: eig of [[(1-c)^2, sqrt(1-c^2)], [sqrt(1-c^2), (1+c)^2]] = 1 + c^2 -/+ sqrt(1+3c^2)
 (S6) AM-GM determinant: det [[2a, a+b], [a+b, 2b]] = -(a-b)^2"""
import json, sys, sympy as sp
I2 = sp.eye(2); Z2 = sp.zeros(2)
sx = sp.Matrix([[0, 1], [1, 0]]); sy = sp.Matrix([[0, -sp.I], [sp.I, 0]]); sz = sp.Matrix([[1, 0], [0, -1]])
blk = lambda a, b, c, d: sp.Matrix(sp.BlockMatrix([[a, b], [c, d]]))
ax, ay, az = (blk(Z2, s, s, Z2) for s in (sx, sy, sz)); beta = blk(I2, Z2, Z2, -I2); one = sp.eye(4)
px, py, pz, qx, qy, qz, m = sp.symbols('p_x p_y p_z q_x q_y q_z m', real=True)
Ep = sp.sqrt(px**2 + py**2 + pz**2 + m**2); Eq = sp.sqrt(qx**2 + qy**2 + qz**2 + m**2)
H = lambda kx, ky, kz: ax * kx + ay * ky + az * kz + beta * m
A = (one - az) / 2
Lp = (one + H(px, py, pz) / Ep) / 2
Lv = (one - H(-qx, -qy, -qz) / Eq) / 2
ap = (Ep - pz) / 2; aq = (Eq - qz) / 2
res = {}
res['S1'] = sp.simplify(A * Lp * A - ap / Ep * A) == sp.zeros(4)
res['S2'] = sp.simplify(A * Lv * A - aq / Eq * A) == sp.zeros(4)
res['S3'] = all(sp.simplify(A * X * A) == sp.zeros(4) for X in (ax, ay, beta)) and sp.simplify(az * A + A) == sp.zeros(4)
res['S4'] = sp.simplify((Lp * A * Lv * A).trace() - 2 * ap * aq / (Ep * Eq)) == 0
c = sp.symbols('c', positive=True)
M = sp.Matrix([[(1 - c)**2, sp.sqrt(1 - c**2)], [sp.sqrt(1 - c**2), (1 + c)**2]])
lam = sp.symbols('lam')
res['S5'] = all(sp.simplify(M.charpoly(lam).as_expr().subs(lam, 1 + c**2 + s * sp.sqrt(1 + 3 * c**2))) == 0 for s in (1, -1))
a, b = sp.symbols('a b', real=True)
res['S6'] = sp.expand(sp.Matrix([[2 * a, a + b], [a + b, 2 * b]]).det() + (a - b)**2) == 0
print(res); json.dump({k: bool(v) for k, v in res.items()}, open(sys.argv[1], 'w'), indent=1)
