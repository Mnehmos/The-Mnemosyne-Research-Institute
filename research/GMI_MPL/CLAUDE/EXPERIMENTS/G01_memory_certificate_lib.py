"""G01 — Memory (RESEARCH 04) p.3: exact moment-exclusion certificate.

G01a  recompute P_j(X), Bernstein coefficients of P18 on [0,1/2],[1/2,1]; compare max.
G01b  re-derive recursion coefficients from the generator (symbolic).
G01c  smallest j with P_j < 0 certified on [0,1] (adaptive Bernstein subdivision).
G01d  strengthened certificate using |Z|<=1, for k >= k0 < 1.
All arithmetic exact (fractions / sympy rationals).
"""
import json, sys, time
from fractions import Fraction as Fr
from math import comb
import sympy as sp

OUT = {}
X = sp.symbols('X')
a, b, d = Fr(9, 10), Fr(11, 10), Fr(13, 10)
rstar = (d - b) / a                       # = 2/9


def P_seq(k0, jmax, r=rstar):
    """P_0..P_jmax as sympy Poly in X over QQ (k = k0 lower bound)."""
    P = [sp.Poly(1, X, domain='QQ'), sp.Poly(sp.Rational(r.numerator, r.denominator), X, domain='QQ')]
    c = sp.Poly(1 - X, X, domain='QQ')
    for j in range(1, jmax):
        lin = sp.Poly(X * sp.Rational(11, 9), X, domain='QQ')
        if j % 2 == 1:
            lin = lin + sp.Poly(sp.Rational(2) * sp.nsimplify(k0) / (j * sp.Rational(9, 10)), X, domain='QQ')
        P.append(c * P[j - 1] - lin * P[j])
    return P


def bernstein(poly, lo, hi):
    """Bernstein coefficients of poly on [lo,hi] (exact)."""
    u = sp.symbols('u')
    q = sp.Poly(poly.as_expr().subs(X, lo + (hi - lo) * u), u, domain='QQ')
    n = q.degree() if q.degree() > 0 else 0
    al = [q.coeff_monomial(u ** l) for l in range(n + 1)]
    return [sum(al[l] * sp.Rational(comb(j, l), comb(n, l)) for l in range(j + 1)) for j in range(n + 1)], n



# certifiers (copied from G01)

def certify_negative(poly, lo=sp.Integer(0), hi=sp.Integer(1), depth=0, maxdepth=12):
    """True iff Bernstein subdivision proves poly<0 on [lo,hi]."""
    bc, _ = bernstein(poly, lo, hi)
    if all(x < 0 for x in bc):
        return True
    if bc[0] >= 0 or bc[-1] >= 0:  # endpoint value non-negative -> cannot be proved
        if poly.eval(lo) >= 0 or poly.eval(hi) >= 0:
            return False
    if depth >= maxdepth:
        return False
    mid = (lo + hi) / 2
    return certify_negative(poly, lo, mid, depth + 1, maxdepth) and certify_negative(poly, mid, hi, depth + 1, maxdepth)



def certify_interval(Ps, lo, hi, jmax, depth=0, maxdepth=14, log=None):
    """Find a contradiction polynomial Q (Q>0 on [lo,hi] impossible) among:
       -P_{2i} (even moment >= 0);  P_{2i+1} - P_{2i'} for i'<=i (m_odd <= m_even'); P_{2i+1} - 1.
       Returns True if every point of [lo,hi] is covered (with subdivision)."""
    cands = []
    for jj in range(2, jmax + 1):
        if jj % 2 == 0:
            cands.append(('-P%d' % jj, -Ps[jj]))
        else:
            cands.append(('P%d-1' % jj, Ps[jj] - 1))
            for ip in range(0, jj, 2):
                cands.append(('P%d-P%d' % (jj, ip), Ps[jj] - Ps[ip]))
    # quick numeric screen at midpoint
    midf = float((lo + hi) / 2)
    scored = sorted(cands, key=lambda t: -float(t[1].eval(sp.Rational(midf).limit_denominator(10**6))))
    for name, Q in scored[:6]:
        bc, _ = bernstein(Q, lo, hi)
        if all(x > 0 for x in bc):
            if log is not None:
                log.append((str(lo), str(hi), name))
            return True
    if depth >= maxdepth:
        if log is not None:
            log.append((str(lo), str(hi), 'FAILED'))
        return False
    mid = (lo + hi) / 2
    return (certify_interval(Ps, lo, mid, jmax, depth + 1, maxdepth, log)
            and certify_interval(Ps, mid, hi, jmax, depth + 1, maxdepth, log))


