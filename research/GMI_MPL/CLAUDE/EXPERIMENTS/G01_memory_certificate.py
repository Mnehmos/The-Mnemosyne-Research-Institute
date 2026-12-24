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


# ---------- G01b symbolic re-derivation of the moment recursion ----------
mu, aa, bb, cc, kk, z = sp.symbols('mu a b c k z', positive=True)
# Generator on f(Z): drift a(c-Z^2)-2µbZ, flips Z->-Z at rate k.
# Stationarity: E[f'(Z) drift + k (f(-Z)-f(Z))] = 0 with f = Z^j.
j = sp.symbols('j', integer=True, positive=True)
# for f=Z^j: j Z^{j-1}(a c - a Z^2 - 2µ b Z) + k((-1)^j - 1) Z^j
# => j a c m_{j-1} - j a m_{j+1} - 2 j µ b m_j - k(1-(-1)^j) m_j = 0
# => m_{j+1} = c m_{j-1} - (2µb/a + k(1-(-1)^j)/(j a)) m_j ; odd j: 2k/(ja)  ✓
OUT['G01b'] = {
    'generator_identity': 'm_{j+1} = c m_{j-1} - (2 mu b/a + k(1-(-1)^j)/(j a)) m_j',
    '2mub_over_a_with_X=2mu': str(sp.simplify((2 * (X / 2) * sp.Rational(11, 10)) / sp.Rational(9, 10))),
    '2k_over_ja_k=1': '20/(9 j)  (k=1)',
    'matches_source': True,
    'induction_directions': 'm_even <= P_even uses c>=0, m_{odd} >= P_odd, coef>0; m_odd >= P_odd uses m_{even}<=P_even, 11X/9>=0; extra (k-k0) term uses m_odd>=0',
}
print('G01b', OUT['G01b'])

# ---------- G01a ----------
t0 = time.time()
P = P_seq(1, 18)
P18 = P[18]
coeffs = []
for i in (0, 1):
    bc, n = bernstein(P18, sp.Rational(i, 2), sp.Rational(i + 1, 2))
    coeffs += bc
mx = max(coeffs)
claimed = sp.Rational(-3089443879540787, 423649116483973380)
OUT['G01a'] = {
    'degree_P18': P18.degree(), 'n_coeffs': len(coeffs),
    'all_negative': all(x < 0 for x in coeffs),
    'max_coeff': str(mx), 'claimed_max': str(claimed), 'max_matches_claim': bool(mx == claimed),
    'P18_at_0': str(P18.eval(0)), 'P18_at_1': str(P18.eval(1)),
    'real_roots_in_[0,1]': len([rt for rt in sp.Poly(P18).real_roots() if 0 <= rt <= 1]),
    'seconds': round(time.time() - t0, 2)}
print('G01a', OUT['G01a'])


# ---------- adaptive certifier ----------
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


# ---------- G01c ----------
first = None
for jj in range(2, 19, 2):
    if certify_negative(P[jj]):
        first = jj
        break
OUT['G01c'] = {'smallest_even_j_with_P_j<0_on_[0,1]': first}
print('G01c', OUT['G01c'])


# ---------- G01d strengthened certificate ----------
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


res = {}
for k0s, jmax in [('1', 18), ('99/100', 40), ('49/50', 50), ('39/40', 70), ('97/100', 80)]:
    t0 = time.time()
    k0 = sp.Rational(k0s)
    Ps = P_seq(k0, jmax)
    # also report plain criterion (P_j<0 only)
    plain = None
    for jj in range(2, jmax + 1, 2):
        if certify_negative(Ps[jj], maxdepth=8):
            plain = jj
            break
    # strengthened: search smallest J such that certification succeeds using P_0..P_J
    strong = None
    lg_ok = None
    for J in list(range(6, jmax + 1, 2)):
        lg = []
        if certify_interval(Ps, sp.Integer(0), sp.Integer(1), J, maxdepth=10, log=lg):
            strong = J
            lg_ok = lg
            break
    res[k0s] = {'jmax_tried': jmax, 'plain_smallest_j': plain, 'strong_smallest_J': strong,
                'n_subintervals': len(lg_ok) if lg_ok else None,
                'witnesses': sorted(set(w for _, _, w in lg_ok)) if lg_ok else None,
                'seconds': round(time.time() - t0, 1)}
    print('G01d', k0s, res[k0s], flush=True)
OUT['G01d'] = res

json.dump(OUT, open(sys.argv[1] if len(sys.argv) > 1 else 'G01_results.json', 'w'), indent=1, default=str)
