"""G06 — Rigidity (MPL25 review draft): computational ingredients (symbolic)."""
import json, sys, itertools, time
import sympy as sp

OUT = {}
X = sp.symbols('x0:4')


def christoffel(g, ginv, coords):
    n = len(coords)
    return [[[sp.Rational(1, 2) * sum(ginv[a, e] * (sp.diff(g[e, b], coords[c]) + sp.diff(g[e, c], coords[b])
                                                     - sp.diff(g[b, c], coords[e])) for e in range(n))
              for c in range(n)] for b in range(n)] for a in range(n)]


def ricci(g, coords):
    n = len(coords); ginv = g.inv()
    Gm = christoffel(g, ginv, coords)
    Ric = sp.zeros(n, n)
    for b, c in itertools.product(range(n), repeat=2):
        Ric[b, c] = sum(sp.diff(Gm[a][b][c], coords[a]) - sp.diff(Gm[a][b][a], coords[c])
                        + sum(Gm[a][a][e] * Gm[e][b][c] - Gm[a][c][e] * Gm[e][b][a] for e in range(n))
                        for a in range(n))
    R = sum(ginv[b, c] * Ric[b, c] for b in range(n) for c in range(n))
    return Ric, R, ginv


# ---------- G06a conformal scalar curvature on a curved background ----------
t0 = time.time()
g0 = sp.diag(-(1 + X[1] ** 2), 1, 1 + X[2] ** 2, 1 + X[0] * X[3] / 3)
u = sp.Function('u')(*X)
_, R0, g0inv = ricci(g0, X)
g = sp.exp(2 * u) * g0
_, Rg, _ = ricci(g, X)
sq = sp.sqrt(-g0.det())
box0 = sum(sp.diff(sq * g0inv[a, b] * sp.diff(u, X[b]), X[a]) for a in range(4) for b in range(4)) / sq
du2 = sum(g0inv[a, b] * sp.diff(u, X[a]) * sp.diff(u, X[b]) for a in range(4) for b in range(4))
pred = sp.exp(-2 * u) * (R0 - 6 * box0 - 6 * du2)
# evaluate difference at random rational points with u replaced by a polynomial (avoid giant simplify)
upoly = sp.Rational(1, 3) * X[0] - sp.Rational(2, 5) * X[1] ** 2 + X[2] * X[3] / 7 + X[0] ** 2 * X[1] / 4 - X[3] ** 3 / 9
diffexpr = (Rg - pred).subs(u, upoly).doit()
pts = [dict(zip(X, p)) for p in [(sp.Rational(1, 3), sp.Rational(1, 5), -sp.Rational(1, 2), sp.Rational(2, 7)),
                                  (0, sp.Rational(1, 2), sp.Rational(1, 3), -sp.Rational(1, 4)),
                                  (sp.Rational(-1, 6), 0, sp.Rational(3, 4), sp.Rational(1, 9))]]
vals = [sp.nsimplify(sp.simplify(diffexpr.subs(p))) for p in pts]
OUT['G06a'] = dict(diff_at_points=[str(v) for v in vals], holds=all(v == 0 for v in vals), sec=round(time.time() - t0, 1))
print('G06a', OUT['G06a'], flush=True)

# ---------- G06b,c at a point with u = du = 0 on Minkowski ----------
eta = sp.diag(-1, 1, 1, 1)
H = sp.Matrix([[1, 2, 0, -1], [2, 3, 1, 0], [0, 1, -1, 2], [-1, 0, 2, -1]]) / 5   # symmetric
trH = sum(eta.inv()[a, b] * H[a, b] for a in range(4) for b in range(4))
H = H - trH * eta / 4   # trace-free wrt eta
uq = sum(H[a, b] * X[a] * X[b] for a in range(4) for b in range(4)) / 2 + sum(
    sp.Rational(c, 11) * X[a] * X[b] * X[e] for (a, b, e), c in zip([(0, 1, 2), (1, 1, 3), (0, 0, 0)], [1, -2, 3]))
gq = sp.exp(2 * uq) * eta
Ric, R, _ = ricci(gq, X)
o = {x: 0 for x in X}
G0 = (Ric - R * gq / 2).subs(o)
OUT['G06b'] = dict(G_at_p_plus_2H_zero=sp.simplify(G0 + 2 * H) == sp.zeros(4, 4), R_at_p=str(sp.simplify(R.subs(o))))
print('G06b', OUT['G06b'], flush=True)
lam, kap, Lam = sp.symbols('lambda kappa Lambda')
etav = [1, 2, 0, 1]   # non-null covector: eta^{-1}(v,v) = -1+4+0+1 = 4
ul = uq + lam * sum(etav[a] * etav[b] * X[a] * X[b] for a in range(4) for b in range(4)) / 2
_, Rl, _ = ricci(sp.exp(2 * ul) * eta, X)
tl = (4 * Lam - Rl.subs(o)) / kap
slope = sp.simplify(sp.diff(tl, lam))
OUT['G06c'] = dict(slope=str(slope), predicted=str(6 * 4 / kap), holds=sp.simplify(slope - 24 / kap) == 0)
print('G06c', OUT['G06c'], flush=True)


# ---------- G06d Helmholtz test for c(x,psi,dpsi)(6 box psi + 4 Lambda psi^3) ----------
def helmholtz(dim, deg, LamVal):
    coords = sp.symbols('y0:%d' % dim)
    sig = [-1] + [1] * (dim - 1)
    maxo = 3
    idx = [k for k in itertools.product(range(maxo + 1), repeat=dim) if sum(k) <= maxo]
    U = {k: sp.Symbol('u_' + ''.join(map(str, k))) for k in idx}
    Pp = {k: sp.Symbol('p_' + ''.join(map(str, k))) for k in idx}

    def shift(k, i):
        kk = list(k); kk[i] += 1; return tuple(kk)

    def Dtot(expr, i):
        out = sp.diff(expr, coords[i])
        for k in idx:
            kk = shift(k, i)
            if kk in U:
                out += sp.diff(expr, U[k]) * U[kk] + sp.diff(expr, Pp[k]) * Pp[kk]
        return out

    z = tuple([0] * dim)
    e = [tuple(1 if j == i else 0 for j in range(dim)) for i in range(dim)]
    ee = [tuple(2 if j == i else 0 for j in range(dim)) for i in range(dim)]
    vars_c = list(coords) + [U[z]] + [U[e[i]] for i in range(dim)]
    monos = [m for m in itertools.product(range(deg + 1), repeat=len(vars_c)) if sum(m) <= deg]
    cs = sp.symbols('k0:%d' % len(monos))
    cfun = sum(ci * sp.prod([v ** p for v, p in zip(vars_c, m)]) for ci, m in zip(cs, monos))
    box = sum(sig[i] * U[ee[i]] for i in range(dim))
    F = cfun * (6 * box + 4 * LamVal * U[z] ** 3)
    order_of = {k: sum(k) for k in idx}
    DF = sum(sp.diff(F, U[k]) * Pp[k] for k in idx if order_of[k] <= 2)
    adj = 0
    for k in idx:
        if order_of[k] > 2:
            continue
        term = sp.diff(F, U[k]) * Pp[z]
        for i in range(dim):
            for _ in range(k[i]):
                term = -Dtot(term, i)
        adj += term
    diffe = sp.expand(DF - adj)
    allvars = list(coords) + list(U.values()) + list(Pp.values())
    eqs = sp.Poly(diffe, *allvars).coeffs()
    sol = sp.solve(eqs, cs, dict=True)
    free = []
    if sol:
        s = sol[0]
        cf = sp.expand(cfun.subs(s))
        free = sorted(str(v) for v in cf.free_symbols if str(v).startswith('k'))
        return dict(dim=dim, deg=deg, Lambda=str(LamVal), n_unknowns=len(cs), general_solution_c=str(cf), free_params=free)
    return dict(dim=dim, deg=deg, Lambda=str(LamVal), n_unknowns=len(cs), general_solution_c='0 only')


hres = []
for dim, deg, LamVal in [(2, 3, 0), (2, 3, sp.Rational(1, 3)), (4, 2, sp.Rational(1, 3)), (4, 2, 0)]:
    t0 = time.time()
    r = helmholtz(dim, deg, LamVal); r['sec'] = round(time.time() - t0, 1)
    hres.append(r); print('G06d', r, flush=True)
OUT['G06d'] = hres
json.dump(OUT, open(sys.argv[1], 'w'), indent=1, default=str)
