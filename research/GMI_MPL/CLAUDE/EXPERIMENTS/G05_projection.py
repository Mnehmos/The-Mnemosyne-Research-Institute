"""G05 — Projection (RESEARCH 02) p.4 explicit examples, and an illustration of L - L* = -B(G_R - G_A)B*."""
import json, sys
import numpy as np
import sympy as sp

OUT = {}
t = sp.symbols('t')
a, b, g = sp.symbols('a b g', nonzero=True)
x = sp.Function('x')(t); f = sp.Function('f')(t)

# ---------- G05a ----------
y = (f - x.diff(t, 2) - a * x) / g          # from x'' + a x + g y = f
eq_y = sp.expand(y.diff(t, 2) + b * y + g * x)   # y'' + b y + g x = 0
reduced = sp.expand(-g * eq_y)                   # = x'''' + (a+b)x'' + (ab-g^2)x - (f''+b f)
target = x.diff(t, 4) + (a + b) * x.diff(t, 2) + (a * b - g ** 2) * x - (f.diff(t, 2) + b * f)
L = sp.Rational(1, 2) * (x.diff(t, 2) ** 2 - (a + b) * x.diff(t) ** 2 + (a * b - g ** 2) * x ** 2)
from sympy.calculus.euler import euler_equations
EL = euler_equations(L, x, t)[0].lhs
OUT['G05a'] = dict(reduction_matches=sp.simplify(reduced - target) == 0,
                   EL=str(sp.simplify(EL)),
                   EL_matches_unforced=sp.simplify(EL - (x.diff(t, 4) + (a + b) * x.diff(t, 2) + (a * b - g ** 2) * x)) == 0)
print('G05a', OUT['G05a'])

# ---------- G05b string ----------
T_, rho, s = sp.symbols('T rho s', positive=True)
c = sp.sqrt(T_ / rho)
X = sp.Function('X')
u = X(t - s / c)
force = sp.simplify((T_ * u.diff(s)).subs(s, 0))
OUT['G05b_symbolic'] = dict(force=str(force), matches=sp.simplify(force + sp.sqrt(T_ * rho) * X(t).diff(t)) == 0)
# finite-difference check: semi-infinite string driven at s=0 by x(t) = 0.1 sin(3t) * (1-exp(-t^2))
Tn, rn = 2.0, 0.5; cn = np.sqrt(Tn / rn)
ds = 0.002; dt = 0.5 * ds / cn; Ls = 30.0; ns = int(Ls / ds)
U0 = np.zeros(ns); U1 = np.zeros(ns)
xf = lambda tt: 0.1 * np.sin(3 * tt) * (1 - np.exp(-tt * tt))
xd = lambda tt: (xf(tt + 1e-6) - xf(tt - 1e-6)) / 2e-6
tt = 0.0; errs = []; nsteps = int(5.0 / dt)
for n in range(nsteps):
    U2 = np.empty_like(U1)
    U2[1:-1] = 2 * U1[1:-1] - U0[1:-1] + (cn * dt / ds) ** 2 * (U1[2:] - 2 * U1[1:-1] + U1[:-2])
    U2[0] = xf(tt + dt); U2[-1] = 0
    U0, U1 = U1, U2; tt += dt
    if n % 200 == 0 and tt > 1:
        Fnum = Tn * (-3 * U1[0] + 4 * U1[1] - U1[2]) / (2 * ds)
        errs.append(abs(Fnum + np.sqrt(Tn * rn) * xd(tt)) / (np.sqrt(Tn * rn) * 0.3))
OUT['G05b_fd'] = dict(max_rel_err=float(max(errs)), n_samples=len(errs))
print('G05b', OUT['G05b_symbolic'], OUT['G05b_fd'])

# ---------- G05c discrete illustration ----------
n = 200; h = 0.05; m2 = 4.0
D2 = (np.diag(np.ones(n - 1), -1) - 2 * np.eye(n) + np.diag(np.ones(n - 1), 1)) / h ** 2
C = -(D2) + 0 * np.eye(n) - m2 * np.eye(n)     # symmetric hidden block  (time-only "wave" operator)
# retarded inverse: solve causally with zero initial data -> lower-triangular solve of the 2-step recursion
GR = np.zeros((n, n))
for j in range(n):
    yv = np.zeros(n); src = np.zeros(n); src[j] = 1.0
    for i in range(n):  # -(y_{i+1}-2y_i+y_{i-1})/h^2 - m2 y_i = src_i  -> y_{i+1}
        if i + 1 < n:
            yim1 = yv[i - 1] if i >= 1 else 0.0
            yv[i + 1] = 2 * yv[i] - yim1 - h * h * (src[i] + m2 * yv[i])
    GR[:, j] = yv
GA = GR.T
Bm = np.eye(n) * 0.7 + np.diag(np.ones(n - 1), 1) * 0.2    # local coupling (bidiagonal)
Am = np.eye(n) * 1.3
Lred = Am - Bm @ GR @ Bm.T
lhs = Lred - Lred.T; rhs = -Bm @ (GR - GA) @ Bm.T
band = np.abs(lhs)[np.abs(np.subtract.outer(np.arange(n), np.arange(n))) > 10].max()
OUT['G05c'] = dict(identity_err=float(np.abs(lhs - rhs).max()), max_entry_beyond_bandwidth10=float(band),
                   note='illustration only: discretised 0+1-D hidden oscillator gives a nonlocal antisymmetric part')
print('G05c', OUT['G05c'])
json.dump(OUT, open(sys.argv[1], 'w'), indent=1, default=str)
