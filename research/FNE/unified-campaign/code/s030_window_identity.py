"""S030: numerical falsification test of Paper II (2.5) Theorem 1 windowed representation.
Claim: for packet modes eta = e^{-iP.Y}, the coefficient of eta_P^dag eta_P' in
  int w(X) S(X,xi) :O^dag O: dX d^4xi/(2pi)^4,  O = int g(Y-X) e^{i xi.Y} eta(Y) dY
equals the shell multiplier  r_e[L(r)+1/4 sum c_i d_i^2] - 1/2 d_e sum c_i r_i d_i  times F^(d), F = w*w.
Coordinates (e, a, q1, q2); c = (1, 1/4, 1/4) on (a, q1, q2).
Usage: python3 s030_window_identity.py [N] [L]
"""
import sys, numpy as np, sympy as sp
N = int(sys.argv[1]) if len(sys.argv) > 1 else 26
Lb = float(sys.argv[2]) if len(sys.argv) > 2 else 5.5
x = sp.symbols('x0:4', real=True)
m = 0.7
def build(kind):
    if kind == 'gauss_corr':
        A = sp.Matrix([[1.0,0.3,0.1,0.0],[0.3,1.3,0.0,0.2],[0.1,0.0,0.8,0.15],[0.0,0.2,0.15,1.1]])
        Q = (sp.Matrix(x).T*A*sp.Matrix(x))[0]
        return sp.exp(-Q/4)
    if kind == 'quartic':
        A = sp.Matrix([[1.0,0.3,0.1,0.0],[0.3,1.3,0.0,0.2],[0.1,0.0,0.8,0.15],[0.0,0.2,0.15,1.1]])
        Q = (sp.Matrix(x).T*A*sp.Matrix(x))[0]
        return sp.exp(-Q/4 - 0.05*sum(xi**4 for xi in x) + 0.08*x[0]*x[1]*x[2] - 0.05*x[1]**3 + 0.1*x[0]*x[3]**2)
    raise ValueError
kind = sys.argv[3] if len(sys.argv) > 3 else 'quartic'
g = build(kind)
grid1 = np.linspace(-Lb, Lb, N); h = grid1[1]-grid1[0]
X = np.meshgrid(grid1, grid1, grid1, grid1, indexing='ij')
f = lambda expr: np.broadcast_to(sp.lambdify(x, expr, 'numpy')(*X), X[0].shape).astype(float)
G = f(g); norm = (G**2).sum()*h**4
g = g/sp.sqrt(norm); G = G/np.sqrt(norm)
w = g**2; W = G**2
dg = {}
def D(*idx):
    k = tuple(sorted(idx))
    if k not in dg: dg[k] = f(sp.diff(g, *[x[i] for i in k])) if k else G
    return dg[k]
# X-dependent coefficient fields
wd = lambda i: f(sp.diff(w, x[i]))
wdd = lambda i, j: f(sp.diff(w, x[i], x[j]))
Wsafe = np.where(W > 1e-300, W, 1e-300)
Dm = lambda i, j: -wdd(i, j)/Wsafe
Vm = lambda i, j: (D(i)*D(j) - G*D(i, j))/(2*Wsafe)
c = {1: 1.0, 2: 0.25, 3: 0.25}
# S = xi_e [ sum c_i xi_i^2 + m^2/4 + sum c_i (D_ii/4 - V_ii) ] - sum c_i xi_i (D_0i/2 + 2 V_0i)
B0 = sum(c[i]*(Dm(i, i)/4 - Vm(i, i)) for i in c)
import os
CTRL = os.environ.get('CTRL', '')
Vf = 1.0 if CTRL == 'halfV' else 2.0
Bi = {i: -c[i]*(Dm(0, i)/2 + Vf*Vm(0, i)) for i in c}
if CTRL == 'noV': B0 = sum(c[i]*Dm(i, i)/4 for i in c)
def ft(F, d):
    ph = np.exp(1j*(d[0]*X[0]+d[1]*X[1]+d[2]*X[2]+d[3]*X[3]))
    return (F*ph).sum()*h**4
def J(P, Pp, alpha):
    # int conj ghat(P-xi) ghat(P'-xi) xi^alpha dxi/(2pi)^4 = int g e^{i d y} [(P - i d)^alpha g] dy
    # (P - i d)^alpha g expanded: alpha is a list of coordinate indices
    terms = {(): 1.0+0j}
    for k in alpha:
        new = {}
        for key, cf in terms.items():
            new[key] = new.get(key, 0) + cf*P[k]
            kk = tuple(sorted(key+(k,)))
            new[kk] = new.get(kk, 0) + cf*(-1j)
        terms = new
    op = sum(cf*D(*key) for key, cf in terms.items())
    d = P - Pp
    return ft(G*op, d)
def rhs(P, Pp):
    tot = 0
    for i in c:
        tot += c[i]*J(P, Pp, [0, i, i])*ft(W, np.zeros(4))  # placeholder, replaced below
    return tot
def rhs(P, Pp):
    d = P - Pp
    wh = ft(W, d)
    # xi-only part: xi_e (sum c xi_i^2 + m^2/4) integrated against w e^{idX} (X part = what)
    tot = (sum(c[i]*J(P, Pp, [0, i, i]) for i in c) + m**2/4*J(P, Pp, [0]))*wh
    tot += J(P, Pp, [0])*ft(W*B0, d)
    tot += sum(J(P, Pp, [i])*ft(W*Bi[i], d) for i in c)
    return tot
def lhs(P, Pp):
    d = P - Pp; r = (P+Pp)/2
    L = sum(c[i]*r[i]**2 for i in c) + m**2/4
    mult = r[0]*(L + 0.25*sum(c[i]*d[i]**2 for i in c)) - 0.5*d[0]*sum(c[i]*r[i]*d[i] for i in c)
    return mult*ft(W, d)**2
rng = np.random.default_rng(1)
print(kind, 'N', N, 'L', Lb, 'norm check', (W).sum()*h**4)
for trial in range(6):
    P = rng.normal(0, 0.8, 4); Pp = rng.normal(0, 0.8, 4)
    a, b = rhs(P, Pp), lhs(P, Pp)
    print(f"trial {trial}: windowed {a:.8f}  multiplier*F^ {b:.8f}  rel diff {abs(a-b)/abs(b):.2e}")
