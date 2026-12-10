"""
CLAUDE-DNUM E112e (supplement) — exact optimum of the single-layer constant-compactness family when every DEC constraint is
saturated (the E112ef optimiser drives lam -> 1, z0 -> top of the inner-shell DEC window, outer shell to the smallest
admissible q_+). The DEC is a non-strict inequality, so the saturated configuration is admissible and the value is attained.
Reduced problem: kappa(x, S); stationary point found by Nelder-Mead then mpmath.findroot on the gradient (40 digits).
Output: DATA/E112e_saturated_limit.json
"""
import json, os
import mpmath as mp
mp.mp.dps=40
def kap(x,S,lam=1):
    q=mp.sqrt(1-x); d=1-q; A=(1+q**2)/(2*q)-1
    z0=min(2*q*(2*d-A), x)
    b=mp.sqrt(4*lam*x*(1-x)); C=(x+z0-b)/(x+z0+b); E=mp.exp(-b*S/(1-x))
    zS=b*(1+C*E)/(1-C*E)-x; I=b*S/(2*(1-x))+mp.log((1-C*E)/(1-C))
    B=(1+q**2+zS)/(2*q)
    # smallest qp in (0,q] with |(1+qp^2)/(2qp)-B| <= 2(q-qp): roots of (1+qp^2)/(2qp)-B = 2(q-qp)  (P=sigma side)
    roots=[r for sgn in (1,-1) for r in mp.polyroots([1+4*sgn, -(2*B+4*sgn*q), 1]) if abs(mp.im(r))<1e-30 and 0<mp.re(r)<=q]
    if not roots: return mp.mpf(10),0,0,0
    qp=min(mp.re(r) for r in roots)
    Mp=(1-q)+x*(mp.exp(S)-1)/(2*q)+mp.exp(S)*(q-qp)
    return Mp/(I-mp.log(qp)), z0, zS, qp
from scipy.optimize import minimize
f=lambda p: float(kap(mp.mpf(p[0]),mp.mpf(p[1]))[0])
r=minimize(f,[0.89,0.09],method='Nelder-Mead',options=dict(xatol=1e-12,fatol=1e-16))
x0,S0=mp.mpf(r.x[0]),mp.mpf(r.x[1])
g=lambda x,S: [mp.diff(lambda a: kap(a,S)[0],x), mp.diff(lambda c: kap(x,c)[0],S)]
sol=mp.findroot(g,(x0,S0))
k,z0,zS,qp=kap(*sol)
H = mp.matrix(2, 2)
for i in range(2):
    for j in range(2):
        H[i, j] = mp.diff(lambda a, c: kap(a, c)[0], tuple(sol), tuple(int(k == i) + int(k == j) for k in range(2)))
ev = mp.eig(H)[0]
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E112e-saturated", x_star=str(sol[0]), S_star=str(sol[1]), kappa_star=str(k), z0=str(z0), zS=str(zS),
           x_plus=str(1 - qp**2), lam=1, hessian_eigenvalues=[str(mp.re(e)) for e in ev], gradient_at_star=[str(v) for v in g(*sol)],
           E104_best=0.49420156882148963, gap_to_E104=str(k - mp.mpf("0.49420156882148963")),
           PRS08_point=str(kap(mp.mpf("0.889"), mp.mpf("0.087"), mp.mpf("0.99"))[0]) + " (saturated shells, lam=0.99; not the PRS08 x+)")
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(ROOT, "DATA", "E112e_saturated_limit.json"), "w"), indent=1)
