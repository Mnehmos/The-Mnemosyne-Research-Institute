# Check the pair density rho_m(P) of Papers III/IV Eq. (3) by direct lab-frame phase-space integration,
# and the derived constants (C_w, point-ball 64 pi/21, aligned-null coefficient, gamma-pulse thresholds).
import json, mpmath as mp, sympy as sp
mp.mp.dps = 20
out = {}
def rho_formula(P, k, m):
    w, K = P[0], P[1:]
    P2 = w**2 - sum(x*x for x in K)
    b = mp.sqrt(1-4*m**2/P2)
    kP = k[0]*w - sum(k[i+1]*K[i] for i in range(3))
    return mp.pi/(4*(2*mp.pi)**6)*kP**4*b**3*(mp.mpf(1)/3-b**2/5)
def rho_direct(P, k, m):
    w, K = P[0], mp.matrix(P[1:])
    def lam(E, p): return k[0]*E - sum(k[i+1]*p[i] for i in range(3))
    def integrand(th, ph):
        n = mp.matrix([mp.sin(th)*mp.cos(ph), mp.sin(th)*mp.sin(ph), mp.cos(th)])
        f = lambda s: mp.sqrt(m**2+s**2) + mp.sqrt(m**2+sum((K[i]-s*n[i])**2 for i in range(3))) - w
        s = mp.findroot(f, (mp.mpf('1e-12'), w), solver='bisect')
        p = [s*n[i] for i in range(3)]; q = [K[i]-p[i] for i in range(3)]
        Ep = mp.sqrt(m**2+s**2); Eq = mp.sqrt(m**2+sum(x*x for x in q))
        Jac = s/Ep + (s - sum(K[i]*n[i] for i in range(3)))/Eq
        lp, lq = lam(Ep, p), lam(Eq, q)
        g = (lp-lq)**2*lp*lq/(2*(2*mp.pi)**6*Ep*Eq)
        return g*s**2/Jac*mp.sin(th)
    return mp.quad(integrand, [0, mp.pi], [0, 2*mp.pi])
tests = []
for P, k, m in [((mp.mpf(3), mp.mpf('0.4'), mp.mpf('-0.7'), mp.mpf('1.1')), (1, 0, 0, 1), mp.mpf('0.6')),
                ((mp.mpf(5), mp.mpf('1.3'), mp.mpf('0.2'), mp.mpf('-2.0')), (1, mp.mpf('0.6'), 0, mp.mpf('0.8')), mp.mpf(1))]:
    a, b = rho_formula(P, k, m), rho_direct(P, k, m)
    tests.append({'P': [str(x) for x in P], 'm': str(m), 'formula': str(a), 'direct': str(b), 'rel_diff': str(abs(a-b)/a)})
out['rho_tests'] = tests
y = sp.symbols('y'); bb = sp.symbols('b', positive=True)
out['angular_moment'] = str(sp.simplify(sp.integrate(y**2*(1-bb**2*y**2), (y, -1, 1))))
out['massless_rho_over_w4'] = str(sp.Rational(1, 4)*(sp.Rational(1, 3)-sp.Rational(1, 5)))  # times pi/(2pi)^6 -> pi/(30 (2pi)^6)
out['point_ball_integral'] = str(sp.integrate(sp.pi*(1-y**2)*(1-y)**4, (y, -1, 1)))
A, kap = sp.symbols('A kappa', positive=True)
out['fourth_moment'] = str(sp.integrate(A**4*sp.exp(-kap*A**2), (A, 0, sp.oo)))
coef = sp.Rational(2, 15)*2*sp.pi/(4*(2*sp.pi)**6)*16*sp.pi*sp.Rational(3, 8)*sp.sqrt(sp.pi)
out['aligned_null_J1_coefficient(x log/(sqrt det kappa^5/2))'] = str(sp.nsimplify(sp.simplify(coef)))
out['check_1_over_160pi^3.5'] = str(sp.simplify(coef*160*sp.pi**sp.Rational(7, 2)))
x = sp.symbols('x', positive=True)
out['int_x^-1/2/(1+x^2)'] = str(sp.simplify(sp.integrate(x**sp.Rational(-1, 2)/(1+x**2), (x, 0, sp.oo))))
out['half_line_ratio_check'] = 'ratio = 1+erf(sqrt2 b): ' + str(sp.simplify(
    sp.integrate(sp.exp(-2*(x-bb)**2), (x, 0, sp.oo)) / (sp.integrate(sp.exp(-2*(x-bb)**2), (x, -sp.oo, sp.oo))/2)))
s = sp.symbols('s', positive=True); tau = sp.symbols('tau', positive=True); w = sp.symbols('omega', positive=True)
out['gaussian_time_integral'] = str(sp.simplify(sp.integrate(w**(4-s)*sp.exp(-tau**2*w**2), (w, 0, sp.oo), conds='none')))
json.dump(out, open('v2_pairdensity.json', 'w'), indent=1)
for k_, v in out.items(): print(k_, v)
