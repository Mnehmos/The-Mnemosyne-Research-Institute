"""
CLAUDE-DNUM E67 — Directive 19 items 1–2: sharp mass–redshift bound (weak-field domain) and radial-pressure extension.

Setting (G = c = 1): static spherical matter outside a flat core of radius R_c, x = 2m/r, D = clock ratio core/infinity.
Lapse: dPhi/dr = (m + 4 pi r^3 p_r) / (r (r - 2m)).

A  Exact identity for p_r = 0.  With g(x) = x/(2(1-x)), G(x) = -1/2 ln(1-x):  ln D = Int g(x) dm/m  (over matter only;
   the term Int g dx/x is the exact differential dG and vanishes between x = 0 at R_c and x = 0 at infinity).
   Pointwise maximisation of x(m) under x <= C and x <= 2m/R_c (r >= R_c) gives the SHARP piecewise bound
       2M/R_c >= 1 - D^-2                         for D <= (1-C)^-1/2   (thin shell at R_c)
       2M/R_c >= C [D sqrt(1-C)]^(2(1-C)/C)       for D >= (1-C)^-1/2   (shell 2m/R_c = C at R_c + constant-C envelope)
   The E59 formula alone is wrong for D < (1-C)^-1/2 (it gives M > 0 at D = 1). Checked against random profiles.
B  Physical class mapping. For a p_r = 0 CONTINUUM the DEC (p_t <= rho) is exactly x <= 4/5 pointwise. A surface layer
   (thin shell) obeys a different limit: x <= 0.96 for a flat interior (E52). Optimal DEC configuration: shell to 0.96 at R_c,
   vacuum gap to x = 0.8, envelope at 0.8. Later shells are less mass-efficient than the envelope (E52 map), so only the
   first layer helps. Same for the causal-stable class (first shell 0.8437, envelope 2/3).
C  Finite density rho <= rho_max: sharp bound from r(m) = (R_c^3 + 3m/(4 pi rho_max))^(1/3), x(m) = min(C, 2m/r(m)).
D  Radial pressure 0 <= p_r <= w rho. Identity  Int m'/(r-2m) dr = Int m/(r(r-2m)) dr  (difference is -1/2 d ln(1-2m/r)),
   hence ln D <= (1+w) Int m/(r(r-2m)) dr  (synthesis proposal — confirmed) and the high-D bound with D -> D^(1/(1+w)),
   exponent alpha = 2(1-C)/(C(1+w)). Realised by the self-similar envelope x = C, p_r = w rho, p_t = (1+w)^2 C rho/(4(1-C)).
   DEC on p_t then requires C <= 4/(4+(1+w)^2), giving alpha_DEC = (1+w)/2 (w = 0 best within this family).
   Isotropic p_t = p_r = w rho gives C = 4w/(1+6w+w^2), alpha = (1+w)/(2w) (E59-D reproduced).
E  DEC optimisation with radial pressure (non-self-similar profiles, SLSQP): does p_r > 0 beat the p_r = 0 DEC bound?
Output: DATA/E67_mass_redshift_generalised.json
"""
import json, os, platform
import numpy as np
from scipy.integrate import quad, cumulative_trapezoid
from scipy.optimize import minimize

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G_, c_, Msun = 6.67430e-11, 2.99792458e8, 1.98892e30
out = dict(experiment="E67", python=platform.python_version())
rng = np.random.default_rng(67)
g = lambda x: x / (2 * (1 - x))
Gf = lambda x: -0.5 * np.log(1 - x)

def X_min_sharp(D, C):
    """sharp minimum of 2M/R_c for clock ratio D (p_r = 0, x <= C)."""
    D = np.asarray(D, float); Dst = (1 - C) ** -0.5
    return np.where(D <= Dst, 1 - D ** -2.0, C * (D * np.sqrt(1 - C)) ** (2 * (1 - C) / C))
def X_min_E59(D, C): return C * (D * np.sqrt(1 - C)) ** (2 * (1 - C) / C)
def lnD_max(X, C):
    """inverse: max ln D for given 2M/R_c = X."""
    return np.where(X <= C, Gf(np.minimum(X, C)), Gf(C) + g(C) * np.log(np.maximum(X, C) / C))

# ---------------- A: weak-field domain and sharpness
A = {}
for C in [0.8, 2 / 3, 1 / 3]:
    Dst = (1 - C) ** -0.5; rows = []
    for D in [1.0, 1.05, 1.1, 1.2, Dst, 2, 5, 10, 100]:
        rows.append(dict(D=D, X_sharp=float(X_min_sharp(D, C)), X_E59=float(X_min_E59(D, C)),
                         E59_overstates=bool(X_min_E59(D, C) > X_min_sharp(D, C) * (1 + 1e-12))))
    A[f"C={C:.4f}"] = dict(D_switch=Dst, rows=rows)
out["A_weak_field"] = A
out["A_counterexample"] = ("Vacuum (M = 0) has D = 1, but E59's formula requires 2M/R_c >= C(1-C)^((1-C)/C) > 0. A thin shell at R_c "
                           "with 2M/R_c = X <= C gives D = (1-X)^-1/2 exactly — below E59's mass for every D < (1-C)^-1/2.")

def lnD_profile(mfun, rmax_factor=1e4, pr=None, Rc=1.0, Mtot=None):
    """direct lapse integral for a smooth profile m(r) on [Rc, Rout] plus vacuum exterior."""
    f = lambda r: (mfun(r) + (4 * np.pi * r**3 * pr(r) if pr else 0.0)) / (r * (r - 2 * mfun(r)))
    return f
# random-profile tests of the sharp bound (p_r = 0)
viol = 0; worst = -np.inf; ntest = 0
for t in range(400):
    C = rng.uniform(0.2, 0.85)
    # piecewise-linear x(s) path with x <= C and m nondecreasing: build m on log-r grid
    s = np.linspace(0, rng.uniform(0.5, 6), 400); r = np.exp(s)
    xs = np.minimum(C, rng.uniform(0, C) + np.cumsum(rng.normal(0, 0.05, s.size)).clip(-C, C))
    xs = np.clip(xs, 0, C); m = np.maximum.accumulate(xs * r / 2); m[0] = min(m[0], C / 2 * 1.0)
    x = 2 * m / r
    if np.any(x > C + 1e-12): x = np.minimum(x, C); m = x * r / 2; m = np.maximum.accumulate(m); x = 2 * m / r
    if np.any(x > C + 1e-9): continue
    # ln D = shell at R_c (m[0]) + continuum integral + exterior vacuum
    lnD = Gf(x[0]) + np.trapezoid(g(x) * np.gradient(np.log(np.maximum(m, 1e-300)), s), s) if m[0] > 0 else None
    if lnD is None: continue
    integrand = m / (r * (r - 2 * m)) * r       # dPhi/ds
    lnD_direct = Gf(x[0]) + np.trapezoid(integrand, s) + Gf(x[-1])   # shell at R_c (vacuum interior) ... see note
    # note: direct form = exterior-of-shell contribution is already in the continuum; use identity-free direct integral:
    lnD_dir = np.trapezoid(integrand, s) + Gf(x[-1])
    X = 2 * m[-1]
    bound = float(lnD_max(X, C)); ntest += 1
    worst = max(worst, lnD_dir - bound)
    if lnD_dir > bound + 1e-3: viol += 1
out["A_random_test"] = dict(n=ntest, violations=viol, max_excess_lnD=float(worst),
                            note="direct lapse integral (trapezoid, 400 nodes) vs sharp bound; excess <= 0 within quadrature error")
# equality: shell + constant-C envelope
eq = {}
for C in [0.8, 2 / 3, 1 / 3]:
    for Rout in [10.0, 1000.0]:
        lnD = Gf(C) + g(C) * np.log(Rout)                     # shell at R_c=1 with x=C, envelope to Rout, vacuum outside
        X = C * Rout
        eq[f"C={C:.4f}|Rout={Rout:g}"] = dict(lnD=lnD, bound=float(lnD_max(X, C)))
out["A_equality"] = eq

# ---------------- B: physical class mapping with a surface layer
def lnD_layer(X, xs, C):
    """first shell at R_c to xs (>= C), vacuum gap, envelope at C (p_r = 0)."""
    if X <= xs: return Gf(X)
    return Gf(xs) + g(C) * np.log(X / xs)
B = {}
for name, xs, C in [("DEC", 0.96, 0.8), ("causal_stable", 0.8437418920093757, 0.6673501106255498)]:
    rows = {}
    for D in [10, 100, 1000]:
        X_env = float(X_min_sharp(D, C))
        # invert layered: ln D = Gf(xs) + g ln(X/xs)
        X_lay = xs * np.exp((np.log(D) - Gf(xs)) / g(C)) if np.log(D) > Gf(xs) else 1 - D ** -2.0
        rows[f"D={D}"] = dict(X_envelope_only=X_env, X_with_surface_layer=float(X_lay), mass_ratio=float(X_lay / X_env),
                              M_Msun_1m_core_env=X_env / 2 * c_**2 / G_ / Msun, M_Msun_1m_core_layer=X_lay / 2 * c_**2 / G_ / Msun)
    # efficiency of later shells (E52 DEC map): ln j / ln(1/q) vs envelope g(C)
    e52 = json.load(open(os.path.join(ROOT, "DATA", "E52_layered_cavity_stability.json")))["A_per_shell"]
    key = "DEC" if name == "DEC" else "causal_stable"
    eff = {q: float(np.log(e52[q][key]["j"]) / np.log(1 / float(q.split("=")[1]))) for q in e52 if q != "q=0" and e52[q][key]["j"] > 1}
    B[name] = dict(surface_layer_x=xs, continuum_C=C, envelope_g=g(C), rows=rows, later_shell_efficiency=eff,
                   later_shells_worse=bool(max(eff.values()) < g(C)))
out["B_surface_layer"] = B
out["B_note"] = ("For p_r = 0 continua, TOV gives p_t = rho x/(4(1-x)), so DEC <=> x <= 4/5 exactly. A thin surface layer at the core "
                 "boundary may reach x = 0.96 (DEC) or 0.8437 (causal-stable), lowering the minimum mass by a constant factor "
                 "(exponent unchanged). E59's 'DEC' and 'causal' coefficients hold for continua only.")

# ---------------- C: finite density
Cc = {}
for C in [0.8, 2 / 3]:
    for rho_hat in [1.0, 10.0, 100.0, 1e4]:                    # rho_max * R_c^2 (geometric units)
        def lnD_of_M(M):
            ms = np.linspace(1e-12, M, 20001)
            r = (1 + 3 * ms / (4 * np.pi * rho_hat)) ** (1 / 3)
            x = np.minimum(C, 2 * ms / r)
            return np.trapezoid(g(x) / ms, ms)
        rows = {}
        for D in [2.0, 10.0, 100.0]:
            lo, hi = 1e-6, 1e8
            for _ in range(80):
                mid = np.sqrt(lo * hi)
                (lo, hi) = (mid, hi) if lnD_of_M(mid) < np.log(D) else (lo, mid)
            rows[f"D={D:g}"] = dict(X_min=2 * hi, X_min_rho_inf=float(X_min_sharp(D, C)), ratio=2 * hi / float(X_min_sharp(D, C)))
        Cc[f"C={C:.4f}|rho_max_Rc2={rho_hat:g}"] = rows
out["C_finite_density"] = Cc

# ---------------- D: radial pressure
# identity check on random profiles
idres = []
for t in range(50):
    a, b = rng.uniform(0.05, 0.3), rng.uniform(0.5, 3)
    mfun = lambda r: a * (r - 1) ** 2 / (1 + b * (r - 1)) if r > 1 else 0.0
    dm = lambda r: (lambda h: (mfun(r + h) - mfun(r - h)) / (2 * h))(1e-6)
    Rout = rng.uniform(2, 20)
    if 2 * mfun(Rout) / Rout > 0.9: continue
    lhs = quad(lambda r: dm(r) / (r - 2 * mfun(r)), 1, Rout, limit=200)[0]
    rhs = quad(lambda r: mfun(r) / (r * (r - 2 * mfun(r))), 1, Rout, limit=200)[0] + Gf(2 * mfun(Rout) / Rout)
    idres.append(abs(lhs - rhs))
out["D_identity_max_abs_err"] = float(max(idres))
# random tests of ln D <= (1+w) * lnD_max(X, C) (smooth profiles, p_r <= w rho)
viol = 0; worst = -np.inf; n = 0
for t in range(300):
    C = rng.uniform(0.2, 0.8); w = rng.uniform(0, 1)
    s = np.linspace(0, rng.uniform(1, 5), 3000); r = np.exp(s)
    rt = np.abs(rng.normal(0, 1, 8)); knots = np.linspace(s[0], s[-1], 8)
    rho_t = np.interp(s, knots, rt) * C                         # rho_tilde = 8 pi r^2 rho
    x = np.zeros_like(s)
    for i in range(1, s.size):                                   # dx/ds = rho_t - x, capped at C
        x[i] = min(C, x[i - 1] + (rho_t[i - 1] - x[i - 1]) * (s[i] - s[i - 1]))
        x[i] = max(x[i], x[i - 1] * np.exp(-(s[i] - s[i - 1])))  # m nondecreasing
    m = x * r / 2; rhot = np.gradient(2 * m, r) * 1.0 * 1.0     # 2 m' = rho_tilde
    u = rng.uniform(0, 1, 8); prt = w * np.interp(s, knots, u) * rhot   # P_tilde = 8 pi r^2 p_r <= w rho_tilde
    rPhi = (x + prt) / (2 * (1 - x))
    lnD = np.trapezoid(rPhi, s) + Gf(x[-1])
    bound = (1 + w) * float(lnD_max(2 * m[-1], C)); n += 1
    worst = max(worst, lnD - bound)
    if lnD > bound + 1e-3: viol += 1
out["D_random_test"] = dict(n=n, violations=viol, max_excess=float(worst))
# self-similar family
SS = {}
for w in [0.0, 1 / 3, 0.5, 1.0]:
    C_dec = 4 / (4 + (1 + w) ** 2)
    alpha_C = lambda C: 2 * (1 - C) / (C * (1 + w))
    # verify TOV numerically for the envelope at C = 0.5
    C = 0.5; r = np.linspace(2, 3, 2001); rho = C / (8 * np.pi * r**2); pr = w * rho
    Phi_p = (C * r / 2 + 4 * np.pi * r**3 * pr) / (r * r * (1 - C))
    pt_formula = (1 + w) ** 2 * C / (4 * (1 - C)) * rho
    pt_tov = pr + r / 2 * (np.gradient(pr, r) + (rho + pr) * Phi_p)
    Ciso = 4 * w / (1 + 6 * w + w * w) if w > 0 else None
    SS[f"w={w:.3f}"] = dict(C_DEC=C_dec, alpha_DEC=alpha_C(C_dec), alpha_DEC_formula=(1 + w) / 2,
                            alpha_at_C_2_3=alpha_C(2 / 3), alpha_at_C_1_3=alpha_C(1 / 3),
                            tov_check_max_rel_err=float(np.max(np.abs(pt_tov[5:-5] - pt_formula[5:-5]) / pt_formula[5:-5])),
                            isotropic_C=Ciso, isotropic_alpha=((1 + w) / (2 * w) if w > 0 else None))
out["D_self_similar"] = SS

# ---------------- E: DEC optimisation with radial pressure (smooth profiles)
from scipy.interpolate import PchipInterpolator
NK, NF = 10, 600
def prof(params, S):
    sk = np.linspace(0, S, NK); s = np.linspace(0, S, NF); ds = s[1] - s[0]
    rt = np.exp(PchipInterpolator(sk, params[:NK])(s))                  # rho_tilde = 8 pi r^2 rho
    wk = np.concatenate([[0.0], 1 / (1 + np.exp(-params[NK:NK + NK - 2])), [0.0]])
    wr = PchipInterpolator(sk, wk)(s).clip(0, 1)                         # p_r = w rho, zero at both boundaries
    x = np.zeros(NF)
    for i in range(1, NF): x[i] = x[i - 1] * np.exp(-ds) + 0.5 * (rt[i - 1] + rt[i]) * (1 - np.exp(-ds))
    P = wr * rt; xx = np.minimum(x, 0.999)
    rPhi = (xx + P) / (2 * (1 - xx)); pt = 0.5 * np.gradient(P, ds) + 0.5 * (rt + P) * rPhi
    return s, x, rt, P, pt, np.trapezoid(rPhi, s) + Gf(xx[-1])
def optimise(target, allow_pr, starts=6):
    S = np.log(target / 0.4); bestv = -np.inf; bestinfo = None
    nw = NK - 2
    cons = [dict(type="ineq", fun=lambda q: (lambda v: v[2] - v[4])(prof(full(q), S))),
            dict(type="ineq", fun=lambda q: (lambda v: v[2] + v[4])(prof(full(q), S))),
            dict(type="ineq", fun=lambda q: 0.995 - prof(full(q), S)[1]),
            dict(type="eq", fun=lambda q: prof(full(q), S)[1][-1] * np.exp(S) / target - 1)]
    def full(q): return np.concatenate([q[:NK], q[NK:] if allow_pr else np.full(nw, -40.0)])
    for k in range(starts):
        q0 = np.concatenate([np.log(rng.uniform(0.5, 1.0, NK)), rng.uniform(-3, 1, nw)])[: NK + (nw if allow_pr else 0)]
        res = minimize(lambda q: -prof(full(q), S)[5], q0, method="SLSQP", constraints=cons,
                       bounds=[(-6, 4)] * NK + ([(-10, 10)] * nw if allow_pr else []), options=dict(maxiter=300, ftol=1e-10))
        v = prof(full(res.x), S)
        ok = np.all(v[4] <= v[2] * (1 + 1e-3)) and np.all(v[4] >= -v[2] * (1 + 1e-3)) and abs(v[1][-1] * np.exp(S) / target - 1) < 1e-3
        if ok and v[5] > bestv:
            bestv = v[5]; bestinfo = dict(x_max=float(v[1].max()), w_max=float((v[3] / v[2]).max()), lnD=float(v[5]))
    return bestv, bestinfo
E = {}
for target in [5.0, 20.0]:
    r0, i0 = optimise(target, False); r1, i1 = optimise(target, True)
    E[f"2M/Rc={target:g}"] = dict(lnD_pr0=r0, lnD_with_pr=r1, info_pr0=i0, info_pr=i1,
                                  bound_pr0_continuum_C08=float(lnD_max(target, 0.8)),
                                  gain_from_p_r=(r1 - r0) if np.isfinite(r0) and np.isfinite(r1) else None)
out["E_DEC_optimisation"] = E
out["E_note"] = ("Smooth PCHIP profiles (10 knots), DEC |p_t| <= rho and x <= 0.995 enforced on 600 grid points, SLSQP, 6 starts; "
                 "continuum only (no surface layers). A first coarse-grid attempt (36 nodes) exploited node-to-node spikes and "
                 "violated DEC on refinement (p_t/rho = -27); discarded. A positive gain means radial pressure raises ln D at "
                 "fixed mass under DEC.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E67_mass_redshift_generalised.json"), "w"), indent=1, default=float)
for k, v in A.items(): print(k, v["D_switch"], [(round(r["D"], 3), round(r["X_sharp"], 4), round(r["X_E59"], 4)) for r in v["rows"][:5]])
print("randA", out["A_random_test"]); print("eq", eq)
for k, v in B.items(): print(k, v["rows"], v["later_shells_worse"], {q: round(e, 3) for q, e in list(v["later_shell_efficiency"].items())[:6]})
for k, v in Cc.items(): print(k, {d: round(r["ratio"], 4) for d, r in v.items()})
print("ident", out["D_identity_max_abs_err"], "randD", out["D_random_test"])
for k, v in SS.items(): print(k, v)
for k, v in E.items(): print(k, v)
