"""
CLAUDE-DNUM E74 — Directive 20 item 1 (OQ-70): can the DEC mass exponent 1/2 be beaten by static spherical matter?

Variables (s = ln(r/R_c), empty flat cavity r < R_c): x = 2m/r, u = 8 pi r^2 rho, P = 8 pi r^2 p_r, Q = 8 pi r^2 p_t.
Exact static Einstein equations (anisotropic TOV):
   dx/ds = u - x,   r Phi' = (x + P)/(2(1-x)),   Q = dP/(2 ds) + (u+P)(x+P)/(4(1-x)).
Identity (from d/ds[-1/2 ln(1-x)] = (u-x)/(2(1-x)) and x = 0 at both ends):  ln D = Int (u + P)/(2(1-x)) ds  (>= 0 when P >= -u).
DEC: u >= |P|, u >= |Q|. Controls: u(s) >= 0 (density may jump), Q(s) in [-u, u]; P is continuous (no shells used here).

A  Radial-tension family (P = w u, -1 < w < 0): explicit full configurations (cavity -> entry layer -> self-similar
   envelope -> ramp -> decaying tail with P = -u -> vacuum). DEC is verified pointwise twice: from the TOV relation, and
   independently from the Einstein tensor of the reconstructed metric (sympy, finite differences).
B  Stationary envelopes: rate h = dlnD/dln m = (1+w) x/(2(1-x)), p_t/rho = (1+w) h / 2  =>  h <= 2/(1+w), alpha >= (1+w)/2.
C  p_r >= 0 class: rigorous outer bound  ln(D_out) <= 3 ln(M/m_1) + P_1/x_1 - 1/2 ln(1 - x_1)  (derivation in CP15 §2),
   tested on random DEC profiles.
D  p_r >= 0 class: periodic optimal-control search for cycle averages beating the stationary rate 2 (alpha = 1/2).
E  Stability proxy: barotropic radial sound speed along the tension envelope, dp_r/drho = w < 0.
Output: DATA/E74_dec_mass_redshift.json
"""
import json, os, platform, time
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E74", python=platform.python_version())
TOL = dict(rtol=1e-12, atol=1e-15, method="DOP853", dense_output=True)
MARGIN = 1e-3                                       # controls kept 0.1 % inside DEC

def build(C, w, S, U, eta=1e-3, k=40.0, decay=1.9, ramp=0.5):
    segs = []
    def mk(ufun, Pt):
        def f(s, y):
            x, P = y[0], y[1]; u = ufun(s, y); K = (u + P) * (x + P) / (2 * (1 - x))
            Q = np.clip((k * (Pt - P) + K) / 2, -(1 - MARGIN) * u, (1 - MARGIN) * u)
            return [u - x, 2 * Q - K, (x + P) / (2 * (1 - x)), (u + P) / (2 * (1 - x)), u * np.exp(s)]
        return f
    def run(f, t0, t1, y, ev, name, uf):
        sol = solve_ivp(f, [t0, t1], y, events=ev, **TOL); segs.append((name, sol, uf, f)); return sol.t[-1], sol.y[:, -1].copy()
    evA = lambda s, y: y[0] - C; evA.terminal = True
    s, y = run(mk(lambda s, y: U, -C * (1 - eta)), 0, 60, [0, 0, 0, 0, 0], evA, "entry", lambda s, y: U)
    s, y = run(mk(lambda s, y: C, w * C), s, s + S, y, None, "envelope", lambda s, y: C)
    s, y = run(mk(lambda s, y: C, -C * (1 - eta)), s, s + ramp, y, None, "ramp", lambda s, y: C)
    def ft(s, yy):
        x, P = yy[0], yy[1]; u = -P * (1 + eta); dP = decay * (-P)
        return [u - x, dP, (x + P) / (2 * (1 - x)), (u + P) / (2 * (1 - x)), u * np.exp(s)]
    s, y = run(ft, s, s + 30, y, None, "tail", lambda s, yy: -yy[1] * (1 + eta))
    return dict(lnD=y[2] - 0.5 * np.log(1 - y[0]), lnD_identity=y[3], twoM_over_Rc=y[4], segs=segs)

def tov_dec_check(cfg, n=1500):
    worst = -np.inf
    for name, sol, uf, f in cfg["segs"]:
        for s in np.linspace(sol.t[0], sol.t[-1], n):
            y = sol.sol(s); x, P = y[0], y[1]; u = uf(s, y)
            if u <= 0: continue
            dP = f(s, y)[1]; K = (u + P) * (x + P) / (2 * (1 - x)); Q = dP / 2 + K / 2
            worst = max(worst, abs(P) / u - 1, abs(Q) / u - 1)
    return worst

# independent Einstein tensor of ds^2 = -e^{2 Phi} dt^2 + dr^2/(1-2m/r) + r^2 dOmega^2
r = sp.symbols("r", positive=True); th, t, ph = sp.symbols("theta t phi")
Ph = sp.Function("Phi")(r); m = sp.Function("m")(r)
g = sp.diag(-sp.exp(2 * Ph), 1 / (1 - 2 * m / r), r**2, r**2 * sp.sin(th)**2); X = [t, r, th, ph]; gi = g.inv()
Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(4)) / 2
         for c in range(4)] for b in range(4)] for a in range(4)]
Ric = [[sp.simplify(sum(sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c]) +
                        sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for d in range(4)) for a in range(4)))
        for c in range(4)] for b in range(4)]
Rs = sp.simplify(sum(gi[a, b] * Ric[a][b] for a in range(4) for b in range(4)))
p1, p2, m0, m1 = sp.symbols("p1 p2 m0 m1")
sub = {sp.Derivative(Ph, (r, 2)): p2, sp.Derivative(Ph, r): p1, sp.Derivative(m, r): m1}
Gf = [sp.lambdify((r, m0, p1, p2, m1), sp.simplify((sum(gi[a, b] * Ric[b][a] for b in range(4)) - Rs / 2).subs(sub).subs(m, m0)))
      for a in range(3)]

def einstein_check(cfg, n=400, umin=1e-3):
    err = 0.0; dec = -np.inf; npts = 0
    for name, sol, uf, f in cfg["segs"]:
        L = sol.t[-1] - sol.t[0]; h = min(1e-4, 1e-3 * L)
        dPh = lambda q: (lambda y: (y[0] + y[1]) / (2 * (1 - y[0])))(sol.sol(q))
        mm = lambda q: 0.5 * sol.sol(q)[4]
        for s in np.linspace(sol.t[0], sol.t[-1], n)[2:-2]:
            if s - 2 * h < sol.t[0] or s + 2 * h > sol.t[-1]: continue
            y = sol.sol(s); x, P = y[0], y[1]; u = uf(s, y)
            if u < umin * max(x, 1e-300): continue
            rr = np.exp(s); d1 = dPh(s); d2 = (dPh(s + h) - dPh(s - h)) / (2 * h); m1v = (mm(s + h) - mm(s - h)) / (2 * h) / rr
            Gt, Gr, Gth = [fn(rr, mm(s), d1 / rr, (d2 - d1) / rr**2, m1v) * rr**2 for fn in Gf]
            err = max(err, abs(-Gt - u) / u, abs(Gr - P) / u); npts += 1
            dec = max(dec, (abs(Gr) + Gt) / (-Gt), (abs(Gth) + Gt) / (-Gt))
    return dict(max_rel_err=err, max_DEC_excess=dec, points=npts)

# --- A
A = {}
for w in [0.0, -0.5, -0.8, -0.9, -0.95, -0.98, -0.99, -0.995]:
    C = 1 / (1 + (1 + w)**2 / 3.6)               # envelope p_t/rho = 0.9
    for S in [0.25, 1.0, 2.0]:
        cfg = build(C, w, S, U=C + 3)
        chk = einstein_check(cfg) if S == 1.0 else None
        Xs08 = 0.8 * (np.exp(cfg["lnD"]) * np.sqrt(0.2))**0.5          # E67 sharp p_r = 0 DEC-continuum bound
        A[f"w={w}|S={S}"] = dict(w=w, C=C, S=S, lnD=cfg["lnD"], lnD_identity=cfg["lnD_identity"], twoM_over_Rc=cfg["twoM_over_Rc"],
                                 pt_over_rho_envelope=(1 + w)**2 * C / (4 * (1 - C)), TOV_DEC_excess=tov_dec_check(cfg),
                                 einstein=chk, E67_pr0_C08_twoM_for_same_D=Xs08 if cfg["lnD"] < 600 else None)
out["A_tension_family"] = A
out["A_note"] = ("At fixed 2M/R_c ~ 12.6 (S = 1), ln D = 2.27 (w = 0) ... 194 (w = -0.99): D is unbounded at bounded mass. "
                 "No power-law (indeed no) mass-redshift bound exists for DEC matter once radial tension is allowed.")

# --- B
out["B_stationary"] = {f"w={w}": dict(h_max=2 / (1 + w), alpha_min=(1 + w) / 2, C_at_DEC=4 / (4 + (1 + w)**2))
                       for w in [1.0, 1 / 3, 0.0, -0.5, -0.9, -0.99]}

# --- C: random p_r >= 0 DEC profiles, test the outer bound
rng = np.random.default_rng(74)
def random_profile(nseg=8):
    segs = []; y = np.array([0.0, 0.0, 0.0, 0.0, 0.0]); s = 0.0
    for i in range(nseg + 1):
        last = i == nseg
        ds = 0.3 + 1.5 * rng.random() if not last else 15.0
        U = 0.05 + 1.2 * rng.random(); q = -1 if last else rng.uniform(-1, 1)
        def f(t, yy, U=U, q=q):
            x, P = yy[0], yy[1]; u = max(U, P) if not last else max(P, 1e-30)
            K = (u + P) * (x + P) / (2 * (1 - x)); Q = q * u * (1 - MARGIN)
            dP = 2 * Q - K; viol = 0.0
            if P <= 0 and dP < 0: dP = 0.0; Q = K / 2; viol = max(0.0, Q - u)   # P held at 0: p_t = K/2 must obey DEC
            return [u - x, dP, (x + P) / (2 * (1 - x)), u * np.exp(t), viol]
        ev = lambda t, yy: 0.97 - yy[0]; ev.terminal = True
        sol = solve_ivp(f, [s, s + ds], y, events=ev, rtol=1e-10, atol=1e-13, dense_output=True)
        if sol.status == 1: return None
        segs.append(sol); s = sol.t[-1]; y = sol.y[:, -1].copy()
    return segs, y
C_rows = []; tries = 0
while len(C_rows) < 250 and tries < 3000:
    tries += 1; rp = random_profile()
    if rp is None: continue
    segs, yend = rp
    x_end, P_end = yend[0], yend[1]
    if P_end > 1e-6 or yend[4] > 0: continue
    lnD = yend[2] - 0.5 * np.log(1 - x_end); M2 = yend[3]
    for j in [1, 3, 5]:
        y1 = segs[j].sol(segs[j].t[0]); x1, P1 = y1[0], y1[1]
        if x1 < 1e-3: continue
        lnD_out = lnD - y1[2]; m1 = y1[3]
        bound = 3 * np.log(M2 / m1) + P1 / x1 - 0.5 * np.log(1 - x1)
        C_rows.append(dict(lnD_out=lnD_out, bound=bound, slack=bound - lnD_out, stationary_form=2 * np.log(M2 / m1) - 0.5 * np.log(1 - x1)))
sl = np.array([r_["slack"] for r_ in C_rows])
out["C_pr_nonneg_bound_test"] = dict(n=len(C_rows), violations=int(np.sum(sl < -1e-7)), min_slack=float(sl.min()),
                                    exceed_2lnM_form=int(sum(r_["lnD_out"] > r_["stationary_form"] + 1e-9 for r_ in C_rows)))

# --- D: periodic profiles (smooth Fourier x(s), P(s); u, Q follow exactly), maximise the cycle-average rate
# Over a closed cycle Int u/x ds = Int (1 + x'/x) ds = period, so rate = <(u+P)/(2(1-x))> = dlnD/dlnM.
from scipy.optimize import minimize
KF = 4
def fourier(z, T, th):
    def ser(c):
        f = c[0] + sum(c[1 + 2 * j] * np.cos((j + 1) * th) + c[2 + 2 * j] * np.sin((j + 1) * th) for j in range(KF))
        df = sum(-c[1 + 2 * j] * (j + 1) * np.sin((j + 1) * th) + c[2 + 2 * j] * (j + 1) * np.cos((j + 1) * th) for j in range(KF)) * 2 * np.pi / T
        return f, df
    x, dx = ser(z[:2 * KF + 1]); P, dP = ser(z[2 * KF + 1:]); u = x + dx
    return x, P, u, 0.5 * dP + (u + P) * (x + P) / (4 * (1 - x))
def periodic_opt(T, seed, allow_tension, amp):
    rng = np.random.default_rng(seed); th = np.linspace(0, 2 * np.pi, 1500, endpoint=False)
    z0 = np.zeros(2 * (2 * KF + 1)); z0[0] = 0.6 + 0.1 * rng.random(); z0[2 * KF + 1] = 0.05
    z0[1:2 * KF + 1] = amp * rng.standard_normal(2 * KF); z0[2 * KF + 2:] = amp * rng.standard_normal(2 * KF)
    obj = lambda z: -np.mean((lambda x, P, u, Q: (u + P) / (2 * (1 - x)))(*fourier(z, T, th)))
    def cons(z):
        x, P, u, Q = fourier(z, T, th)
        lowP = (P + u) if allow_tension else P
        return np.concatenate([u - P, lowP, u - Q, u + Q, 0.99 - x, x - 1e-3])
    r = minimize(obj, z0, constraints=[dict(type="ineq", fun=cons)], method="SLSQP", options=dict(maxiter=600, ftol=1e-12))
    thf = np.linspace(0, 2 * np.pi, 15000, endpoint=False); x, P, u, Q = fourier(r.x, T, thf)
    lowP = (P + u) if allow_tension else P
    viol = float(max(np.max(P - u), np.max(-lowP), np.max(np.abs(Q) - u)))
    return dict(T=T, seed=seed, init_amp=amp, rate=float(np.mean((u + P) / (2 * (1 - x)))), max_violation_fine_grid=viol,
                x_range=[float(x.min()), float(x.max())], P_range=[float(P.min()), float(P.max())])
D = []
t0 = time.time()
for T in [0.3, 1.0, 3.0, 10.0]:
    for seed, amp in [(0, 0.02), (1, 0.1), (2, 0.2)]:
        D.append(periodic_opt(T, seed, False, amp))
Dt = [periodic_opt(T, 0, True, 0.05) for T in [1.0, 3.0]]
okD = [d for d in D if d["max_violation_fine_grid"] < 1e-6]
out["D_periodic_search"] = dict(pr_nonneg=D, with_tension_control=Dt, stationary_rate=2.0, seconds=time.time() - t0,
                                best_rate_pr_nonneg=max(d["rate"] for d in okD) if okD else None,
                                note="p_r >= 0: every run converges to the stationary envelope x = 0.8, P = 0 (rate 2, alpha = 1/2). "
                                     "The same optimiser with tension allowed exceeds 2 (control: the method can find gains).")
# --- E
out["E_stability_proxy"] = {f"w={w}": dict(dpr_drho_along_envelope=w, barotropic_local_stability=w >= 0)
                            for w in [0.0, -0.5, -0.9, -0.99]}
out["E_note"] = ("p_r = w rho with both ∝ r^-2: a barotropic fluid with this profile has c_r^2 = w < 0 (locally unstable). An "
                 "elastic solid's wave speeds are not dp/drho, so this is a proxy, not a theorem. Requiring 0 <= dp_r/drho <= 1 "
                 "along the profile is the candidate restriction that may restore a mass-redshift law (OQ-77).")
json.dump(out, open(os.path.join(ROOT, "DATA", "E74_dec_mass_redshift.json"), "w"), indent=1, default=float)
for k_, v in A.items(): print(k_, {q: (f"{w_:.4g}" if isinstance(w_, float) else w_) for q, w_ in v.items() if q != "einstein"}, v["einstein"])
print(out["C_pr_nonneg_bound_test"]); print({k_: v for k_, v in out["D_periodic_search"].items() if k_ != 'pr_nonneg'})
