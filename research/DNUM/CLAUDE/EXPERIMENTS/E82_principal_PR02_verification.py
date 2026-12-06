"""
CLAUDE-DNUM E82 — verification of DNUM Principal Research Checkpoint 02 (PR02, received 2026-12-06).

Variables (as E74/E81): s = ln(r/R_c), x = 2m/r, u = 8 pi r^2 rho, P = 8 pi r^2 p_r, Q = 8 pi r^2 p_t; R_c = 1.
  dx/ds = u - x ;  r Phi' = (x+P)/(2(1-x)) ;  Q = P'/2 + (u+P)(x+P)/(4(1-x)) ;  DEC: u >= |P|, |Q|.

A  Exact identity d ln[N/sqrt(1-x)]/dr = 4 pi r (rho+p_r)/(1-x): symbolic (sympy Einstein tensor) and numerical on
   E74 tension configurations, random DEC profiles, collisionless (p_r = 0) shells, positive-pressure and layered
   configurations with vacuum intervals.
B  Thin shells: distributional limit of the identity (Israel junction), DEC compactness of one shell (24/25) and the
   maximum ln D of nested DEC shells.
C  PR02.2 proper-mass bound M_p >= (R_c/2) sqrt(1-C_max) ln D: margins; sharpness. New candidate (CL-127):
       ln D <= 2 sqrt(2) K_p,  K_p = Int dM_p / r      (=> M_p >= R_c ln D /(2 sqrt 2), no C_max)
   motivated by the pointwise steady-state DEC estimate d lnD/ds <= min(2/sqrt(1-x), 2/sqrt(x)) dK_p/ds.
   Random and adversarial (optimised) search for violations.
D  W = Int dm/(1-x) and Wt = Int dm/(r(1-x)): W >= R_c Wt, ln D <= 2 Wt; ordering W >= M_p >= M; scaling with ln D.
E  Causal access: cavity transit D R_c/c; envelope transit; node depth; throughput scaling.
F  Corrections: fuel labels (0.304 vs 0.321); signal-time factor-10 discrepancy.
Output: DATA/E82_principal_PR02_verification.json
"""
import json, os, platform, warnings
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, quad
from scipy.optimize import minimize_scalar, minimize, brentq
warnings.filterwarnings("ignore")
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E82", python=platform.python_version())
c, G, yr, Msun, MJ = 2.99792458e8, 6.67430e-11, 3.15576e7, 1.98892e30, 1.89813e27
TOL = dict(rtol=1e-11, atol=1e-14, method="DOP853")

# ---------------------------------------------------------------- A: symbolic
r = sp.symbols("r", positive=True); t, th, ph = sp.symbols("t theta phi")
N = sp.Function("N")(r); m = sp.Function("m")(r)
g = sp.diag(-N**2, 1 / (1 - 2 * m / r), r**2, r**2 * sp.sin(th)**2); X = [t, r, th, ph]; gi = g.inv()
Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], X[cc]) + sp.diff(g[d, cc], X[b]) - sp.diff(g[b, cc], X[d])) for d in range(4)) / 2
         for cc in range(4)] for b in range(4)] for a in range(4)]
def Ric(b, cc):
    return sp.simplify(sum(sp.diff(Gam[a][b][cc], X[a]) - sp.diff(Gam[a][b][a], X[cc])
                           + sum(Gam[a][a][d] * Gam[d][b][cc] - Gam[a][cc][d] * Gam[d][b][a] for d in range(4)) for a in range(4)))
Rmat = sp.Matrix(4, 4, lambda i, j: Ric(i, j)); Rs = sp.simplify(sum(gi[i, j] * Rmat[i, j] for i in range(4) for j in range(4)))
Gt = sp.simplify((gi * (Rmat - Rs * g / 2))[0, 0]); Gr = sp.simplify((gi * (Rmat - Rs * g / 2))[1, 1])
rho = sp.simplify(-Gt / (8 * sp.pi)); pr = sp.simplify(Gr / (8 * sp.pi))
lhs = sp.diff(sp.log(N / sp.sqrt(1 - 2 * m / r)), r); rhs = 4 * sp.pi * r * (rho + pr) / (1 - 2 * m / r)
out["A_symbolic"] = dict(rho_is_mprime=str(sp.simplify(rho - sp.diff(m, r) / (4 * sp.pi * r**2))),
                         identity_residual=str(sp.simplify(lhs - rhs)))

# ---------------------------------------------------------------- profile machinery
# state y = [x, P, lnN_rel, 2m, 2Mp, 2W, 2Wt(=Int u/(1-x) ds), Kp(=Int u/(2 sqrt(1-x)) ds), I_id(identity integrand), Tenv, Vp, maxDECviol]
NY = 12
def rhs_state(s, y, u, Q):
    x, P = y[0], y[1]; K = (u + P) * (x + P) / (2 * (1 - x)); dP = 2 * Q - K; rr = np.exp(s); a = 1 / np.sqrt(1 - x)
    return [u - x, dP, (x + P) / (2 * (1 - x)), rr * u, rr * u * a, rr * u / (1 - x), u / (1 - x), u * a / 2,
            (u + P) / (2 * (1 - x)), rr * a * np.exp(-y[2]), rr**3 * a, 0.0]
def finish(y, xmax, s_end, extra=None):
    x_end = y[0]
    lnD = y[2] - 0.5 * np.log(1 - x_end)          # exterior Schwarzschild lapse: N_inf/N_surf = 1/sqrt(1-x_surf)
    lnD_id = y[8] + 0.5 * np.log(1 - x_end) * 0   # identity integral (vacuum exterior contributes 0)
    d = dict(lnD=lnD, lnD_identity=lnD_id, identity_rel_err=abs(lnD_id - lnD) / max(lnD, 1e-30),
             M=y[3] / 2, Mp=y[4] / 2, W=y[5] / 2, Wt=y[6] / 2, Kp=y[7], xmax=xmax, s_out=s_end,
             Tenv_over_D=y[9] - np.exp(-lnD) * (np.exp(s_end) - 1.0), Vp=4 * np.pi * y[10] / 1.0)
    # Tenv_over_D: (coordinate light time R_c -> outer edge of matter) minus flat light time, in units of D R_c / c
    # identity check is exact only if N/sqrt(1-x) at surface equals the vacuum value; record both
    d["PR02_Mp_bound"] = 0.5 * np.sqrt(1 - xmax) * lnD
    d["Mp_over_PR02_bound"] = d["Mp"] / d["PR02_Mp_bound"] if lnD > 0 else None
    d["W_over_bound"] = d["W"] / (0.5 * lnD) if lnD > 0 else None
    d["two_Wt_over_lnD"] = 2 * d["Wt"] / lnD if lnD > 0 else None
    d["CL127_ratio"] = lnD / (2 * np.sqrt(2) * d["Kp"]) if d["Kp"] > 0 else None   # <= 1 conjectured
    d["Mp_over_RclnD"] = d["Mp"] / lnD if lnD > 0 else None
    if extra: d.update(extra)
    return d

def run_controls(segs, tail=True, tail_decay=1.9):
    """segs: list of (ds, ufun(s,y), Qfun(s,y,u)); then optional tail returning P -> 0 with u = |P|(1+eta).
       DEC violations are clipped at the source (Q is clipped to [-u, u])."""
    y = np.zeros(NY); s = 0.0; xmax = 0.0
    for ds, uf, qf in segs:
        def f(ss, yy, uf=uf, qf=qf):
            u = uf(ss, yy); Q = np.clip(qf(ss, yy, u), -u, u); return rhs_state(ss, yy, u, Q)
        ev = lambda ss, yy: 0.999999 - yy[0]; ev.terminal = True
        sol = solve_ivp(f, [s, s + ds], y, events=ev, dense_output=True, **TOL)
        if sol.status == 1: return None
        xmax = max(xmax, sol.sol(np.linspace(s, sol.t[-1], 300))[0].max()); y = sol.y[:, -1]; s = sol.t[-1]
    if tail and abs(y[1]) > 1e-12:
        eta = 1e-3
        if y[1] < 0:
            def ft(ss, yy):
                x, P = yy[0], yy[1]; u = -P * (1 + eta); K = (u + P) * (x + P) / (2 * (1 - x))
                return rhs_state(ss, yy, u, (tail_decay * (-P) + K) / 2) if abs((tail_decay * (-P) + K) / 2) <= u else rhs_state(ss, yy, u, np.sign(tail_decay * (-P) + K) * u)
        else:
            def ft(ss, yy):
                x, P = yy[0], yy[1]; u = P * (1 + eta); K = (u + P) * (x + P) / (2 * (1 - x)); Q = np.clip((-tail_decay * P + K) / 2, -u, u)
                return rhs_state(ss, yy, u, Q)
        evp = lambda ss, yy: abs(yy[1]) - 1e-13; evp.terminal = True
        sol = solve_ivp(ft, [s, s + 40], y, events=evp, dense_output=True, **TOL)
        xmax = max(xmax, sol.sol(np.linspace(s, sol.t[-1], 300))[0].max()); y = sol.y[:, -1]; s = sol.t[-1]
    return y, xmax, s

# ---------------------------------------------------------------- A/C/D: configuration families
fam = {}
# (i) E74 radial-tension configurations (same controls as E74/E81)
def e74(w, S=1.0):
    C = 1 / (1 + (1 + w)**2 / 3.6); eta, kk, MARG, U = 1e-3, 40.0, 1e-3, C + 3
    def qctl(Pt):
        return lambda s, y, u: np.clip((kk * (Pt - y[1]) + (u + y[1]) * (y[0] + y[1]) / (2 * (1 - y[0]))) / 2, -(1 - MARG) * u, (1 - MARG) * u)
    y = np.zeros(NY)
    f1 = lambda s, yy: rhs_state(s, yy, U, qctl(-C * (1 - eta))(s, yy, U))
    ev = lambda s, yy: yy[0] - C; ev.terminal = True
    s1 = solve_ivp(f1, [0, 60], y, events=ev, **TOL)
    segs = [(S, lambda s, y: C, qctl(w * C)), (0.5, lambda s, y: C, qctl(-C * (1 - eta)))]
    # continue from s1 end
    yy = s1.y[:, -1]; s = s1.t[-1]; xmax = C
    for ds, uf, qf in segs:
        sol = solve_ivp(lambda ss, z: rhs_state(ss, z, uf(ss, z), qf(ss, z, uf(ss, z))), [s, s + ds], yy, **TOL); yy = sol.y[:, -1]; s = sol.t[-1]
    def ft(ss, z):
        P = z[1]; u = -P * (1 + eta); return rhs_state(ss, z, u, (1.9 * (-P) + (u + P) * (z[0] + P) / (2 * (1 - z[0]))) / 2)
    evp = lambda ss, z: abs(z[1]) - 1e-13; evp.terminal = True
    sol = solve_ivp(ft, [s, s + 30], yy, events=evp, dense_output=True, **TOL); xs = sol.sol(np.linspace(s, sol.t[-1], 400))[0]
    return finish(sol.y[:, -1], max(xmax, xs.max()), sol.t[-1], dict(C=C, w=w))
for w in [0.0, -0.5, -0.9, -0.99, -0.995]:
    fam[f"E74 w={w}"] = e74(w)
# (ii) collisionless shells: p_r = 0 (Einstein-cluster type), Q = u x/(4(1-x)) (equilibrium), DEC needs x <= 4/5
def collisionless(U, S):
    return run_controls([(S, lambda s, y, U=U: U, lambda s, y, u: (u + 0) * (y[0]) / (4 * (1 - y[0])))], tail=False)
for U, S in [(0.3, 1.0), (0.6, 1.0), (0.8, 2.0), (1.2, 0.6)]:
    res = collisionless(U, S)
    if res: y, xm, se = res; d = finish(y, xm, se, dict(U=U, S=S)); d["DEC_ok"] = bool(xm <= 0.8 + 1e-9); fam[f"collisionless U={U} S={S}"] = d
# (iii) positive radial pressure: ramp P up to beta*u, plateau, ramp down (P >= 0 throughout)
def positive(U, beta, S):
    up = lambda s, y, u: (2 * (beta * u - y[1]) * 3 + (u + y[1]) * (y[0] + y[1]) / (2 * (1 - y[0]))) / 2
    return run_controls([(S, lambda s, y: U, up)], tail=True)
for U, beta, S in [(0.4, 0.5, 1.5), (0.6, 1.0, 1.0), (0.5, 1.0, 3.0), (0.3, 0.3, 2.0)]:
    res = positive(U, beta, S)
    if res: y, xm, se = res; fam[f"positive U={U} beta={beta} S={S}"] = finish(y, xm, se, dict(U=U, beta=beta, S=S))
# (iv) stiff steady state at x = 1/2 (u = x, P = u): DEC-saturated, the extremal case of CL-127
def stiff(S):
    ramp = lambda s, y, u: (2 * 3 * (u - y[1]) + (u + y[1]) * (y[0] + y[1]) / (2 * (1 - y[0]))) / 2
    hold = lambda s, y, u: (u + y[1]) * (y[0] + y[1]) / (4 * (1 - y[0]))
    return run_controls([(2.0, lambda s, y: 0.5, ramp), (S, lambda s, y: 0.5, hold)], tail=True)
for S in [1.0, 4.0, 10.0]:
    res = stiff(S)
    if res: y, xm, se = res; fam[f"stiff x=1/2 plateau S={S}"] = finish(y, xm, se, dict(S=S))
# (v) layered with vacuum intervals: two collisionless layers separated by vacuum (u = 0)
def layered():
    lay = lambda s, y, u: u * y[0] / (4 * (1 - y[0]))
    return run_controls([(0.7, lambda s, y: 0.7, lay), (0.8, lambda s, y: 0.0, lambda s, y, u: 0.0), (0.5, lambda s, y: 1.0, lay)], tail=False)
res = layered()
if res: y, xm, se = res; fam["layered collisionless + vacuum gap"] = finish(y, xm, se)

# (vi) random DEC profiles (tension allowed): piecewise controls u, Q/u
rng = np.random.default_rng(82)
def random_prof(nseg=6):
    segs = []
    for i in range(nseg):
        U = 0.05 + 1.5 * rng.random(); qq = rng.uniform(-1, 1); ds = 0.15 + 1.0 * rng.random()
        segs.append((ds, (lambda s, y, U=U: max(U, abs(y[1]) * 1.0001)), (lambda s, y, u, qq=qq: qq * u)))
    return run_controls(segs, tail=True)
rows = []; tries = 0
while len(rows) < 300 and tries < 4000:
    tries += 1; res = random_prof()
    if res is None: continue
    y, xm, se = res
    if abs(y[1]) > 1e-6 or y[2] <= 0: continue
    rows.append(finish(y, xm, se))
def summ(rows_, key):
    v = np.array([r_[key] for r_ in rows_ if r_.get(key) is not None]); return dict(min=float(v.min()), max=float(v.max()), n=int(v.size))
out["A_identity_families"] = {k: dict(lnD=v["lnD"], identity_rel_err=v["identity_rel_err"]) for k, v in fam.items()}
out["A_identity_random"] = summ(rows, "identity_rel_err")

# ---------------------------------------------------------------- B: thin shells
def shell_stress(xm, xp):   # per unit (1/(8 pi R)): sigma*8piR = 2(sqrt(a)-sqrt(b)); p_t*8piR = (1-xp/2)/sqrt(b) - (1-xm/2)/sqrt(a)
    a, b = 1 - xm, 1 - xp
    return 2 * (np.sqrt(a) - np.sqrt(b)), (1 - xp / 2) / np.sqrt(b) - (1 - xm / 2) / np.sqrt(a)
Xmax1 = brentq(lambda X: shell_stress(0.0, X)[0] - abs(shell_stress(0.0, X)[1]), 0.5, 0.9999)
# thin-layer limit check: collisionless-like dense layer of thickness eps (Q from equilibrium, P = 0) vs Israel jump
def thin_layer(X, eps):
    U = None
    # u chosen so x reaches X across ds = eps: x' = u - x ~ u ; integrate with large u
    Ucst = brentq(lambda Uc: (lambda sol: sol.y[0, -1] - X)(solve_ivp(lambda s, y: [Uc - y[0]], [0, eps], [0.0], rtol=1e-12, atol=1e-14)), 1e-6, 1e6)
    res = run_controls([(eps, lambda s, y: Ucst, lambda s, y, u: u * y[0] / (4 * (1 - y[0])))], tail=False)
    y, xm, se = res; return y[2] - 0.5 * np.log(1 - y[0]), -0.5 * np.log(1 - y[0])
tl = {f"X=0.9 eps={e}": dict(zip(["lnD_layer", "lnD_Israel"], thin_layer(0.9, e))) for e in [1e-1, 1e-2, 1e-3]}
# nested shells under DEC: maximise total ln D over radii ratios and compactness jumps
def nested_lnD(params, n):
    # params: for each shell k: log radius gap g_k >= 0 (vacuum between shells), jump fraction f_k in (0,1)
    x_in = 0.0; tot = 0.0; pen = 0.0
    for k in range(n):
        gk = abs(params[2 * k]); fk = 1 / (1 + np.exp(-params[2 * k + 1]))
        if k > 0: x_in = x_in * np.exp(-gk)          # vacuum: m const, x ~ 1/r
        xp = x_in + fk * (1 - x_in) * 0.9999
        sg, pt = shell_stress(x_in, xp)
        pen += max(0.0, abs(pt) - sg)
        tot += 0.5 * np.log((1 - x_in) / (1 - xp)); x_in = xp
    return tot, pen
nest = {}
for n in [1, 2, 3, 5, 8]:
    best = 0.0
    for trial in range(30):
        p0 = rng.normal(0, 1.5, 2 * n)
        fobj = lambda p: -nested_lnD(p, n)[0] + 1e3 * nested_lnD(p, n)[1]
        rr_ = minimize(fobj, p0, method="Nelder-Mead", options=dict(maxiter=6000, xatol=1e-9, fatol=1e-12))
        tot, pen = nested_lnD(rr_.x, n)
        if pen < 1e-8: best = max(best, tot)
    nest[n] = dict(max_lnD=best, max_D=float(np.exp(best)))
out["B_thin_shells"] = dict(single_shell_DEC_Xmax=Xmax1, expected_24_25=24 / 25, single_shell_Dmax=1 / np.sqrt(1 - Xmax1),
                            thin_layer_limit=tl, nested_DEC_shells=nest,
                            note="Across a shell N is continuous and sqrt(1-x) jumps: ln D gains (1/2) ln[(1-x_in)/(1-x_out)], which is the "
                                 "distributional limit of Int 4 pi r rho/(1-x) dr with p_r bounded. Shells carry no radial stress (w -> 0 in the layer).")

# ---------------------------------------------------------------- C/D: bounds over all configurations
allc = list(fam.values()) + rows
def chk(key, op, thr):
    v = [d[key] for d in allc if d.get(key) is not None]; v = np.array(v)
    bad = int(np.sum(v < thr - 1e-9)) if op == ">=" else int(np.sum(v > thr + 1e-9))
    return dict(min=float(v.min()), max=float(v.max()), violations=bad, n=int(v.size))
out["C_PR02_Mp_bound"] = chk("Mp_over_PR02_bound", ">=", 1.0)
out["D_W_bound"] = chk("W_over_bound", ">=", 1.0)
out["D_2Wt_over_lnD"] = chk("two_Wt_over_lnD", ">=", 1.0)
out["C_CL127_random_and_families"] = chk("CL127_ratio", "<=", 1.0)
out["C_Mp_over_RclnD"] = chk("Mp_over_RclnD", ">=", 0.0)
out["families"] = fam
out["random_rows_sample"] = rows[:30]

# adversarial search for CL-127: maximise ln D /(2 sqrt2 K_p) over piecewise controls
def adv(p):
    n = len(p) // 3; segs = []
    for k in range(n):
        U = 0.02 + 3 / (1 + np.exp(-p[3 * k])); qq = np.tanh(p[3 * k + 1]); ds = 0.05 + 2 / (1 + np.exp(-p[3 * k + 2]))
        segs.append((ds, (lambda s, y, U=U: max(U, abs(y[1]) * 1.0001)), (lambda s, y, u, qq=qq: qq * u)))
    res = run_controls(segs, tail=True)
    if res is None: return 0.0
    y, xm, se = res
    if abs(y[1]) > 1e-6 or y[7] <= 0: return 0.0
    return (y[2] - 0.5 * np.log(1 - y[0])) / (2 * np.sqrt(2) * y[7])
advbest = []
for trial in range(12):
    while True:
        p0 = rng.normal(0, 1.2, 12); p0[0::3] -= 1.0; p0[2::3] -= 0.5
        if adv(p0) > 0: break
    rr_ = minimize(lambda p: -adv(p), p0, method="Nelder-Mead", options=dict(maxiter=500, xatol=1e-4, fatol=1e-7))
    advbest.append(float(-rr_.fun))
out["C_CL127_adversarial"] = dict(trials=len(advbest), best_ratios=sorted(advbest)[::-1], max_ratio=max(advbest),
                                  note="ratio <= 1 conjectured; 1 is approached by the stiff x = 1/2 steady state (long plateau).")
# PR02 bound sharpness: margins are large; equality needs w = 1, r = R_c and x = C_max everywhere simultaneously.
out["C_sharpness"] = dict(PR02_Mp_bound_min_margin=out["C_PR02_Mp_bound"]["min"],
                          argument="Equality in ln D <= 2 M_p/(R_c sqrt(1-C_max)) needs p_r = rho, all matter at r = R_c and x = C_max "
                                   "throughout. p_r = rho with x > 1/2 violates the DEC on p_t in steady state, and a layer at r = R_c has x -> 0 "
                                   "at its inner edge; the bound is not attained. As C_max -> 1 it tends to zero, while E74 shows M_p growing "
                                   "linearly with ln D.")

# ---------------------------------------------------------------- E: causal access
# radial null ray in the flat cavity: dt/dr = 1/(c N), N = 1/D
def t_cavity(D, Rc=1.0): return quad(lambda rr_: D / c, 0, Rc)[0]
tab = {f"1e{k}": dict(t_roundtrip_s=2 * t_cavity(10.0**k)) for k in [3, 6, 9, 12, 15, 18, 24]}
PR02tab = {"1e3": 6.67e-6, "1e6": 6.67e-3, "1e9": 6.67, "1e12": 1.85 * 3600, "1e15": 77.2 * 86400, "1e18": 211 * yr, "1e24": 211e6 * yr}
for k_, v in tab.items(): v["PR02_s"] = PR02tab[k_]; v["rel_diff"] = abs(v["t_roundtrip_s"] - PR02tab[k_]) / v["t_roundtrip_s"]
env = {k: dict(lnD=v["lnD"], Tenv_over_D_Rc=v["Tenv_over_D"] * np.exp(-0) / np.exp(v["lnD"]) * np.exp(v["lnD"]) / 1.0) for k, v in fam.items()}
# Tenv (state y[9]) integrates r e^{-lnN_rel}/sqrt(1-x) ds; coordinate time = D_rel... with N = N_c e^{lnN_rel}, N_c = 1/D:
# t_env = Int dr /(c N sqrt(1-x)) = (D/c) Int r e^{-lnN_rel}/sqrt(1-x) ds  -> report y[9] = c t_env / (D R_c)
env = {k: dict(lnD=v["lnD"], envelope_transit_over_cavity_transit=v["Tenv_over_D"]) for k, v in fam.items()}
out["E_causal"] = dict(roundtrip_table=tab, envelope=env,
                       node_depth_rule="node at radius r_n < R_c: one-way cavity leg D (R_c - r_n)/c; wall-adjacent nodes pay only the envelope leg",
                       throughput="interior hardware at local rate B_loc delivers B_loc/D per external second in either direction; "
                                  "emitted power arrives reduced by D^2; pipelining removes latency from throughput but not the 1/D rate factor",
                       interactive_limit="a task needing external round trips within tau requires D <= c tau /(2 R_c) for a centred node")

# ---------------------------------------------------------------- F: corrections
Pprim = 2e26; Eyr = Pprim * yr / c**2
out["F_fuel"] = {"orbital binding (ISCO, a*=0.998) eta=0.321": Eyr / 0.3209941656162, "escaping radiation (PR01) eta=0.304": Eyr / 0.304,
                 "Thorne 1974 capture-limited eta~0.30 (snippet)": Eyr / 0.30}
def t_sig_indep(R1, q, C):
    k = C / (2 * (1 - C)) * 1.0   # w = 0? -> use DEC-saturated k for C: k = sqrt(C/(1-C)) ; D_env = q^k
    k = np.sqrt(C / (1 - C)); R2 = R1 * q; N2 = np.sqrt(1 - C)
    # lapse N(r) = N2 (r/R2)^k inside the envelope; radial null: dt = dr /(c N sqrt(1-C))
    return quad(lambda rr_: 1 / (c * N2 * (rr_ / R2)**k * np.sqrt(1 - C)), R1, R2, epsrel=1e-12)[0], q**k
tD10, Denv = t_sig_indep(1.0, 10.0, 0.5)
out["F_signal_time"] = dict(D_env=Denv, t_s=tD10, CP16_pdf_value="1.54e-07 s", CP16_message_value="1.54e-08 s",
                            verdict="independent quadrature gives 1.536e-7 s: the CP16 PDF is correct; the CP16 chat message misstated the exponent")

json.dump(out, open(os.path.join(ROOT, "DATA", "E82_principal_PR02_verification.json"), "w"), indent=1, default=float)
print(out["A_symbolic"]); print(out["A_identity_random"])
for k, v in fam.items(): print(k, {q: round(w_, 4) if isinstance(w_, float) else w_ for q, w_ in v.items() if q in ("lnD", "identity_rel_err", "Mp_over_PR02_bound", "W_over_bound", "two_Wt_over_lnD", "CL127_ratio", "Mp_over_RclnD", "xmax", "Tenv_over_D")})
print("shells", out["B_thin_shells"]["single_shell_DEC_Xmax"], out["B_thin_shells"]["thin_layer_limit"], nest)
for k in ["C_PR02_Mp_bound", "D_W_bound", "D_2Wt_over_lnD", "C_CL127_random_and_families", "C_Mp_over_RclnD", "C_CL127_adversarial"]: print(k, out[k])
print(out["E_causal"]["roundtrip_table"]); print(out["F_fuel"], out["F_signal_time"])
