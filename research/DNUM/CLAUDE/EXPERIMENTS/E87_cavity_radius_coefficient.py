"""
CLAUDE-DNUM E87 — optimal cavity-radius coefficient (OQ-89, Verification Order 04 item 2).

Quantity: kappa = inf M_p/(R_c ln D) over static DEC configurations around a flat cavity (geometrized). Proved: kappa >= 1/(2 sqrt2).
A  Weak-field limit (ln D -> 0): linear program in r (rho_j >= 0 on cells, y = r^2 p_r on nodes, y = 0 at both ends,
   |y'| <= 2 r rho (|p_t| <= rho, from (r^2 p_r)' = 2 r p_t at first order), |y| <= r^2 rho (|p_r| <= rho));
   minimise M = Int 4 pi r^2 rho dr subject to ln D = Int 4 pi r (rho + p_r) dr = 1. Grid convergence and extrapolation.
B  Full GR, exact parameterisation: prescribe u(s) = 8 pi r^2 rho > 0 and z(s) = 8 pi r^2 p_r = zeta(s) u(s) with zeta = tanh(spline) * w(s),
   w(0) = w(S) = 0 (p_r continuous, zero at the cavity wall and the outer surface); x(s) from the exact quadrature
   x = e^{-s} Int_0^s u e^{s'} ds'; the tangential stress from the TOV equation v = [z' + (u+z)(x+z)/(2(1-x))]/2; DEC enforced by a penalty
   on max(|v| - u, 0) evaluated on 4000 points. Ratio M_p/ln D with M_p = (1/2) Int u e^s/sqrt(1-x) ds, ln D = (1/2) Int (u+z)/(1-x) ds.
   Global search (differential evolution) in bands of ln D; reported minima are re-checked on a 4x finer grid.
C  Failed method recorded: trapezoidal direct collocation (N = 60) returned ratios down to 0.37 at ln D ~ 1.5; accurate re-integration of
   its controls violates the DEC by up to 0.48 and leaves p_r != 0 at the surface - a discretisation artifact (see JSON).
Output: DATA/E87_cavity_radius_coefficient.json
"""
import json, os, platform, sys
import numpy as np
from scipy.optimize import linprog, differential_evolution
from scipy.sparse import lil_matrix
from scipy.interpolate import CubicSpline
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E87", python=platform.python_version())

# ---------------- A: weak-field LP
def lp(Rmax, N):
    r = np.exp(np.linspace(0, np.log(Rmax), N + 1)); dr = np.diff(r); rc = 0.5 * (r[1:] + r[:-1])
    nv = 2 * N + 1; c = np.zeros(nv); c[:N] = 4 * np.pi * rc**2 * dr
    Aeq = lil_matrix((3, nv)); Aeq[0, :N] = 4 * np.pi * rc * dr
    w = np.zeros(N + 1); w[:-1] += 0.5 * dr; w[1:] += 0.5 * dr
    for i in range(N + 1): Aeq[0, N + i] = 4 * np.pi * w[i] / r[i]
    Aeq[1, N] = 1; Aeq[2, 2 * N] = 1
    A = lil_matrix((6 * N, nv)); k = 0
    for j in range(N):
        for sg in (1, -1):
            A[k, N + j + 1] = sg; A[k, N + j] = -sg; A[k, j] = -2 * rc[j] * dr[j]; k += 1
        for i in (j, j + 1):
            for sg in (1, -1):
                A[k, N + i] = sg; A[k, j] = -r[i]**2; k += 1
    res = linprog(c, A_ub=A[:k].tocsr(), b_ub=np.zeros(k), A_eq=Aeq.tocsr(), b_eq=[1.0, 0, 0], bounds=[(0, None)] * N + [(None, None)] * (N + 1), method="highs")
    rho = res.x[:N]; nz = np.where(rho > 1e-8 * rho.max())[0]
    return res.fun, float(r[nz[-1] + 1]), res
conv = {}
for N in [500, 1000, 2000, 4000, 8000]:
    f, rout, _ = lp(2.5, N); conv[N] = f
Ns = sorted(conv); d1 = conv[Ns[-2]] - conv[Ns[-1]]
extrap = conv[Ns[-1]] - d1                              # first-order Richardson
fR, routR, _ = lp(20.0, 1600)
out["A_weak_field_LP"] = dict(convergence=conv, richardson_limit=extrap, Rmax20_N1600=fR, matter_outer_radius_Rc=routR,
                              trivial_bound=0.5, note="ln D -> 0 limit: kappa_weak ~ 0.904 > 1/2 > 1/(2 sqrt2)")

# ---------------- B: full GR exact parameterisation
NK = 8
def build(par, S, n=4000):
    s = np.linspace(0, S, n)
    knots = np.linspace(0, S, NK)
    lu = CubicSpline(knots, par[:NK])(s); u = np.exp(lu)
    zs = CubicSpline(knots, par[NK:2 * NK])
    wfun = np.sin(np.pi * s / S)
    zeta = np.tanh(zs(s)) * wfun
    z = zeta * u
    # exact x: x = e^{-s} Int_0^s u e^{s'} ds'
    from scipy.integrate import cumulative_trapezoid
    x = np.exp(-s) * cumulative_trapezoid(u * np.exp(s), s, initial=0.0)
    if x.max() >= 0.9999: return None
    zp = np.gradient(z, s, edge_order=2)
    v = 0.5 * (zp + (u + z) * (x + z) / (2 * (1 - x)))
    lnD = 0.5 * np.trapezoid((u + z) / (1 - x), s)
    Mp = 0.5 * np.trapezoid(u * np.exp(s) / np.sqrt(1 - x), s)
    dec = np.max(np.maximum(np.abs(v) - u, 0) / np.maximum(u, 1e-12))
    return dict(lnD=lnD, Mp=Mp, ratio=Mp / lnD, dec=dec, xmax=x.max())
def objective(par, S, Lband):
    r_ = build(par, S)
    if r_ is None: return 1e4 + float(np.mean(par[:NK]))      # graded: push density down when x -> 1
    pen = 5 * min(r_["dec"], 1e3)
    if r_["lnD"] < Lband[0]: pen += 10 * (Lband[0] - r_["lnD"]) / Lband[0]
    if r_["lnD"] > Lband[1]: pen += 10 * (r_["lnD"] - Lband[1]) / Lband[1]
    return r_["ratio"] + pen
bands = [(0.01, 0.03), (0.3, 0.5), (0.8, 1.2), (1.5, 2.5), (3, 4), (6, 8)]
rowsB = []
quick = "--quick" in sys.argv
for band in bands:
    best = None
    for S in [0.3, 1.0, 2.5]:
        bnds = [(-7, 4)] * NK + [(-4, 4)] * NK
        res = differential_evolution(objective, bnds, args=(S, band), seed=87, maxiter=40 if quick else 120, popsize=12, tol=1e-10, polish=True)
        r_ = build(res.x, S); rf = build(res.x, S, n=16000)
        cand = dict(band=band, S=S, ratio=r_["ratio"] if r_ else None, ratio_fine=rf["ratio"] if rf else None,
                    lnD=rf["lnD"] if rf else None, dec_violation=rf["dec"] if rf else None, xmax=rf["xmax"] if rf else None)
        if rf and rf["dec"] < 1e-3 and band[0] * 0.98 <= rf["lnD"] <= band[1] * 1.02 and (best is None or rf["ratio"] < best["ratio_fine"]):
            best = cand
    rowsB.append(best if best else dict(band=band, note="no admissible optimum found"))
    print(rowsB[-1], flush=True)
out["B_full_GR_search"] = rowsB
# ---------------- C: failed collocation (artifact), values from the scratch verification run
out["C_failed_collocation"] = dict(
    method="trapezoidal direct collocation, N = 60 nodes on s in [0, ln 2.5], SLSQP",
    reported=[dict(L=1.0, ratio=0.523), dict(L=1.5, ratio=0.370), dict(L=2.0, ratio=0.418)],
    reintegrated=[dict(L=1.0, ratio=0.613, dec_violation=0.484, z_end=-0.180), dict(L=1.5, ratio=0.527, dec_violation=0.368, z_end=-0.114),
                  dict(L=2.0, ratio=0.530, dec_violation=0.097, z_end=-0.054)],
    verdict="artifact: the optimiser exploited the coarse discretisation near x -> 1; not admissible configurations")
adm = [r_["ratio_fine"] for r_ in rowsB if r_.get("ratio_fine")]
out["verdict"] = dict(proved_lower=1 / (2 * np.sqrt(2)), weak_field_limit=extrap,
                      best_admissible_full_GR=min(adm) if adm else None,
                      statement="kappa lies between the proved 0.354 and the smallest admissible value found; see bands for the ln D dependence.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E87_cavity_radius_coefficient.json"), "w"), indent=1, default=float)
print(out["A_weak_field_LP"]); print(out["verdict"])
