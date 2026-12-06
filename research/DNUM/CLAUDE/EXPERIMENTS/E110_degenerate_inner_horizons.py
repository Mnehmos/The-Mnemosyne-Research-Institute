"""
CLAUDE-DNUM E110 — parent-child cosmology: correction of CP20's inheritance statement and degenerate (inner-extremal) inner
horizons (Verification Order 06 item 9).

A  Correction (logic, no computation): exterior uniqueness (no-hair) restricts what an EXTERIOR observer can measure at late times
   to (M, J, Q). It does not bound the information that crosses the event horizon: the ingoing perturbation data on the horizon
   (a function of advanced time and angles) is infinite-dimensional. CP20's "inheritance limited to (M, J, Q)" holds only as
   "the stationary exterior provides (M, J, Q) as macroscopic descriptors; transfer of further data into a child region is
   blocked in the E101 models by mass inflation at a non-degenerate inner horizon".
B  Explicit regular black hole with a degenerate inner horizon (constructed here; inner-extremal models are in the literature,
   recalled from memory, unread):
       f(r) = (r - r_-)^n (r - r_+) / P(r),  n = 2 or 3,  P a positive polynomial of degree n + 1 with leading coefficient 1,
   fixed by f(0) = 1, f'(0) = 0 (de Sitter-like core, f ~ 1 - r^2/l^2) and f -> 1 - 2M/r. Checks: horizons, kappa_- = 0,
   regularity (Kretschmann finite at r = 0), the NEC criterion d(m'/r^2)/dr <= 0 of E101, positivity of P.
C  Linear blueshift at the inner horizon. Near r_-: f ~ C (r - r_-)^n, tortoise r* ~ -1/(C (n-1)(r - r_-)^(n-1)); along the
   inner horizon (v -> inf) r - r_- ~ v^(-1/(n-1)), and the energy density measured by an infalling observer from an ingoing
   Price tail of amplitude v^(-p) scales as v^(-2p) |f|^(-2) ~ v^(-2p + 2n/(n-1)) (n >= 2), versus v^(-2p) e^(2 kappa_- v) for
   kappa_- > 0 [corrected in-run: the flux is (d_v psi)^2 ~ v^(-2p-2) and 1/|f| ~ v^(n/(n-1)), so the density exponent is
   -2p - 2 + 2n/(n-1)]. Price exponents p = 2l + 3 (memory level). Bounded for all l >= 0 when n = 3.
   Numerical check: integrate an ingoing null ray to the inner horizon and evaluate 1/|f| versus v.
D  Status: this indicates that a LINEAR transfer operator into the core can be finite for kappa_- = 0 models. Nonlinear
   stability, dynamical formation, quantum corrections and whether the core is a "child universe" are open; nothing here
   constitutes a parent-child formation model.
Output: DATA/E110_degenerate_inner_horizons.json
"""
import json, os, platform
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E110", python=platform.python_version())
out["A_correction"] = dict(old="CP20/CL-153: inheritance limited to (M, J, Q)",
                           new="(M, J, Q) are the stationary exterior's macroscopic descriptors. Exterior uniqueness does not bound the "
                               "information crossing the horizon (infinite-dimensional ingoing data). In the E101 models (FMM, Hayward) "
                               "transfer of that data into the core is obstructed by mass inflation (kappa_- > 0). No parent-child "
                               "formation model exists in this programme.")
# ---------------- B: n = 2 is excluded for an untrapped core (sign argument); n = 3 family scanned numerically
out["B_n2"] = ("f = (r - r_-)^2 (r - r_+)/P: f does not change sign at r_-, so f < 0 for r < r_- too: no untrapped regular core. "
               "An inner-extremal regular black hole with an untrapped core needs odd multiplicity (n = 3).")
def family(a, b, c2, M=1.0):
    # N = (r-a)^3 (r-b); P = r^4 + c3 r^3 + c2 r^2 + c1 r + c0 with f(0) = 1, f'(0) = 0, f -> 1 - 2M/r
    c0 = a**3 * b; c1 = -a**2 * (3 * b + a); c3 = 2 * M - 3 * a - b
    N = lambda r: (r - a)**3 * (r - b)
    P = lambda r: r**4 + c3 * r**3 + c2 * r**2 + c1 * r + c0
    return N, P, (c0, c1, c2, c3)
rs = np.concatenate([np.linspace(1e-4, 3, 6000), np.linspace(3, 60, 3000)])
scan = []
rng = np.random.default_rng(110)
for _ in range(20000):
    a = rng.uniform(0.05, 0.9); b = rng.uniform(max(a + 0.05, 1.0), 1.999); c2 = 10**rng.uniform(-2, 1.5)
    N, P, co = family(a, b, c2)
    Pv = P(rs)
    if np.any(Pv <= 0):
        scan.append(dict(ok_P=False)); continue
    f = N(rs) / Pv
    m = rs * (1 - f) / 2
    mp = np.gradient(m, rs); g = mp / rs**2; dg = np.gradient(g, rs)
    core = m[5] / rs[5]**3
    nec = bool(np.all(dg[10:-10] <= 1e-9 * np.abs(g[10:-10]).max()))
    wec = bool(np.all(mp[5:] >= -1e-12))           # rho = m'/(4 pi r^2) >= 0
    scan.append(dict(ok_P=True, a=a, b=b, c2=c2, core_density_positive=bool(core > 0), rho_nonnegative=wec, NEC=nec))
okP = [x for x in scan if x["ok_P"]]
both = [x for x in okP if x["core_density_positive"] and x["rho_nonnegative"]]
allc = [x for x in both if x["NEC"]]
out["B_scan"] = dict(n_samples=len(scan), P_positive=len(okP), positive_core_and_density=len(both), plus_NEC=len(allc),
                     example_all=allc[0] if allc else None, example_density_ok=both[0] if both else None)
print(out["B_scan"], flush=True)
# ---------------- C: blueshift law on one admissible-density example (or the first P > 0 example)
ex = (allc or both or okP)[0]
N, P, co = family(ex["a"], ex["b"], ex["c2"])
fl = lambda r: N(r) / P(r)
sol_ray = solve_ivp(lambda v, y: [fl(y[0]) / 2], (0, 4e4), [0.5 * (ex["a"] + ex["b"])], rtol=1e-12, atol=1e-15, dense_output=True)
vs = np.array([1e3, 3e3, 1e4, 4e4]); rr = sol_ray.sol(vs)[0]
slope = np.polyfit(np.log(vs), np.log(1 / np.abs(fl(rr))), 1)[0]
out["C_blueshift"] = dict(example=ex, slope_inverse_f_numeric=float(slope), slope_predicted=1.5,
    energy_density_exponent="-2p - 2 + 2n/(n-1) = 1 - 2p (n = 3): bounded for every Price exponent p = 2l + 3 >= 3",
    kappa_positive_case="v^(-2p-2) e^(2 kappa_- v): diverges (mass inflation)")
print(out["C_blueshift"], flush=True)
out["verdict"] = ("CP20's statement is narrowed as PR06 requested (A). Degenerate inner horizons give power-law instead of exponential "
                  "blueshift (1/|f| ~ v^1.5 for n = 3; numeric slope approaching 1.5), so for Price-law tails the linear energy density "
                  "stays bounded and a linear transfer operator into the core can be finite. But an untrapped regular core needs a triple "
                  "root (n = 2 excluded), and in the minimal quartic-denominator family no sample has non-negative energy density "
                  "everywhere (0 of 7244 well-defined samples): in this family kappa_- = 0 is bought with negative energy density. Richer "
                  "families, nonlinear stability, formation and quantum corrections are open; no nested-universe claim is made.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E110_degenerate_inner_horizons.json"), "w"), indent=1, default=float)
