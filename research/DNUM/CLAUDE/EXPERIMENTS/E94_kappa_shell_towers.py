"""
CLAUDE-DNUM E94 — cavity-radius constant kappa_DEC from thin-shell towers (OQ-89; Verification Order 05 items 1-2).

kappa := G M_p / (c^2 R_c ln D). A tower of n static DEC thin shells at radii 1 = R_1 < R_2 < ... (units of R_c) with vacuum between
them. Shell i carries compactness x- = 2 m_{i-1}/R_i -> x+ = 2 m_i/R_i (q = sqrt(1-x)). From the Israel conditions (E93):
  ln D       = sum_i ln(q-_i / q+_i)      (vacuum gaps leave ln(N/q) unchanged)
  M_p / R_c  = sum_i R_i (q-_i - q+_i)
  surface DEC: P_hat <= s_hat, with P_hat = (1+q+^2)/(2q+) - (1+q-^2)/(2q-), s_hat = 2(q- - q+)  (z = 0 on both sides)
Single shell: kappa = (1 - 1/D)/ln D, D <= 5 (q >= 1/5). Towers are optimised with SLSQP from many starts and re-checked.
Output: DATA/E94_kappa_shell_towers.json
"""
import json, os, platform
import numpy as np
from scipy.optimize import minimize
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E94", python=platform.python_version())

def tower(par, n):
    """par = [log R increments (n-1), compactness after each shell as fraction of DEC-allowed range (n)]"""
    lr = np.concatenate([[0.0], np.cumsum(np.abs(par[:n - 1]))]); R = np.exp(lr)
    m = 0.0; lnD = Mp = 0.0; dec = []
    for i in range(n):
        xm = 2 * m / R[i]; qm = np.sqrt(1 - xm)
        # allowed q+ range: q+ in [q_lo, qm] with DEC; find q_lo by bisection on P_hat - s_hat
        f = lambda qp: (1 + qp**2) / (2 * qp) - (1 + qm**2) / (2 * qm) - 2 * (qm - qp)
        lo, hi = 1e-9, qm
        if f(lo) <= 0: qlo = lo
        else:
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                if f(mid) > 0: lo = mid
                else: hi = mid
            qlo = hi
        t = 1 / (1 + np.exp(-par[n - 1 + i]))
        qp = qm - t * (qm - qlo)
        dec.append(f(qp))
        lnD += np.log(qm / qp); Mp += R[i] * (qm - qp)
        m = R[i] * (1 - qp**2) / 2
    return dict(lnD=lnD, Mp=Mp, R=R.tolist(), dec_max=max(dec), m_final=m)

def solve(L, n, starts=40, seed=0):
    rng = np.random.default_rng(seed); best = None
    for _ in range(starts):
        p0 = np.concatenate([rng.uniform(0, 2, n - 1), rng.uniform(-3, 3, n)])
        obj = lambda p: tower(p, n)["Mp"]
        con = {"type": "eq", "fun": lambda p: tower(p, n)["lnD"] - L}
        try:
            r = minimize(obj, p0, constraints=[con], method="SLSQP", options=dict(maxiter=500, ftol=1e-12))
        except Exception:
            continue
        t = tower(r.x, n)
        if abs(t["lnD"] - L) < 1e-7 and t["dec_max"] <= 1e-9 and (best is None or t["Mp"] < best["Mp"]):
            best = dict(t, kappa=t["Mp"] / L, n=n)
    return best

single = [dict(lnD=float(np.log(D)), kappa=float((1 - 1 / D) / np.log(D))) for D in [1.01, 1.5, 2, 3, 4, 5]]
out["A_single_shell"] = dict(rows=single, D_max=5.0, kappa_at_Dmax=float(0.8 / np.log(5)),
                             note="kappa = (1 - 1/D)/ln D decreases with D; DEC caps D at 5 (2m/R <= 24/25)")
rows = []
for L in [0.5, 1.0, float(np.log(5)), 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0]:
    best = None
    for n in (1, 2, 3, 5):
        if n == 1:
            if L <= np.log(5) + 1e-12:
                D = np.exp(L); b = dict(lnD=L, Mp=1 - 1 / D, kappa=(1 - 1 / D) / L, n=1, R=[1.0], dec_max=0.0)
            else: continue
        else:
            b = solve(L, n, starts=10, seed=n)
        if b and (best is None or b["kappa"] < best["kappa"] - 1e-9): best = b
    rows.append(dict(lnD=L, kappa=best["kappa"] if best else None, n_shells=best["n"] if best else None,
                     radii=best["R"] if best else None, dec_max=best["dec_max"] if best else None))
    print(rows[-1])
out["B_towers"] = rows
ks = [r["kappa"] for r in rows if r["kappa"]]
out["verdict"] = dict(proved_lower=float(1 / (2 * np.sqrt(2))), previous_best_smooth=0.5703, best_shell_or_tower=float(min(ks)),
                      lnD_at_best=[r["lnD"] for r in rows if r["kappa"] == min(ks)][0],
                      weak_field_smooth=0.9044,
                      statement="Thin DEC shells beat smooth configurations for the cavity-radius form (the 1/r weight is lossless at r = R_c). "
                                "kappa_DEC <= best tower value; open below.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E94_kappa_shell_towers.json"), "w"), indent=1, default=float)
print(out["verdict"])
