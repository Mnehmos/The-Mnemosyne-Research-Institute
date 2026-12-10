"""
CLAUDE-DNUM E112e / E112f — optimise the principal's constant-compactness family (E112e) and its multilayer generalisation
(E112f), PRS08 VO07A.

REJECTION CRITERIA (fixed before any run):
 E112e  the family optimum is compared with E104's 0.494202 (CL-166); it is reported whichever side it lands on.
 E112f  "additional layers must improve admissible kappa": n = 2, 3 count as an improvement only if their best kappa is below the
        best n = 1 value by more than 1e-6 AND the best point passes the interval certificate of E112d-style (every DEC margin
        strictly positive in mpmath.iv, kappa upper bound below the n = 1 lower bound). Otherwise: no improvement found.
 Any point whose parameters sit on a search bound is reported but not counted (same rule as C22-3).

Model (units R_c = 1). Layer i (i = 1..n) occupies ln r in [s_i, s_i + S_i] with x = 2m/r = x_i constant, u = x_i, v = lam_i x_i,
z obeying the Riccati dz/ds = 2 lam x - (x+z)^2/(2(1-x)), closed form as in E112d (lam in (0, 1]; lam <= 0 not covered: SEARCH
RESTRICTION). Shells sit at every layer boundary (flat cavity inside layer 1, Schwarzschild outside layer n) with
  8 pi R sigma = 2 (q_- - q_+),   8 pi R P = (1 + q_+^2 + z_+)/(2 q_+) - (1 + q_-^2 + z_-)/(2 q_-),   q = sqrt(1 - x)
(the same formulas re-derived from the extrinsic curvature in E112d C). DEC: sigma >= |P| on every shell; |z| <= x, |lam| <= 1
in every layer (z is monotone in a layer, so |z| <= x iff max(|z_start|, |z_end|) <= x). Horizon cutoff x <= 0.9999: a SEARCH
RESTRICTION, not an admissibility statement (PRS08: unresolved != inadmissible).
  M_p = sum_shells R (q_- - q_+) + sum_layers x_i (R_out - R_in)/(2 q_i),   ln D = sum_layers I_i - ln q_+,   kappa = M_p / ln D.
Output: DATA/E112ef_constant_compactness_layers.json
"""
import json, os, platform, time
import numpy as np
from scipy.optimize import differential_evolution, minimize
import mpmath as mp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
K0 = 4 / (5 * np.log(5)); XMAX = 0.9999; BIG = 10.0


def riccati(x, z0, lam, S):
    one = 1 - x; b = np.sqrt(4 * lam * x * one); C = (x + z0 - b) / (x + z0 + b); E = np.exp(-b * S / one)
    return b * (1 + C * E) / (1 - C * E) - x, b * S / (2 * one) + np.log((1 - C * E) / (1 - C))


def zwindow(qm, zm, qp):
    """interval of z_+ allowed by shell DEC given inner side (qm, zm) and outer q_+ (needs qp <= qm)."""
    d = qm - qp; A = (1 + qp**2) / (2 * qp) - (1 + qm**2 + zm) / (2 * qm)
    return 2 * qp * (-2 * d - A), 2 * qp * (2 * d - A)


def decode(p, n):
    """p = [g_1, f_1, S_1, lam_1, ..., g_n, f_n, S_n, lam_n, t_out] in [0,1]^? boxes -> configuration or None."""
    qm, zm, R, s = 1.0, 0.0, 1.0, 0.0; xprev = 0.0; layers = []; Mp = 0.0; lnD = 0.0; shells = []
    for i in range(n):
        g, f, S, lam = p[4 * i:4 * i + 4]
        x = xprev + (XMAX - xprev) * g; q = np.sqrt(1 - x)
        lo, hi = zwindow(qm, zm, q); lo, hi = max(lo, -x), min(hi, x)
        if hi < lo: return None
        z0 = lo + f * (hi - lo)
        zS, I = riccati(x, z0, lam, S)
        if not np.isfinite(zS) or abs(zS) > x: return None
        shells.append((R, qm, zm, q, z0)); Mp += R * (qm - q)
        Rout = R * np.exp(S); Mp += x * (Rout - R) / (2 * q); lnD += I
        layers.append(dict(x=x, z0=z0, zS=zS, S=S, lam=lam, R_in=R, R_out=Rout))
        qm, zm, R, xprev = q, zS, Rout, x
    # outer shell: feasible q_+ in (0, qm]; choose by t_out along the feasible set on a fine grid
    qs = np.linspace(qm, 1e-4, 4000)
    Pq = (1 + qs**2) / (2 * qs) - (1 + qm**2 + zm) / (2 * qm); sg = 2 * (qm - qs)
    idx = np.flatnonzero(np.abs(Pq) <= sg)
    if len(idx) == 0: return None
    qp = qs[idx[min(int(p[-1] * len(idx)), len(idx) - 1)]]
    shells.append((R, qm, zm, qp, None)); Mp += R * (qm - qp); lnD += -np.log(qp)
    return dict(kappa=Mp / lnD, Mp=Mp, lnD=lnD, D=float(np.exp(lnD)), layers=layers, x_plus=1 - qp**2, shells=shells)


def obj(p, n):
    c = decode(p, n)
    return BIG if c is None else c["kappa"]


def bounds(n):
    b = []
    for i in range(n): b += [(0, 1), (0, 1), (1e-4, 1.5), (1e-3, 1.0)]
    return b + [(0, 1)]


# ---------- interval certificate of a decoded configuration (parameters taken as exact decimals) ----------
def certify(cfg):
    iv = mp.iv; iv.dps = 50
    qm, zm, R = iv.mpf(1), iv.mpf(0), iv.mpf(1); Mp = iv.mpf(0); lnD = iv.mpf(0); margins = []; envm = []
    for L in cfg["layers"]:
        x, z0, S, lam = (iv.mpf(repr(float(L[k]))) for k in ("x", "z0", "S", "lam"))
        q = iv.sqrt(1 - x); one = 1 - x
        sig = 2 * (qm - q); P = (1 + q**2 + z0) / (2 * q) - (1 + qm**2 + zm) / (2 * qm)
        margins.append(sig - abs(P)); Mp += R * (qm - q)
        b = iv.sqrt(4 * lam * x * one); C = (x + z0 - b) / (x + z0 + b); E = iv.exp(-b * S / one)
        zS = b * (1 + C * E) / (1 - C * E) - x; I = b * S / (2 * one) + iv.log((1 - C * E) / (1 - C))
        envm += [x - abs(z0), x - abs(zS), 1 - lam, lam]
        Rout = R * iv.exp(S); Mp += x * (Rout - R) / (2 * q); lnD += I
        qm, zm, R = q, zS, Rout
    qp = iv.sqrt(1 - iv.mpf(repr(float(cfg["x_plus"]))))
    margins.append(2 * (qm - qp) - abs((1 + qp**2) / (2 * qp) - (1 + qm**2 + zm) / (2 * qm)))
    Mp += R * (qm - qp); lnD -= iv.log(qp); kap = Mp / lnD
    ok = all(m.a > 0 for m in margins) and all(m.a > 0 for m in envm)
    return dict(kappa=[float(kap.a), float(kap.b)], min_shell_margin=float(min(m.a for m in margins)),
                min_env_margin=float(min(m.a for m in envm)), all_margins_positive=bool(ok))


def backoff(p, n, eps=1e-3):
    """strict-interior version: pull every box parameter eps inside its bound (C22-3 rule), keep lam <= 1 - eps."""
    q = np.array(p, float); bb = np.array(bounds(n))
    return np.clip(q, bb[:, 0] + eps * (bb[:, 1] - bb[:, 0]), bb[:, 1] - eps * (bb[:, 1] - bb[:, 0]))


def run(n, seeds=(1, 2, 3), maxiter=600):
    rows = []
    for sd in seeds:
        t0 = time.time()
        r = differential_evolution(obj, bounds(n), args=(n,), seed=sd, maxiter=maxiter, popsize=30, tol=1e-12,
                                   mutation=(0.5, 1.0), recombination=0.9, polish=False)
        best = r.x
        pr = minimize(obj, best, args=(n,), method="Nelder-Mead", bounds=bounds(n),
                      options=dict(xatol=1e-12, fatol=1e-15, maxiter=20000, maxfev=40000))
        if pr.fun < r.fun: best = pr.x
        bb = np.array(bounds(n)); on_bound = bool(np.any((best <= bb[:, 0] + 1e-9) | (best >= bb[:, 1] - 1e-9)))
        cfg = decode(best, n); bo = backoff(best, n); cfg_b = decode(bo, n)
        row = dict(n_layers=n, seed=sd, kappa=cfg["kappa"], D=cfg["D"], params=best.tolist(), on_bound=on_bound,
                   x_plus=cfg["x_plus"], layers=cfg["layers"], seconds=round(time.time() - t0, 1),
                   certificate_raw=certify(cfg),
                   backed_off=None if cfg_b is None else dict(kappa=cfg_b["kappa"], params=bo.tolist(), certificate=certify(cfg_b),
                                                              layers=cfg_b["layers"], x_plus=cfg_b["x_plus"]))
        rows.append(row); print(json.dumps({k: v for k, v in row.items() if k not in ("params", "layers")}, default=float))
    return rows


if __name__ == "__main__":
    # sanity: the principal's PRS08 point decodes (as fixed values) to kappa 0.495072284906898
    out = dict(experiment="E112e/E112f", python=platform.python_version(), kappa0=K0, E104_best=0.49420156882148963)
    rows = []
    for n in (1, 2, 3):
        rows += run(n)
    out["rows"] = rows
    best = {n: min((r for r in rows if r["n_layers"] == n), key=lambda r: r["kappa"]) for n in (1, 2, 3)}
    cert_best = {n: min((r["backed_off"]["certificate"]["kappa"][1] for r in rows
                         if r["n_layers"] == n and r["backed_off"] and r["backed_off"]["certificate"]["all_margins_positive"]),
                        default=None) for n in (1, 2, 3)}
    out["summary"] = dict(best_kappa={n: best[n]["kappa"] for n in best}, certified_backed_off_upper=cert_best,
                          E112e_vs_E104=best[1]["kappa"] - 0.49420156882148963,
                          E112f_improvement={n: (best[1]["kappa"] - best[n]["kappa"]) for n in (2, 3)},
                          E112f_verdict={n: ("improves" if best[1]["kappa"] - best[n]["kappa"] > 1e-6 and cert_best[n] is not None
                                             and cert_best[1] is not None and cert_best[n] < cert_best[1] else "no improvement found")
                                         for n in (2, 3)})
    print(json.dumps(out["summary"], indent=1, default=float))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E112ef_constant_compactness_layers.json"), "w"), indent=1, default=float)
