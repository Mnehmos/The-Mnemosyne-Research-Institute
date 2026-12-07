"""
CLAUDE-DNUM E205 — continuous refinement of the E195 conditional mass windows (VO16 E205).

The CP32 windows (E195) were read off a 400-point logarithmic grid in mu spanning 1+1e-9 … 1e30 (≈13 points per decade,
steps ≈ 19 %), and only rho_c/rho_P ∈ {1, 1e-5, 1e-10, 1e-20, 1e-40} were scanned. CP32 then stated that both criteria
pass 'only at rho_P'. The principal reports, from continuous root finding, windows at rho_P and at 0.5 rho_P and passing
configurations at 0.41 rho_P. This experiment re-derives them with the UNCHANGED E195 budget function (imported).

Criteria (both heuristic, neither established; E193): L_req = f M c^2/dv_* <= L_P and Q = f M c^2 dv_*/hbar <= 1, f = 0.5,
dv_* = B/kappa_- (exact quartic geometry). Identity: (L/L_P) Q = f^2 (M/m_P)^2.
PRE-REGISTERED (written before the first run):
 E205a  continuous roots reproduce the principal: rho_P: M/m_P ∈ [0.633182, 1.175043]; 0.5 rho_P: [1.263911, 1.764227];
        0.41 rho_P, mu = 2.37: M/m_P = 1.968816, L/L_P = 0.985893, Q = 0.982925 (relative tolerance 1e-4 on each).
 E205b  for every rho_c scanned the admissible set in mu is ONE interval (the number of sign changes of each criterion along a
        dense 4000-point scan in ln(mu - 1) is at most one).
 E205c  there is a threshold rho_min > 0 (found by bisection on min_mu max(ln L/L_P, ln Q)) below which the admissible set is
        empty, with 0.3 rho_P < rho_min < 0.41 rho_P.
 E205d  REPORTED: dependence of rho_min and of the window on f ∈ {0.1, 0.25, 0.5, 1}.
 E205e  the identity (L/L_P) Q = f^2 (M/m_P)^2 holds at every root to 1e-12.
Withdrawal rule (VO16): if E205a holds, the CP32 statement 'both criteria pass only at rho_c = rho_P' (CL-221) is withdrawn.
Output: DATA/E205_mass_window_refinement.json
"""
import json, os, math, sys
import numpy as np
from scipy.optimize import brentq, minimize_scalar

sys.path.insert(0, os.path.dirname(__file__))
import E193_196_exact_extremality as X

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
rhoP, LP, mP, hbar, c = X.rhoP, X.LP, X.mP, X.hbar, X.c


def crit(mu, rho_frac, f=0.5):
    bd = X.budget(mu, rho_frac * rhoP)
    E = f * bd["M_kg"] * c**2
    return math.log(E / bd["dv_star_s"] / LP), math.log(E * bd["dv_star_s"] / hbar), bd["M_kg"] / mP


def window(rho_frac, f=0.5, n=4000, lo=1e-9, hi=1e4):
    """returns roots in mu where each criterion changes sign, from a dense scan in ln(mu-1) refined by brentq."""
    e = np.geomspace(lo, hi, n)
    vals = np.array([crit(1 + x, rho_frac, f)[:2] for x in e])
    out = {}
    for j, name in enumerate(("L", "Q")):
        s = np.sign(vals[:, j]); idx = np.where(np.diff(s) != 0)[0]
        roots = [1 + math.exp(brentq(lambda le: crit(1 + math.exp(le), rho_frac, f)[j], math.log(e[i]), math.log(e[i + 1]),
                                     xtol=1e-14, rtol=1e-14)) for i in idx]
        out[name] = dict(roots=roots, ok_at_lo=bool(vals[0, j] <= 0), ok_at_hi=bool(vals[-1, j] <= 0), sign_changes=len(idx))
    # admissible mu interval (both <= 0)
    both = (vals[:, 0] <= 0) & (vals[:, 1] <= 0)
    if both.any():
        ii = np.where(both)[0]
        mu_lo = out["Q"]["roots"][0] if out["Q"]["roots"] and not out["Q"]["ok_at_lo"] else 1 + e[ii[0]]
        mu_hi = out["L"]["roots"][0] if out["L"]["roots"] and out["L"]["ok_at_lo"] else 1 + e[ii[-1]]
        Mext = X.M_ext_kg(rho_frac * rhoP) / mP
        out["both"] = dict(mu=[mu_lo, mu_hi], M_over_mP=[mu_lo * Mext, mu_hi * Mext], contiguous=bool(np.all(np.diff(ii) == 1)))
    else:
        out["both"] = None
    return out


def margin(rho_frac, f=0.5):
    """min over mu of max(ln L/L_P, ln Q): negative iff an admissible configuration exists."""
    r = minimize_scalar(lambda le: max(crit(1 + math.exp(le), rho_frac, f)[:2]), bounds=(math.log(1e-6), math.log(50)),
                        method="bounded", options=dict(xatol=1e-12))
    return r.fun, 1 + math.exp(r.x)


def rho_min(f=0.5):
    lo, hi = 1e-3, 1.0
    if margin(hi, f)[0] > 0:
        return None
    g = lambda lr: margin(math.exp(lr), f)[0]
    return math.exp(brentq(g, math.log(lo), math.log(hi), xtol=1e-12))


if __name__ == "__main__":
    out = dict(experiment="E205")
    rows = {}
    for rf in (1.0, 0.8, 0.6, 0.5, 0.45, 0.42, 0.41, 0.40, 0.38, 0.35, 0.3, 0.2, 0.1):
        w = window(rf); rows[str(rf)] = w
        print(rf, w["both"], w["L"]["sign_changes"], w["Q"]["sign_changes"], flush=True)
    out["windows"] = rows
    Lc, Qc, Mc = crit(2.37, 0.41)
    out["principal_point"] = dict(rho_over_rhoP=0.41, mu=2.37, M_over_mP=Mc, L_over_LP=math.exp(Lc), Q=math.exp(Qc))
    print("point", out["principal_point"])
    rmin = rho_min(); m0, mu0 = margin(rmin * (1 + 1e-9))
    out["rho_min"] = dict(f=0.5, rho_min_over_rhoP=rmin, mu_at_threshold=margin(rmin)[1],
                          M_over_mP_at_threshold=margin(rmin)[1] * X.M_ext_kg(rmin * rhoP) / mP)
    print("rho_min", out["rho_min"], flush=True)
    out["f_dependence"] = []
    for f in (0.1, 0.25, 0.5, 1.0):
        rm = rho_min(f)
        w1 = window(1.0, f)["both"]
        out["f_dependence"].append(dict(f=f, rho_min_over_rhoP=rm, window_at_rhoP_M_over_mP=w1["M_over_mP"] if w1 else None,
                                        identity_cap_M_over_mP=1 / f))
        print("f", f, rm, w1, flush=True)
    # identity at the roots
    errs = []
    for rf, w in rows.items():
        for name in ("L", "Q"):
            for mu in w[name]["roots"]:
                bd = X.budget(mu, float(rf) * rhoP); E = 0.5 * bd["M_kg"] * c**2
                L = E / bd["dv_star_s"] / LP; Q = E * bd["dv_star_s"] / hbar
                errs.append(abs(L * Q / (0.25 * (bd["M_kg"] / mP)**2) - 1))
    w1, w5 = rows["1.0"]["both"], rows["0.5"]["both"]; pp = out["principal_point"]
    rel = lambda a, b: abs(a / b - 1)
    v = dict(
        E205a=bool(rel(w1["M_over_mP"][0], 0.633182) < 1e-4 and rel(w1["M_over_mP"][1], 1.175043) < 1e-4
                   and rel(w5["M_over_mP"][0], 1.263911) < 1e-4 and rel(w5["M_over_mP"][1], 1.764227) < 1e-4
                   and rel(pp["M_over_mP"], 1.968816) < 1e-4 and rel(pp["L_over_LP"], 0.985893) < 1e-4 and rel(pp["Q"], 0.982925) < 1e-4),
        E205b=bool(all(w["L"]["sign_changes"] <= 1 and w["Q"]["sign_changes"] <= 1 and (w["both"] is None or w["both"]["contiguous"])
                       for w in rows.values())),
        E205c=bool(rmin is not None and 0.3 < rmin < 0.41),
        E205d_reported=True,
        E205e=bool(max(errs) < 1e-12))
    v["CL221_withdrawn"] = v["E205a"]
    out["verdict"] = v; out["identity_max_err"] = max(errs)
    print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E205_mass_window_refinement.json"), "w"), indent=1, default=float)
