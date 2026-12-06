"""
CLAUDE-DNUM E45 — Directive 16 item 1: does combining channels break the spectral degeneracy of E38?

Synthetic injection–recovery with physically constrained natural models (bounded parameters) in five environments, and an
Asimov (noise-free) likelihood-ratio test: inject a technological blackbody of temperature Tw carrying a fraction f of the
natural 1 um - 1 mm luminosity; fit the data with natural-only models; Delta chi^2 = chi^2_min(f = 0). The 5-sigma-equivalent
threshold f_5 solves Delta chi^2 = 25 (one extra parameter). Channels per band j (14 bands, 1 um - 1 mm):
  S  total flux                       sigma = 2 % of S_j (calibration/model floor, as E38)
  P  polarised flux (tech unpolarised) sigma = 0.5 % of S_j
  V  flux that responds to a driver / varies coherently (tech steady) sigma = 2 % of S_j
  C  unresolved-core flux (interferometric core fraction; tech compact)   sigma = 3 % of S_j
Natural models (ASSUMPTIONS; bounds stated in code):
  RIAF   self-absorbed synchrotron bump, nu_pk 100 GHz-1 THz; P(nu), V(nu) linear in log nu with free level and slope;
         all emission compact (C channel uninformative).
  MAD    same SED family, priors of strongly polarised, strongly variable flow (P0 0.1-0.4, V0 0.3-1).
  AGN    multicolour disc (nu^(4/3) e^(-nu/nu_max)) + hot (600-1500 K) and warm (100-400 K) modified blackbodies (beta 1-2);
         per-component polarisation 0-3 %, responding fractions (disc 0.5-1, hot 0.3-1, warm 0-1), core fractions
         (disc 1, hot 0-1, warm 0-0.5).
  DUSTY  cold (15-60 K) + warm (60-300 K) + hot (300-1000 K) modified blackbodies, pol 0-3 %, responding 0-0.2, core 0-1.
  SEDD   (super-Eddington) photosphere blackbody 1e4-1e5 K + reprocessed MBBs (300-1500 K, 30-300 K), pol 0-2 %,
         responding 0.2-1, core hot 0-1, cold 0-0.3.
Each environment is run for 3 random "true" natural parameter draws; median and range of f_5 reported, for Tw = 150, 300,
3000 K and for channel sets S, S+P, S+V, S+C, S+P+V+C.
Output: DATA/E45_multichannel_identifiability.json
"""
import json, os, platform
import numpy as np
from scipy.optimize import least_squares, brentq

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
h, c, kB = 6.62607015e-34, 2.99792458e8, 1.380649e-23
lam = np.geomspace(1e-6, 1e-3, 14); nu = c / lam
out = dict(experiment="E45", python=platform.python_version(), bands_um=list(lam * 1e6))

def bb_nuLnu(T, beta=0.0):
    x = np.minimum(h * nu / (kB * T), 700)
    y = nu**(4 + beta) / np.expm1(x)
    return y / np.trapezoid(y[::-1] / nu[::-1], nu[::-1]) if False else y
def norm(y):  # normalise to unit sum of nuLnu over bands (proxy for band-integrated luminosity, log-spaced bands)
    s = y.sum(); return y / s if s > 0 else y
def lin_log(level, slope, ref):
    return np.clip(level + slope * np.log10(nu / ref), 0, 1)

def synch(p):
    A, lpk, k1, k2 = p[:4]; x = nu / 10**lpk
    return A * x**k1 / (1 + x**(k1 + k2))
def model(env, p):
    """returns S, P, V, C arrays (natural only)"""
    if env in ("RIAF", "MAD"):
        S = synch(p); lpk = p[1]
        P = lin_log(p[4], p[5], 10**lpk) * S; V = lin_log(p[6], p[7], 10**lpk) * S; C = S.copy()
        return S, P, V, C
    if env == "AGN":
        Ad, lnm, Ah, Th, Aw, Tw_, beta, pd, ph, pw, vd, vh, vw, kh, kw = p
        d = Ad * norm(nu**(4 / 3) * np.exp(-nu / 10**lnm) + 1e-300)
        hd = Ah * norm(bb_nuLnu(Th, beta)); wd = Aw * norm(bb_nuLnu(Tw_, beta))
        S = d + hd + wd
        return S, pd * d + ph * hd + pw * wd, vd * d + vh * hd + vw * wd, d + kh * hd + kw * wd
    if env == "DUSTY":
        A1, T1, A2, T2, A3, T3, beta, pp, vv, kc = p
        comps = [A1 * norm(bb_nuLnu(T1, beta)), A2 * norm(bb_nuLnu(T2, beta)), A3 * norm(bb_nuLnu(T3, beta))]
        S = sum(comps)
        return S, pp * S, vv * S, kc * comps[2] + 0.0 * S
    if env == "SEDD":
        Ap, Tp, Ah, Th, Ac, Tc, beta, pp, vv, kh, kc = p
        ph_ = Ap * norm(bb_nuLnu(Tp)); hd = Ah * norm(bb_nuLnu(Th, beta)); cd = Ac * norm(bb_nuLnu(Tc, beta))
        S = ph_ + hd + cd
        return S, pp * S, vv * (ph_ + hd) + 0.2 * vv * cd, ph_ + kh * hd + kc * cd
BOUNDS = {
    "RIAF": [(0.1, 10), (11, 12), (1, 2.5), (0.2, 1.5), (0, 0.4), (-0.1, 0.3), (0, 1), (0, 0.5)],
    "MAD":  [(0.1, 10), (11, 12), (1, 2.5), (0.2, 1.5), (0.1, 0.4), (-0.1, 0.3), (0.3, 1), (0, 0.5)],
    "AGN":  [(0, 10), (15, 15.5), (0, 10), (600, 1500), (0, 10), (100, 400), (1, 2), (0, 0.02), (0, 0.03), (0, 0.03),
             (0.5, 1), (0.3, 1), (0, 1), (0, 1), (0, 0.5)],
    "DUSTY": [(0, 10), (15, 60), (0, 10), (60, 300), (0, 10), (300, 1000), (1, 2), (0, 0.03), (0, 0.2), (0, 1)],
    "SEDD": [(0, 10), (1e4, 1e5), (0, 10), (300, 1500), (0, 10), (30, 300), (1, 2), (0, 0.02), (0.2, 1), (0, 1), (0, 0.3)],
}
SIG = dict(S=0.02, P=0.005, V=0.02, C=0.03)
SETS = {"S": "S", "S+P": "SP", "S+V": "SV", "S+C": "SC", "S+P+V+C": "SPVC"}

def data(env, p, f, Tw):
    S, P, V, C = model(env, p)
    T = f * S.sum() * norm(bb_nuLnu(Tw))
    return S + T, P, V, C + T, S + T
def chi2_nat(env, obs, chans, p0s):
    S_obs, P_obs, V_obs, C_obs, Sref = obs
    lo = np.array([b[0] for b in BOUNDS[env]]); hi = np.array([b[1] for b in BOUNDS[env]])
    def res(p):
        S, P, V, C = model(env, p)
        r = [(S - S_obs) / (SIG["S"] * Sref)]
        if "P" in chans: r.append((P - P_obs) / (SIG["P"] * Sref))
        if "V" in chans: r.append((V - V_obs) / (SIG["V"] * Sref))
        if "C" in chans: r.append((C - C_obs) / (SIG["C"] * Sref))
        return np.concatenate(r)
    best = np.inf
    for p0 in p0s:
        try:
            r = least_squares(res, np.clip(p0, lo + 1e-9, hi - 1e-9), bounds=(lo, hi), x_scale="jac", max_nfev=250)
            best = min(best, 2 * r.cost)
        except Exception:
            pass
    return best
def f5(env, p_true, Tw, chans, rng):
    lo = np.array([b[0] for b in BOUNDS[env]]); hi = np.array([b[1] for b in BOUNDS[env]])
    starts = [p_true] + [lo + (hi - lo) * rng.random(len(lo)) for _ in range(3)]
    g = lambda lf: chi2_nat(env, data(env, p_true, 10**lf, Tw), chans, starts) - 25
    a, b = -4.0, 0.5
    ga, gb = g(a), g(b)
    if ga > 0: return 10**a
    if gb < 0: return np.inf
    for _ in range(10):
        m = 0.5 * (a + b); gm = g(m)
        if gm > 0: b = m
        else: a = m
    return 10**b
def task(args):
    env, Tw, sname, chans, k = args
    rng = np.random.default_rng(1000 + k)
    lo = np.array([b[0] for b in BOUNDS[env]]); hi = np.array([b[1] for b in BOUNDS[env]])
    trng = np.random.default_rng(sum(map(ord, env)))   # same truths for every Tw and channel set
    truths = [lo + (hi - lo) * (0.2 + 0.6 * trng.random(len(lo))) for _ in range(3)]
    vals = [f5(env, t, Tw, chans, rng) for t in truths]
    return f"{env}|Tw={Tw:g}|{sname}", dict(f5_median=float(np.median(vals)), f5_min=float(np.min(vals)),
                                           f5_max=float(np.max(vals)), f5_all=[float(v) for v in vals])
if __name__ == "__main__":
    from multiprocessing import Pool
    jobs = [(env, Tw, sname, chans, k) for k, (env, Tw, (sname, chans)) in enumerate(
        (e, t, sc) for e in BOUNDS for t in [150.0, 300.0, 3000.0] for sc in SETS.items())]
    with Pool(int(os.environ.get("NPROC", "4"))) as pool:
        res = dict(pool.map(task, jobs))
    for k, v in res.items(): print(k, [f"{x:.3g}" for x in v["f5_all"]])
    out["results"] = res
    out["notes"] = ("f5 = injected technological fraction of the natural 1 um-1 mm luminosity at which a natural-only fit is "
                    "worse by Delta chi^2 = 25 (Asimov). inf = not reached by f = 3.2 (undetectable within the family). "
                    "Thresholds assume the natural family is correct; misspecified natural models are not tested here.")
    json.dump(out, open(os.path.join(ROOT, "DATA", "E45_multichannel_identifiability.json"), "w"), indent=1, default=float)
