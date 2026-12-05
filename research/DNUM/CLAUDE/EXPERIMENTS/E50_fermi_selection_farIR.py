"""
CLAUDE-DNUM E50 — Directive 16 item 8: E43 extended with survey selection functions, far-IR channels and cold waste heat.

Changes relative to E43 (same parameter definitions otherwise):
  logTw     extended to [log 3, log 3000] K (cold waste heat); radiator-area cost NOT imposed (reported separately).
  Bands     MIR 3-25 um (WISE-like), FIR 60-500 um (IRAS/Herschel/Planck-like), SUBMM 500-1000 um.
  Galaxy surveys (N_gal = 1e5, L_gal = 1e37 W): flagged if summed technological band luminosity exceeds eps_b * h_b * L_gal,
     host band fractions h_MIR = 0.05, h_FIR = 0.30, h_SUBMM = 0.01 (normal star-forming galaxy; ASSUMPTION).
     eps_MIR ~ log-U[0.01, 0.85] (as E43); eps_FIR ~ log-U[0.1, 0.85]; attribution p_att (MIR) U[0.1, 1],
     p_att_FIR U[0.01, 0.3] (far-IR excesses are routinely attributed to star formation/cold dust).
  Milky Way objects: civilisations placed in an exponential disc (scale length 2.6 kpc, Sun at 8.2 kpc, scale height
     0.3 kpc); detectable if band nu L_nu ~ e_b P_vis / ln(lambda2/lambda1) exceeds 4 pi d^2 F_lim, with all-sky limits
     nuF_nu(MIR, 22 um, ~6 mJy) = 8e-16 W m^-2, nuF_nu(FIR, 60 um, ~0.5 Jy) = 2.5e-14 W m^-2, SUBMM (Planck-like, 1 Jy at
     850 um) = 3.5e-15 W m^-2 (order-of-magnitude survey limits; ASSUMPTIONS).
  Prior sets: E43 baseline ranges with extended Tw; cold-only Tw [3, 30] K; MIR surveys only vs MIR+FIR+SUBMM.
Discrimination matrix: four named hypotheses (capture, camouflage, spectral transformation to cold Tw, low power) at fixed
representative parameters -> expected attributed detections per channel; plus the observations named for each.
Output: DATA/E50_fermi_selection_farIR.json
"""
import json, os, platform
import numpy as np
from scipy.stats import poisson

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
h, c, kB = 6.62607015e-34, 2.99792458e8, 1.380649e-23
out = dict(experiment="E50", python=platform.python_version())
BANDS = dict(MIR=(3e-6, 25e-6), FIR=(60e-6, 500e-6), SUBMM=(500e-6, 1000e-6))
HOST = dict(MIR=0.05, FIR=0.30, SUBMM=0.01)
FLIM = dict(MIR=8e-16, FIR=2.5e-14, SUBMM=3.5e-15)
def band_fraction(T, l1, l2):
    lam = np.geomspace(1e-7, 1e-1, 4000)
    x = np.minimum(h * c / (lam[None, :] * kB * T[:, None]), 700)
    B = 1 / (lam[None, :]**5 * np.expm1(x))
    tot = np.trapezoid(B, lam, axis=1); m = (lam >= l1) & (lam <= l2)
    return np.trapezoid(B[:, m], lam[m], axis=1) / tot
Tg = np.geomspace(3, 3000, 400)
EB = {b: band_fraction(Tg, *lim) for b, lim in BANDS.items()}
out["band_fraction_check"] = {b: dict(T300=float(np.interp(300, Tg, EB[b])), T30=float(np.interp(30, Tg, EB[b])),
                                      T5=float(np.interp(5, Tg, EB[b]))) for b in BANDS}
# distance distribution from the Sun (Monte Carlo CDF)
rng0 = np.random.default_rng(2)
R = rng0.gamma(2, 2.6, 400000); ph = rng0.uniform(0, 2 * np.pi, R.size); z = rng0.laplace(0, 0.3, R.size)
d = np.sqrt((R * np.cos(ph) - 8.2)**2 + (R * np.sin(ph))**2 + z**2) * 3.0857e19
dsort = np.sort(d)
def p_within(dmax): return np.searchsorted(dsort, dmax) / dsort.size

RANGES = dict(logN=(-6, 6), logP=(15, 37), f_ad=(0, 1), logD=(0, np.log10(43)), c_cap=(0, 0.5),
              logTw=(np.log10(3), np.log10(3000)), f_camo=(0, 0.3), logeps=(np.log10(0.01), np.log10(0.85)),
              logeps_FIR=(np.log10(0.1), np.log10(0.85)), p_att=(0.1, 1.0), p_att_FIR=(0.01, 0.3))
def expected(s, channels, Ngal=1e5, Lgal=1e37):
    N = 10**s["logN"]; P = 10**s["logP"]; D = 10**s["logD"]; Tw = 10**s["logTw"]
    Ptot = P * ((1 - s["f_ad"]) + s["f_ad"] * (1 - s["c_cap"]) / D**2)
    tot = np.zeros_like(N); per = {}
    for b in channels:
        eb = np.interp(Tw, Tg, EB[b]); Pv = Ptot * eb
        eps = 10**(s["logeps"] if b == "MIR" else s["logeps_FIR"])
        patt = s["p_att"] if b == "MIR" else s["p_att_FIR"]
        peff = patt * (1 - s["f_camo"])
        kmin = np.minimum(np.ceil(eps * HOST[b] * Lgal / np.maximum(Pv, 1e-300)), 1e18)
        n1 = Ngal * poisson.sf(kmin - 1, N) * peff
        lnu = Pv / np.log(BANDS[b][1] / BANDS[b][0])
        dmax = np.sqrt(lnu / (4 * np.pi * FLIM[b]))
        n2 = N * p_within(dmax) * peff
        per[b] = n1 + n2; tot = tot + n1 + n2
    return tot, per
def analyse(ranges, channels, n=200000, seed=1):
    rng = np.random.default_rng(seed)
    s = {k: rng.uniform(a, b, n) for k, (a, b) in ranges.items()}
    Nexp, per = expected(s, channels)
    w = np.exp(-np.minimum(Nexp, 700)); excl = 1 - w.mean(); w = w / w.sum()
    res = dict(fraction_prior_excluded=float(excl))
    for k in ["logN", "logP", "logTw", "f_ad", "c_cap", "f_camo"]:
        a, b = ranges[k]; edges = np.linspace(a, b, 21)
        hp, _ = np.histogram(s[k], edges); hq, _ = np.histogram(s[k], edges, weights=w)
        hp = hp / hp.sum(); hq = hq / max(hq.sum(), 1e-300)
        res[f"KL_{k}"] = float(np.sum(np.where(hq > 0, hq * np.log(hq / hp), 0)))
    hi = (s["logN"] > 2) & (s["logP"] > 30)
    res["hiNP_prior"] = float(hi.mean()); res["hiNP_post"] = float(w[hi].sum())
    surv = np.exp(-np.minimum(Nexp, 700)) > 0.5
    res["hiNP_survival"] = float(surv[hi].mean())
    res["hiNP_survivor_median_logTw"] = float(np.median(s["logTw"][hi & surv])) if (hi & surv).any() else None
    # which channel does the excluding: share of excluded hiNP samples whose dominant channel is b
    if hi.any():
        dom = np.argmax(np.vstack([per[b][hi] for b in channels]), axis=0)
        res["hiNP_dominant_channel_share"] = {b: float(np.mean(dom == i)) for i, b in enumerate(channels)}
    return res
runs = {}
cold = dict(RANGES); cold["logTw"] = (np.log10(3), np.log10(30))
warm = dict(RANGES); warm["logTw"] = (np.log10(30), np.log10(3000))
for name, rg, ch in [("MIR only, Tw 3-3000 K", RANGES, ["MIR"]),
                     ("MIR+FIR+SUBMM, Tw 3-3000 K", RANGES, ["MIR", "FIR", "SUBMM"]),
                     ("MIR only, Tw 30-3000 K (E43-like)", warm, ["MIR"]),
                     ("MIR only, cold Tw 3-30 K", cold, ["MIR"]),
                     ("MIR+FIR+SUBMM, cold Tw 3-30 K", cold, ["MIR", "FIR", "SUBMM"])]:
    runs[name] = analyse(rg, ch); print(name, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in runs[name].items()}, flush=True)
out["runs"] = runs
# ---------------- discrimination matrix
base = dict(logN=np.array([2.0]), logP=np.array([30.0]), f_ad=np.array([0.0]), logD=np.array([0.0]), c_cap=np.array([0.0]),
            logTw=np.array([np.log10(300)]), f_camo=np.array([0.0]), logeps=np.array([np.log10(0.1)]),
            logeps_FIR=np.array([np.log10(0.3)]), p_att=np.array([0.5]), p_att_FIR=np.array([0.1]))
hyp = {"none (reference, 1e30 W, 300 K)": {}, "capture (f_ad=1, c_cap=0.99)": dict(f_ad=1.0, c_cap=0.99),
       "camouflage (f_camo=0.9)": dict(f_camo=0.9), "spectral transformation (Tw=10 K)": dict(logTw=1.0),
       "spectral transformation (Tw=30 K)": dict(logTw=np.log10(30)), "low power (1e25 W)": dict(logP=25.0),
       "temporal differentiation (D=43, f_ad=1)": dict(f_ad=1.0, logD=np.log10(43))}
M = {}
for hname, mod in hyp.items():
    s = {k: v.copy() for k, v in base.items()}
    for k, v in mod.items(): s[k] = np.array([v])
    _, per = expected(s, ["MIR", "FIR", "SUBMM"])
    M[hname] = {b: float(per[b][0]) for b in per}
out["discrimination_matrix_expected_attributed_detections"] = M
out["named_observations"] = {
    "capture": "Same nucleus: missing waste heat relative to an energy budget inferred independently (e.g. accretion "
               "rate from X-ray/radio, Bondi rate) — needs physical models of the host; event-horizon-scale imaging (EHT/ngEHT) "
               "of ring brightness asymmetries; LISA/PTA for mass flows (E41).",
    "camouflage": "Polarisation and variability decomposition of nuclear IR (VLT/GRAVITY+, JWST/MIRI time series, ALMA "
                  "polarimetry), reverberation lags of AGN tori (non-responding IR fraction), silicate/PAH feature-to-"
                  "continuum ratios (JWST/MIRI MRS) — E45 shows which hosts permit this.",
    "spectral transformation (cold)": "Far-IR/sub-mm excess without matching gas/dust tracers (CO, [CII] with ALMA; dust "
                                      "mass from submm slope); Planck/Herschel all-sky and pointed catalogues; future "
                                      "far-IR missions. Below ~10 K the signal merges with the CMB and needs CMB-foreground "
                                      "techniques.",
    "low power": "No signature beyond survey limits: only targeted deep observations of nearby candidates constrain it.",
}
json.dump(out, open(os.path.join(ROOT, "DATA", "E50_fermi_selection_farIR.json"), "w"), indent=1, default=float)
print(out["band_fraction_check"]); [print(k, {b: f"{v:.3g}" for b, v in x.items()}) for k, x in M.items()]
