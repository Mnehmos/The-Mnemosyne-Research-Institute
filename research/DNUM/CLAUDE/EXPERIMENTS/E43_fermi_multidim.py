"""
CLAUDE-DNUM E43 — Directive 15 item 9: multidimensional Fermi population model with sensitivity and identifiability.

Per-sample parameters (prior ranges are ASSUMPTIONS, varied in robustness runs):
  logN    mean number of active civilisations per galaxy (emergence x longevity)        [-6, 6]
  logP    local power per civilisation, W                                              [15, 37]
  f_ad    fraction adopting gravitational infrastructure                               U[0, 1]
  logD    clock ratio of adopters (temporal differentiation; <= 43 without energy cost) [0, log10 43]
  c_cap   waste-heat fraction captured by the hole (adopters)                          U[0, 0.5]
  logTw   waste-heat temperature, K (spectral transformation)                          [log 30, log 3000]
  f_camo  fraction whose excess sits in hostile (camouflaging) nuclei                  U[0, 0.3]
  logeps  galaxy-survey threshold: excess / host luminosity                            [log 0.01, log 0.85]
  p_att   probability a detected anomaly is attributed to technology                   U[0.1, 1]
Externally visible waste heat per civilisation (band-weighted):
  P_vis = P * e_band(Tw) * [(1 - f_ad) + f_ad (1 - c_cap) / D^2]          (redshift: local power appears as P/D^2)
Attribution: p_eff = p_att * (1 - f_camo)   (camouflaged excesses are not attributable; E38)
Observables (silence = zero attributed detections):
  galaxy survey: N_gal = 1e5 galaxies, L_gal = 1e37 W; a galaxy is flagged if Poisson(N) civilisations jointly exceed
                 eps * L_gal;  N_exp1 = N_gal * Pr[k >= k_min] * p_eff
  Milky Way individual objects: threshold P_ind = 1e27 W (all-sky); N_exp2 = N * 1[P_vis >= P_ind] * p_eff
Posterior weight exp(-(N_exp1 + N_exp2)). Outputs: prior vs posterior quantiles, KL divergence per parameter (histogram),
first-order variance-based sensitivity of log10 N_exp, and robustness of named conclusions under alternative priors.
Output: DATA/E43_fermi_multidim.json
"""
import json, os, platform
import numpy as np
from scipy.stats import poisson

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
h, c, kB, sig = 6.62607015e-34, 2.99792458e8, 1.380649e-23, 5.670374e-8
out = dict(experiment="E43", python=platform.python_version(), numpy=np.__version__)

def band_fraction(T, l1=3e-6, l2=25e-6):
    lam = np.geomspace(1e-7, 1e-2, 3000)
    x = np.minimum(h * c / (lam[None, :] * kB * T[:, None]), 700)
    B = 1 / (lam[None, :]**5 * np.expm1(x))
    tot = np.trapezoid(B, lam, axis=1); m = (lam >= l1) & (lam <= l2)
    return np.trapezoid(B[:, m], lam[m], axis=1) / tot
Tg = np.geomspace(30, 3000, 400); eb_g = band_fraction(Tg)

RANGES = dict(logN=(-6, 6), logP=(15, 37), f_ad=(0, 1), logD=(0, np.log10(43)), c_cap=(0, 0.5),
              logTw=(np.log10(30), np.log10(3000)), f_camo=(0, 0.3), logeps=(np.log10(0.01), np.log10(0.85)),
              p_att=(0.1, 1.0))

def sample(n, rng, ranges):
    return {k: rng.uniform(a, b, n) for k, (a, b) in ranges.items()}

def expected(s, Ngal=1e5, Lgal=1e37, Pind=1e27):
    N = 10**s["logN"]; P = 10**s["logP"]; D = 10**s["logD"]; Tw = 10**s["logTw"]
    eb = np.interp(Tw, Tg, eb_g)
    Pvis = P * eb * ((1 - s["f_ad"]) + s["f_ad"] * (1 - s["c_cap"]) / D**2)
    peff = s["p_att"] * (1 - s["f_camo"])
    kmin = np.ceil(10**s["logeps"] * Lgal * eb / np.maximum(Pvis, 1e-300))   # host compared in the same band (approx.)
    kmin = np.minimum(kmin, 1e18)
    pr = poisson.sf(kmin - 1, N)
    n1 = Ngal * pr * peff
    n2 = N * (Pvis >= Pind) * peff
    return n1 + n2

def analyse(ranges, n=400000, seed=1):
    rng = np.random.default_rng(seed)
    s = sample(n, rng, ranges)
    Nexp = expected(s)
    w = np.exp(-np.minimum(Nexp, 700)); w /= w.sum()
    res = dict(fraction_prior_excluded=float(1 - np.mean(np.exp(-np.minimum(Nexp, 700)))))
    params = {}
    Y = np.log10(Nexp + 1e-30)
    for k, (a, b) in ranges.items():
        x = s[k]; edges = np.linspace(a, b, 21)
        hp, _ = np.histogram(x, edges); hq, _ = np.histogram(x, edges, weights=w)
        hp = hp / hp.sum(); hq = hq / max(hq.sum(), 1e-300)
        kl = float(np.sum(np.where(hq > 0, hq * np.log(hq / hp), 0)))
        idx = np.argsort(x); cw = np.cumsum(w[idx])
        q = {f"post_q{int(p*100)}": float(x[idx][np.searchsorted(cw, p)]) for p in [0.05, 0.5, 0.95]}
        # first-order sensitivity: Var(E[Y|bin]) / Var(Y)
        b_idx = np.clip(np.digitize(x, edges) - 1, 0, 19)
        means = np.array([Y[b_idx == j].mean() for j in range(20)])
        S1 = float(np.var(means) / np.var(Y))
        params[k] = dict(KL_post_vs_prior=kl, S1_log10Nexp=S1, **q)
    res["params"] = params
    # named conclusions
    hiNP = (s["logN"] > 2) & (s["logP"] > 30)
    res["C1_posterior_mass_logN>2_and_logP>30"] = float(w[hiNP].sum())
    res["C1_prior_mass"] = float(hiNP.mean())
    unconc = hiNP & (s["f_ad"] < 0.5) & (s["f_camo"] < 0.1)
    res["C1b_posterior_mass_unconcealed_corner"] = float(w[unconc].sum()); res["C1b_prior_mass"] = float(unconc.mean())
    # C3: does maximal concealment rescue the high corner? fraction of the hiNP prior mass that survives (weight>0.5)
    surv = np.exp(-np.minimum(Nexp, 700)) > 0.5
    res["C3_hiNP_survival_fraction"] = float(surv[hiNP].mean())
    res["C3_hiNP_survivors_median_f_ad"] = float(np.median(s["f_ad"][hiNP & surv])) if (hiNP & surv).any() else None
    res["C3_hiNP_survivors_median_logTw"] = float(np.median(s["logTw"][hiNP & surv])) if (hiNP & surv).any() else None
    res["C3_hiNP_survivors_median_logD"] = float(np.median(s["logD"][hiNP & surv])) if (hiNP & surv).any() else None
    return res

runs = {"baseline": RANGES}
alt = dict(RANGES); alt["logP"] = (15, 33); runs["power capped at 1e33 W"] = alt
alt2 = dict(RANGES); alt2["c_cap"] = (0, 0.99); alt2["f_camo"] = (0, 0.9); runs["generous concealment"] = alt2
alt3 = dict(RANGES); alt3["logeps"] = (np.log10(0.5), np.log10(0.85)); alt3["p_att"] = (0.1, 0.3); runs["weak surveys"] = alt3
alt4 = dict(RANGES); alt4["logD"] = (0, 4); runs["D up to 1e4 (Reiss & Feng)"] = alt4
alt5 = dict(RANGES); alt5["logP"] = (25, 31); runs["power near threshold (1e25-1e31 W)"] = alt5
alt6 = dict(alt5); alt6["logD"] = (0, 4); alt6["c_cap"] = (0, 0.99); alt6["f_camo"] = (0, 0.9); runs["near threshold + generous concealment"] = alt6
for name, rg in runs.items():
    out[name] = analyse(rg)
    print(name, "excluded", round(out[name]["fraction_prior_excluded"], 3), "C1 post/prior",
          round(out[name]["C1_posterior_mass_logN>2_and_logP>30"], 4), round(out[name]["C1_prior_mass"], 4),
          "survival", round(out[name]["C3_hiNP_survival_fraction"], 3), "surv med f_ad/logTw/logD",
          out[name]["C3_hiNP_survivors_median_f_ad"], out[name]["C3_hiNP_survivors_median_logTw"], out[name]["C3_hiNP_survivors_median_logD"])
    print("   ", {k: (round(v["KL_post_vs_prior"], 3), round(v["S1_log10Nexp"], 3)) for k, v in out[name]["params"].items()})
out["ranges"] = {k: {kk: list(vv) for kk, vv in r.items()} for k, r in runs.items()}
json.dump(out, open(os.path.join(ROOT, "DATA", "E43_fermi_multidim.json"), "w"), indent=1, default=float)
