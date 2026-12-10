"""
CLAUDE-DNUM E90 — industrial observability and technological attribution (Verification Order 04 item 7).

Architectures: E89 designs at matched output (P_u = 1e26 W, computation 1e25 W-equivalent). The three concealment mechanisms are
evaluated separately:
  A Physical capture: radiators around a natural host black hole (12 M_sun) at radius r; exact Schwarzschild shadow fraction for
    isotropic local emission (sin alpha = 3 sqrt3 (M/r) sqrt(1-2M/r)), redshift of the escaping fraction, and the radiator temperature
    the area 4 pi r^2 forces.
  B Spectral redistribution: band fractions of the escaping power (X-ray ... radio), WISE-like mid-IR share.
  C Environmental camouflage / attribution: each architecture's escaping SED is fitted with SYNTHETIC natural-source templates
    (stellar photospheres with energy-balanced circumstellar dust, embedded protostellar envelopes with temperature distributions,
    hot-dust/AGN-like distributions, quiescent X-ray binaries, synchrotron jets) by non-negative least squares under 10 % photometric
    errors in 14 bands; chi^2_red >> 1 = the SED is anomalous for every natural class considered. Variability and polarisation are
    tabulated as qualitative discriminants. 'Mimicry' designs spread the radiator power over a protostar-like temperature distribution;
    their extra radiator mass is the price of camouflage.
  D Detectability vs attribution: distance to which the W3 (12 um) flux exceeds 1 mJy, separately from the SED anomaly.
No real survey data are used (validation against WISE/Gaia/Herschel catalogues requires authorised access; see the missing-sources list).
Output: DATA/E90_industrial_observability_attribution.json
"""
import json, os, platform
import numpy as np
from scipy.optimize import nnls
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
h, c, kB, sig, G, Msun, Lsun, pc = 6.62607015e-34, 2.99792458e8, 1.380649e-23, 5.670374419e-8, 6.67430e-11, 1.98892e30, 3.828e26, 3.0857e16
out = dict(experiment="E90", python=platform.python_version())

# ---------------- A: physical capture
M = 12 * Msun; rg = G * M / c**2; P = 3e26
cap = []
for r_over in [3.0, 4.0, 6.0, 10.0, 30.0, 100.0, 1e3, 1e5, 2.4e5]:
    r = r_over * rg
    sa = min(1.0, 3 * np.sqrt(3) / r_over * np.sqrt(1 - 2 / r_over))
    # for r >= 3M the captured directions form an inward cone of half-angle alpha with sin(alpha) = sa
    alpha = np.arcsin(sa) if r_over >= 3 else np.pi / 2
    f_cap = (1 - np.cos(alpha)) / 2
    T = (P / (sig * 4 * np.pi * r**2))**0.25
    esc_inf = P * (1 - f_cap) * (1 - 2 / r_over)
    cap.append(dict(r_over_rg=r_over, r_m=r, captured_fraction=f_cap, radiator_T_K=T, T_at_infinity_K=T * np.sqrt(1 - 2 / r_over),
                    escaping_power_at_infinity_W=esc_inf, peak_wavelength_um=2898 / (T * np.sqrt(1 - 2 / r_over))))
out["A_physical_capture"] = dict(M_bh_Msun=12, P_W=P, rows=cap,
                                 note=("Capturing a large fraction of the waste heat needs radiators within a few r_g, which the required area forces to "
                                       "~1e5-1e6 K: the escaping remainder is EUV/soft-X-ray, resembling accretion emission. A 300 K radiator sphere "
                                       "(r ~ 2e9 m, ~1e5 r_g) captures ~1e-10."))

# ---------------- bands and spectra
bands = [("X 1 keV", 1.2398e-3), ("UV 0.15", 0.15), ("V 0.55", 0.55), ("J 1.25", 1.25), ("K 2.2", 2.2), ("W1 3.4", 3.4), ("W2 4.6", 4.6),
         ("W3 12", 12.0), ("W4 22", 22.0), ("70um", 70.0), ("160um", 160.0), ("350um", 350.0), ("850um", 850.0), ("1.4GHz", 2.14e5)]
lam = np.array([b[1] for b in bands]) * 1e-6; nu = c / lam
def nuLnu_bb(T, L=1.0):
    x = np.minimum(h * nu / (kB * T), 700)
    Bnu = 2 * h * nu**3 / c**2 / np.expm1(x)
    return L * np.pi * nu * Bnu / (sig * T**4)                    # nu L_nu per unit L
from scipy.special import gamma as _Gam, zeta as _zeta
def nuLnu_mbb(T, beta, L=1.0):
    # normalisation Int nu^(3+beta)/(e^{h nu/kT}-1) dnu = (kT/h)^(4+beta) Gamma(4+beta) zeta(4+beta)  (closed form)
    norm = (kB * T / h)**(4 + beta) * _Gam(4 + beta) * _zeta(4 + beta)
    x2 = np.minimum(h * nu / (kB * T), 700)
    return L * nu * (nu**(3 + beta) / np.expm1(x2)) / norm
def dist_T(Tin, Tout, gamma, beta=1.7, L=1.0):
    Ts = np.logspace(np.log10(Tout), np.log10(Tin), 40); w = Ts**gamma; w /= w.sum()
    return sum(wi * nuLnu_mbb(T, beta, L) for wi, T in zip(w, Ts))
def powerlaw(alpha, nu_lo, nu_hi, L=1.0):
    fine = np.logspace(np.log10(nu_lo), np.log10(nu_hi), 2000); s = fine**alpha; norm = np.trapezoid(s / fine, fine)
    y = np.where((nu >= nu_lo) & (nu <= nu_hi), nu**alpha / norm, 0.0)
    return L * y
def diskbb(kT_keV, L=1.0):
    return nuLnu_bb(kT_keV * 1.16045e7, L)

# ---------------- architecture SEDs (escaping)
def arch_sed(name, T_ind=300.0, T_c=300.0, mimic=False):
    P_u, P_c = 1e26, 1e25
    comps = []
    if name == "stellar swarm":
        Lstar = 4.0e26; Pused = 0.9 * Lstar
        conv_loss = Pused - (P_u + P_c) / 0.3 * 0.3     # placeholder for clarity
        comps += [nuLnu_bb(5800, 0.1 * Lstar)]           # 10 % of the star escapes un-intercepted
        heat = Pused                                     # everything intercepted ends as waste heat
        hot_leak = 0.0
    elif name == "fusion":
        heat = (P_u + P_c) / 0.4
    elif name == "accretion (ADAF host)":
        heat = (P_u + P_c) / 0.5; hot_leak = 0.05 * heat / 0.95
        comps += [powerlaw(0.3, 3e16, 3e19, hot_leak * 0.7), powerlaw(0.6, 1e9, 3e13, hot_leak * 0.3)]   # ADAF: hard X-ray + synchrotron
    elif name == "spin (MAD jet)":
        heat = (P_u + P_c) / 0.6; hot_leak = 0.05 * heat / 0.95
        comps += [powerlaw(0.5, 1e9, 3e19, hot_leak)]    # leaked jet power as synchrotron (polarised, variable)
    elif name == "hybrid users (beamed, 1 AU)":
        heat = (P_u + P_c) / 0.9
    if mimic:
        # radiators spread over a protostar-like distribution 20-1000 K (gamma = 1): emitted as near-blackbody panels
        Ts = np.logspace(np.log10(20), np.log10(1000), 40); w = Ts**1.0; w /= w.sum()
        comps += [sum(wi * nuLnu_bb(T, heat) for wi, T in zip(w, Ts))]
        area = sum(wi * heat / (0.9 * sig * T**4) for wi, T in zip(w, Ts))
        area_ref = heat / (0.9 * sig * T_ind**4)
        return sum(comps), dict(heat_W=heat, area_ratio_vs_single_T=area / area_ref)
    frac_c = P_c / heat
    comps += [nuLnu_bb(T_ind, heat * (1 - frac_c)), nuLnu_bb(T_c, heat * frac_c)]
    return sum(comps), dict(heat_W=heat)

# ---------------- natural source classes (synthetic, continuous parameters)
from scipy.optimize import minimize
LSUN = Lsun
def _ls(y, sd, cols):
    A = np.vstack(cols).T / sd[:, None]; sc = A.max(axis=0); sc[sc == 0] = 1
    coef, rn = nnls(A / sc, y / sd); return rn**2, coef / sc
def sig_(z, lo, hi): return lo + (hi - lo) / (1 + np.exp(-np.clip(z, -50, 50)))
JET = powerlaw(0.5, 1e9, 3e19); XPL = powerlaw(0.3, 3e16, 3e19)
CLASSES = {
  # name: (n_params, builder(params)->list of columns, constraint(coef)->bool, luminosity class [W] or None, context)
  "debris/circumstellar dust (L_d/L* <= 0.01)": (4, lambda q: [nuLnu_bb(sig_(q[0], 3000, 30000)) + 0.01 / (1 + np.exp(-q[3])) *
                                                              nuLnu_mbb(sig_(q[1], 20, 1500), sig_(q[2], 0, 2))], None, (1e25, 1e30), "main-sequence star"),
  "dust-enshrouded evolved star (OH/IR, post-AGB)": (4, lambda q: [nuLnu_bb(sig_(q[0], 2500, 4000)), nuLnu_mbb(sig_(q[1], 100, 1500), sig_(q[2], 1, 2))
                                                              + 0 * q[3]], None, (4e29, 4e31), "AGB/post-AGB (L >~ 1e3 L_sun)"),
  "embedded protostar envelope": (4, lambda q: [dist_T(sig_(q[0], 300, 1500), sig_(q[1], 10, 60), sig_(q[2], 0, 3), sig_(q[3], 1, 2))],
                                  None, (4e25, 4e31), "molecular cloud, outflows"),
  "background obscured AGN (no parallax)": (4, lambda q: [dist_T(1500, sig_(q[0], 100, 600), sig_(q[1], 0, 2), sig_(q[2], 0, 2)),
                                                          XPL * 0 + q[3] * 0 + XPL], None, (1e35, 1e40), "extragalactic"),
  "quiescent X-ray binary": (4, lambda q: [diskbb(sig_(q[0], 0.1, 2)) + 0 * q[1], nuLnu_bb(sig_(q[2], 3000, 30000)), XPL + 0 * q[3]],
                             None, (1e24, 1e32), "old/young field, Galactic plane"),
}
def fit_class(sed, cname, err=0.10, floor=1e-6, extra=None):
    y = sed / sed.max(); sd = err * np.maximum(y, floor)
    npar, build, _, _, _ = CLASSES[cname]
    def obj(q):
        cols = build(q) + ([extra] if extra is not None else [])
        return _ls(y, sd, cols)[0]
    best = None; rng = np.random.default_rng(90)
    for st in range(5):
        q0 = rng.normal(0, 1.5, npar)
        r_ = minimize(obj, q0, method="Nelder-Mead", options=dict(maxiter=900, xatol=1e-4, fatol=1e-6))
        if best is None or r_.fun < best.fun: best = r_
    return float(best.fun / (len(y) - npar - 1))
def attribution(sed, L_true, distance_known=True, jet=False):
    res = {}
    for cname, (_, _, _, Lrange, ctx) in CLASSES.items():
        chi = fit_class(sed, cname, extra=JET if jet else None)
        lum_ok = (Lrange[0] <= L_true <= Lrange[1]) if distance_known else True
        res[cname] = dict(chi2_red=chi, luminosity_consistent=bool(lum_ok), context=ctx)
    ok = {k: v for k, v in res.items() if v["chi2_red"] < 2.0 and v["luminosity_consistent"]}
    return res, sorted(ok)
archs = ["stellar swarm", "fusion", "accretion (ADAF host)", "spin (MAD jet)", "hybrid users (beamed, 1 AU)"]
rows = []
for a in archs:
    jet = a.startswith("spin") or a.startswith("accretion")
    variants = [(300.0, 300.0), (1000.0, 300.0), (60.0, 60.0), (20.0, 20.0), ("mimic", None)]
    for T_ind, T_c in variants:
        sed, meta = arch_sed(a, mimic=True) if T_ind == "mimic" else arch_sed(a, T_ind, T_c)
        Ltot = float(np.trapezoid(sed[np.argsort(nu)] / nu[np.argsort(nu)], nu[np.argsort(nu)])) if False else meta["heat_W"]
        fr = sed / sed.sum()
        for dk in (True, False):
            res, ok = attribution(sed, Ltot, distance_known=dk, jet=jet)
            rows.append(dict(arch=a, T_ind=T_ind if T_ind != "mimic" else "protostar-like 20-1000 K", T_c=T_c, distance_known=dk,
                             classes=res, natural_explanations=ok, attributable_as_anomalous=len(ok) == 0,
                             midIR_W1_W4_share=float(fr[5:9].sum()), FIR_submm_share=float(fr[9:13].sum()), hard_share_X_UV=float(fr[:2].sum()),
                             radiator_area_rel_300K=(meta.get("area_ratio_vs_single_T") if T_ind == "mimic" else (300.0 / T_ind)**4)))
out["C_attribution"] = dict(errors="10 % per band, 14 bands; continuous-parameter natural classes; natural explanation = chi2_red < 2 and luminosity in the class range (when the distance is known)", rows=rows)
out["C_qualitative_discriminants"] = {
    "variability": "radiator arrays: steady (engineering-controlled); XRB/AGN/jets: stochastic; protostars: weeks-years accretion bursts",
    "polarisation": "thermal radiators: ~unpolarised (unless engineered surfaces); jets: synchrotron 10-50 %; dust: scattering-polarised in near-IR",
    "context": "protostellar envelopes occur in molecular clouds with associated outflows/masers; a protostar-like SED in an old field population "
               "or beside a 12 M_sun black hole is a context anomaly",
    "spectroscopy": "no silicate/ice features or molecular lines from engineered blackbody panels unless deliberately mimicked"}
# ---------------- D: detectability
def W3_flux_mJy(L, T, d_pc):
    nuW3 = c / 12e-6
    Lnu = nuLnu_bb(T, L)[7] / nuW3
    return Lnu / (4 * np.pi * (d_pc * pc)**2) / 1e-29
det = {}
for T in [300.0, 1000.0, 60.0]:
    L = 2.75e26
    dmax = np.sqrt(nuLnu_bb(T, L)[7] / (c / 12e-6) / (4 * np.pi * 1e-29)) / pc
    det[f"T={T:g} K"] = dict(W3_1mJy_distance_pc=float(dmax))
out["D_detectability"] = dict(L_W=2.75e26, rows=det, note="Detectability (flux) is distinct from attribution (SED/context anomaly).")
out["verdict"] = ("Physical capture is ineffective for stellar-mass hosts at 1e26 W unless radiators sit within a few r_g, where the "
                  "required area forces ~1e5-1e6 K emission that resembles accretion. Spectral redistribution only moves the waste heat between "
                  "bands (single-temperature radiators remain sharply peaked). Single-temperature designs are SED-anomalous for every synthetic "
                  "natural class at 10 % photometry; designs that spread radiators over a protostar-like temperature range can be fitted by "
                  "natural envelope templates at a large radiator-area cost, but remain context anomalies outside star-forming regions. "
                  "Economic advantage (E89) and low attributability are compatible only for camouflage engineered at extra mass in "
                  "environments rich in natural analogues. Synthetic templates; not survey-validated.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E90_industrial_observability_attribution.json"), "w"), indent=1, default=float)
for r_ in cap: print({k: (f"{v:.3g}" if isinstance(v, float) else v) for k, v in r_.items()})
for r_ in rows: print(r_["arch"], r_["T_ind"], "dist" if r_["distance_known"] else "nodist", r_["natural_explanations"], {k[:14]: round(v["chi2_red"], 2) for k, v in r_["classes"].items()}, f"area={r_['radiator_area_rel_300K']:.3g}")
print(det)
