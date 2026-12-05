"""
CLAUDE-DNUM E38 — Directive 15 item 4: passive vs hostile environments. Separates three mechanisms:
  (1) physical capture   — waste heat absorbed by the hole: ceiling 4 sigma T^4 <A_sh> (E33), A_sh = 27 pi r_g^2;
  (2) camouflage         — waste heat hidden inside the uncertainty of the natural luminosity in the same band;
  (3) attribution        — an excess is detected but cannot be told apart from a natural component.
A  Environment table. Natural luminosities and SED-model uncertainties are order-of-magnitude ASSUMPTIONS (labelled), not
   measurements. Camouflage ceiling P_cam = 3 sigma_frac L_band. Survival: a radiator at temperature T must sit beyond
   R_min = sqrt(L_bol / (16 pi sigma T^4)) (isotropic absorber); camouflage needs R < R_unres = theta_res * d. The window
   exists for d > R_min / theta_res.
B  Spectral identifiability: synthetic 5–28 um spectrum (30 channels) of a clumpy-torus-like continuum (power-law
   temperature distribution 100–1500 K) plus a single-temperature blackbody waste-heat component (300 K) carrying a
   fraction x of the band flux. Natural model families of increasing flexibility are refit; x_min is the smallest x giving
   delta chi^2 >= 25 for a per-channel systematic floor s.
Output: DATA/E38_concealment_environments.json
"""
import json, os, platform
import numpy as np
from scipy.optimize import least_squares, brentq

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, Msun, sig, h, kB, pc = 6.67430e-11, 2.99792458e8, 1.98892e30, 5.670374e-8, 6.62607015e-34, 1.380649e-23, 3.0857e16
out = dict(experiment="E38", python=platform.python_version(), numpy=np.__version__)

# ---------------- A
env = {  # M [Msun], L_bol [W], L_band (thermal IR at the waste-heat band) [W], sigma_frac (SED/variability), d_typ [Mpc]
    "quiet (Sgr A*-like nucleus, unresolved NSC dust)": (4.3e6, 1e29, 1e33, 0.10),
    "RIAF / LLAGN": (1e8, 1e35, 1e34, 0.30),
    "Seyfert AGN": (1e7, 1e37, 3e36, 0.20),
    "dust-enshrouded (Compton-thick / ULIRG nucleus)": (1e7, 1e38, 7e37, 0.20),
    "super-Eddington (L = 3 L_Edd)": (1e6, 3 * 1.26e31 * 1e6, 3e36, 0.50),
    "magnetically dominated (jet/blazar)": (1e9, 1e38, 5e36, 0.50),
}
theta = 0.3 / 206265.0                  # ~JWST/MIRI 10 um resolution (assumption)
A = {}
for name, (M, Lb, Lband, sf) in env.items():
    rg = G * M * Msun / c**2; Ash = 27 * np.pi * rg**2
    row = dict(M_Msun=M, L_bol_W=Lb, L_band_W=Lband, sigma_frac=sf)
    for T in [300.0, 3000.0]:
        row[f"capture_ceiling_W_T{int(T)}"] = 4 * sig * T**4 * Ash
        Rmin = np.sqrt(Lb / (16 * np.pi * sig * T**4))
        row[f"R_min_pc_T{int(T)}"] = Rmin / pc
        row[f"d_min_Mpc_for_window_T{int(T)}"] = Rmin / theta / pc / 1e6
    row["camouflage_ceiling_W"] = 3 * sf * Lband
    row["camouflage_over_capture_T300"] = row["camouflage_ceiling_W"] / row["capture_ceiling_W_T300"]
    A[name] = row
out["A_environments"] = A

# ---------------- B spectral identifiability
lam = np.geomspace(5e-6, 28e-6, 30); nu = c / lam
def Bnu(T):
    x = np.minimum(h * nu[None, :] / (kB * np.atleast_1d(T)[:, None]), 700)
    return 2 * h * nu**3 / c**2 / np.expm1(x)
def torus(q, T1, T2):
    Ts = np.geomspace(T1, T2, 60); w = Ts**(-q); w /= w.sum()
    return (w[:, None] * Bnu(Ts)).sum(0)
def unit(f):                                         # normalise to unit band flux (sum over channels of nu F_nu)
    return f / np.sum(f * nu)
base = unit(torus(1.0, 100.0, 1500.0))
waste = unit(Bnu(300.0)[0])
def mbb(T, beta):
    return unit(Bnu(T)[0] * (nu / nu[0])**beta)

families = {
    "fixed template, amplitude only (1 param)": lambda p: np.exp(p[0]) * base,
    "torus, fixed 100-1500 K range, free q (2 params)": lambda p: np.exp(p[0]) * unit(torus(p[1], 100.0, 1500.0)),
    "torus only (4 params)": lambda p: np.exp(p[0]) * unit(torus(p[1], np.exp(p[2]), np.exp(p[3]))),
    "torus + modified BB, beta in [1, 2] (7 params)":
        lambda p: np.exp(p[0]) * unit(torus(p[1], np.exp(p[2]), np.exp(p[3]))) + np.exp(p[4]) * mbb(np.exp(p[5]), 1.5 + 0.5 * np.tanh(p[6])),
    "torus + free-beta BB (beta >= 0) (7 params)":
        lambda p: np.exp(p[0]) * unit(torus(p[1], np.exp(p[2]), np.exp(p[3]))) + np.exp(p[4]) * mbb(np.exp(p[5]), p[6]**2),
}
p0s = {"fixed template, amplitude only (1 param)": [0.0], "torus, fixed 100-1500 K range, free q (2 params)": [0.0, 1.0],
       "torus only (4 params)": [0.0, 1.0, np.log(100), np.log(1500)],
       "torus + modified BB, beta in [1, 2] (7 params)": [0.0, 1.0, np.log(100), np.log(1500), np.log(0.05), np.log(300), 0.0],
       "torus + free-beta BB (beta >= 0) (7 params)": [0.0, 1.0, np.log(100), np.log(1500), np.log(0.05), np.log(300), 1.0]}

def chi2_min(data, s, fam):
    err = s * data
    best = np.inf
    for jit in range(4):                                 # a few starts
        p0 = np.array(p0s[fam], float) + (0.2 * jit) * np.r_[0, 0.5, 0.3, -0.3, 0.5, 0.2, 0.5][:len(p0s[fam])]
        try:
            r = least_squares(lambda p: (families[fam](p) - data) / err, p0, max_nfev=4000)
            best = min(best, 2 * r.cost)
        except Exception:
            pass
    return best

B = {}
for Tw in [150.0, 300.0, 3000.0]:
  waste = unit(Bnu(Tw)[0])
  for s in [0.005, 0.02, 0.05]:
    for fam in families:
        f = lambda x: chi2_min((1 - x) * base + x * waste, s, fam) - 25.0
        xs = [0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 0.6]
        vals = [f(x) for x in xs]
        xmin = None
        for i in range(len(xs) - 1):
            if vals[i] < 0 <= vals[i + 1]:
                xmin = brentq(f, xs[i], xs[i + 1], xtol=1e-4); break
        if vals[0] >= 0: xmin = f"< {xs[0]}"
        B[f"Tw={int(Tw)}|s={s}|{fam}"] = dict(x_min=xmin, dchi2_at=dict(zip([str(x) for x in xs], [float(v + 25) for v in vals])))
        print(Tw, s, fam, xmin)
out["B_identifiability"] = B

json.dump(out, open(os.path.join(ROOT, "DATA", "E38_concealment_environments.json"), "w"), indent=1, default=str)
for k, v in A.items():
    print(k, {x: (f"{y:.3g}" if isinstance(y, float) else y) for x, y in v.items()})
