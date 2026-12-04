"""
CLAUDE-DNUM E02-F — Is 300 K waste radiation absorbed by thermal synchrotron self-absorption
in the CP03 rain flow (NEON-CP01 Sec. 5, claim N01-C14)?

Order-of-magnitude estimate (cgs):
  emissivity: Leung, Gammie & Noble (2011) thermal-synchrotron fit (pitch angle 90 deg);
  absorption: Kirchhoff  alpha_nu = j_nu / B_nu(T_e);
  density: CP03 rain, n sigma_T r_g = mdot0 / sqrt(2 r (r^2 + a^2)), Sgr A* (4e6 Msun), mdot0 = 1e-6;
  field: magnetisation sigma = B^2/(4 pi rho c^2) in {0.01, 1}  (sigma=1 reproduces CP03's ~48 G at 6 r_g).
Compared with the Thomson depth per r_g at the same point.  Frequencies are fluid-frame.
Also checks CP01's 1.08 mJy (10 um, 300 K, 1 Lsun at Sgr A*) and the 48 G figure.
Output: DATA/E02F_synchrotron_absorption.json
"""
import json, os
import numpy as np
from scipy.special import kn

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
e = 4.80320471e-10; me = 9.1093837e-28; c = 2.99792458e10; kB = 1.380649e-16; h = 6.62607015e-27
mp = 1.67262192e-24; sigT = 6.6524587e-25; Msun = 1.98847e33; G = 6.6743e-8
a = 0.998; M = 4e6 * Msun; rg = G * M / c ** 2; mdot0 = 1e-6


def Bnu(nu, T):
    return 2 * h * nu ** 3 / c ** 2 / np.expm1(h * nu / (kB * T))


def j_leung(nu, n, B, Te):
    th = kB * Te / (me * c ** 2)
    nuc = e * B / (2 * np.pi * me * c)
    nus = 2.0 / 9.0 * nuc * th ** 2
    X = nu / nus
    return n * e ** 2 * nus / c * np.sqrt(2) * np.pi / (3 * kn(2, 1 / th)) * \
        (X ** 0.5 + 2 ** (11 / 12) * X ** (1 / 6)) ** 2 * np.exp(-X ** (1 / 3))


out = dict(experiment="E02-F", rows=[])
for r in [6.0, 1.5]:
    n = mdot0 / np.sqrt(2 * r * (r * r + a * a)) / (sigT * rg)
    rho = n * mp
    for sigma in [0.01, 1.0]:
        B = np.sqrt(4 * np.pi * sigma * rho * c ** 2)
        for Te in [1e10, 5e10]:
            for nu in [1e11, 3e11, 1e12, 3e12, 1e13, 1.76e13, 3e13, 1e14]:
                al = j_leung(nu, n, B, Te) / Bnu(nu, Te)
                out["rows"].append(dict(r=r, n_cm3=n, sigma=sigma, B_G=B, Te=Te, nu=nu,
                                        tau_ssa_per_rg=al * rg, tau_T_per_rg=n * sigT * rg,
                                        ratio_ssa_to_T=al / (n * sigT)))
# Wien peak of a 300 K blackbody (frequency form)
out["wien_peak_300K_Hz"] = 2.821439 * kB * 300 / h
# CP01 10 um flux check: 1 Lsun, 300 K sphere, d = 8.178 kpc (GRAVITY 2019)
Ls = 3.828e33; sb = 5.670374e-5; d = 8.178 * 3.0857e21
A = Ls / (sb * 300 ** 4)
nu = c / 10e-4
Fnu = A * np.pi * Bnu(nu, 300) / (4 * np.pi * d ** 2)
out["cp01_10um_flux_mJy_recomputed"] = Fnu / 1e-26
out["cp01_10um_flux_mJy_stated"] = 1.08
n6 = mdot0 / np.sqrt(2 * 6 * (36 + a * a)) / (sigT * rg)
out["cp03_B_sigma1_6rg_G"] = np.sqrt(4 * np.pi * n6 * mp * c ** 2)
out["cp03_B_stated_G"] = 48.0
json.dump(out, open(os.path.join(ROOT, "DATA", "E02F_synchrotron_absorption.json"), "w"), indent=1)
for row in out["rows"]:
    if row["Te"] == 5e10:
        print({k: (f"{v:.3g}" if isinstance(v, float) else v) for k, v in row.items()})
print({k: v for k, v in out.items() if k != "rows"})
