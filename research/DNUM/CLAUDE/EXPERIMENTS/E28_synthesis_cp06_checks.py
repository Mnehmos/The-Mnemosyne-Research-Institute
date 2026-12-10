"""
CLAUDE-DNUM E28 — audit of "DNUM collective synthesis — CLAUDE CP06" and first screens for H31–H34.
A. Recompute the synthesis' headline numbers (thermal capacity widget, rotational reservoir widget, inspiral times).
B. H31 coupled source-sink: (i) depletion time of the rotational stock when ALL waste heat must go through the hole's
   own capture ceiling (Class I+II, 112 pi sigma T^4 r_g^2), t = f_rot M c^2 / P_sink  ∝ 1/M; (ii) the temperature needed
   to process the stock in 1 Gyr; (iii) the black-sky advantage over an ambient sky at T_bg: factor T^4/(T^4 - T_bg^4).
C. H33 inter-host transport: diffraction-limited aperture for beamed power between hosts, D ~ sqrt(lambda d).
Output: DATA/E28_synthesis_cp06_checks.json
"""
import json, os, platform
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, sig, Msun, Lsun, yr, pc = 6.67430e-11, 2.99792458e8, 5.670374419e-8, 1.98892e30, 3.828e26, 3.15576e7, 3.0857e16
rg = lambda M: G * M * Msun / c ** 2
frot = lambda a: 1 - np.sqrt((1 + np.sqrt(1 - a * a)) / 2)
out = dict(experiment="E28", python=platform.python_version(), numpy=np.__version__)

# A
P = 0.01 * 108 * np.pi * sig * 300 ** 4 * rg(1e9) ** 2
Erot = frot(0.998) * 4.3e6 * Msun * c ** 2
out["A"] = dict(widget_power_W=P, widget_Lsun=P / Lsun, widget_typeII_1e26=P / 1e26,
                classI_full_W=P / 0.01, combined_112_W=P / 0.01 * 112 / 108, dec_109_W=P / 0.01 * 109 / 108,
                kerr_0998_W=P / 0.01 * 95.83041296429262 / 108,
                Erot_SgrA_J=Erot, years_10pct_at_1e36W=0.1 * Erot / 1e36 / yr, kardashev_1e36=(36 - 6) / 10,
                frot_0998=frot(0.998), frot_1=frot(1.0), sat_capacity_ratio_10Msun_SgrA=(10 / 4.3e6) ** 2)

# B
B = {}
for M in [10.0, 4.3e6, 6.5e9]:
    for T in [300.0, 1000.0, 3000.0]:
        Ps = 112 * np.pi * sig * T ** 4 * rg(M) ** 2
        E = frot(0.998) * M * Msun * c ** 2
        T_1Gyr = T * (E / (1e9 * yr) / Ps) ** 0.25
        B[f"M{M:g}|T{T:g}"] = dict(P_sink_W=Ps, E_rot_J=E, depletion_yr=E / Ps / yr, T_needed_for_1Gyr_K=T_1Gyr)
B["black_sky_gain"] = {str(x): 1 / (1 - x ** 4) for x in [0.01, 0.3, 0.5, 0.8, 0.9, 0.99]}
out["B"] = B

# C
C = {}
for d_pc in [1e-3, 1.0, 1e3]:
    for lam in [1e-6, 1e-3]:
        C[f"d{d_pc:g}pc|lam{lam:g}m"] = dict(aperture_m=np.sqrt(lam * d_pc * pc))
out["C"] = C
json.dump(out, open(os.path.join(ROOT, "DATA", "E28_synthesis_cp06_checks.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
