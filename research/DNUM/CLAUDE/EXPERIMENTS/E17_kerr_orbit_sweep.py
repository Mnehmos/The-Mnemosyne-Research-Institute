"""
CLAUDE-DNUM E17 — Orbiting Kerr radiators vs radius; orbital stability and disturbance budget
(Directive 06 items 4-5).

a = 0.998, prograde equatorial circular orbits.  For each radius: flat one-sided radiator, normal chosen to
maximise captured projected solid angle (as E08-E); class split (I, II E>0, E<=0, escaping) with Killing energy E
and L per unit local emitted energy; helical-identity check; specific-angular-momentum change of a
self-powered station; epicyclic frequencies; dl/dr; radial drift; and comparison of radiation torque with
gravitational-wave and plasma-drag torques.
Output: DATA/E17_kerr_orbit_sweep.json
"""
import json, os, sys, platform
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS")); sys.path.insert(0, HERE)
from dnum import kerr as K
from E08_global_throughput import fib_sphere, classes


def isco(a):
    Z1 = 1 + (1 - a * a) ** (1 / 3) * ((1 + a) ** (1 / 3) + (1 - a) ** (1 / 3))
    Z2 = np.sqrt(3 * a * a + Z1 * Z1)
    return 3 + Z2 - np.sqrt((3 - Z1) * (3 + Z1 + 2 * Z2))


def circ(r, a):   # same as E13 (copied to avoid running E13 on import)
    s = np.sqrt(r)
    den = r ** 0.75 * np.sqrt(r ** 1.5 - 3 * s + 2 * a)
    return (r ** 1.5 - 2 * s + a) / den, (r * r - 2 * a * s + a * a) / den, 1 / (r ** 1.5 + a), den / (r ** 1.5 + a)

NSKY = 120000
a = 0.998
sig, c, G, Msun, mp = 5.670374419e-8, 299792458.0, 6.67430e-11, 1.98847e30, 1.67262192e-27
T = 300.0


def epicyclic(r, a):
    Om = 1 / (r ** 1.5 + a)
    kr2 = Om ** 2 * (1 - 6 / r + 8 * a * r ** -1.5 - 3 * a * a / r ** 2)
    kz2 = Om ** 2 * (1 - 4 * a * r ** -1.5 + 3 * a * a / r ** 2)
    return kr2, kz2


def dl_dr(r, a, h=1e-5):
    return (circ(r + h, a)[1] - circ(r - h, a)[1]) / (2 * h)


rows = []
sky = fib_sphere(NSKY); w = 4 * np.pi / NSKY
normals = fib_sphere(1500)
ri = isco(a)
for r0 in [ri, 1.3, 1.5, 2.0, 3.0, 4.5, 6.0, 10.0]:
    beta = K.frame_velocity_circular(r0, a)
    E, L, cap, c1, c2, neg, an = classes(r0, a, sky, beta)
    Pi = np.concatenate([np.clip(normals[i:i + 100] @ sky.T, 0, None) @ (cap * w) for i in range(0, len(normals), 100)])
    k = int(np.argmax(Pi)); cw = np.clip(sky @ normals[k], 0, None)
    e, l, Om, Gam = circ(r0, a)
    d = dict(r=float(r0), Gamma=Gam, e=e, l=l, Omega=Om, anomalous=an)
    for lab, m in [("captured", cap), ("classI", c1), ("classII", c2), ("negE", neg), ("escaping", ~cap), ("all", np.ones_like(cap))]:
        d[f"Pi_{lab}"] = float(np.sum(cw * m) * w)
        d[f"E_{lab}"] = float(np.sum(cw * m * E) * w)
        d[f"L_{lab}"] = float(np.sum(cw * m * L) * w)
    d["helical_resid"] = abs(d["E_all"] - Om * d["L_all"] - Gam * d["Pi_all"]) / (Gam * d["Pi_all"])
    # whole plate (all emission, captured + escaping): self-powered station
    d["mu_dl_plate"] = -d["L_all"] + l * d["Pi_all"]
    d["captured_fraction_local"] = d["Pi_captured"] / d["Pi_all"]
    d["killing_captured_per_local"] = d["E_captured"] / d["Pi_all"]
    kr2, kz2 = epicyclic(r0, a)
    d["kappa_r2"], d["kappa_z2"] = kr2, kz2
    d["dl_dr"] = float(dl_dr(r0, a)) if r0 > ri + 1e-6 else 0.0
    # physical rates for areal density Sigma = 1 kg/m^2, T = 300 K, one-sided plate
    rate = sig * T ** 4 / (np.pi * 1.0 * c ** 2)            # 1/s per unit (mu dl) in (sigma T^4/pi) units -> dl/dtau [r_g c units / s]
    dldtau = d["mu_dl_plate"] * rate
    d["dl_dtau_per_s_Sigma1"] = dldtau
    d["t_dl_equal_l_yr_Sigma1"] = l / dldtau / 3.15576e7
    rows.append(d)
    print({kk: (round(v, 5) if isinstance(v, float) else v) for kk, v in d.items()
           if kk in ["r", "Pi_captured", "Pi_negE", "E_captured", "mu_dl_plate", "helical_resid", "kappa_r2", "dl_dr", "t_dl_equal_l_yr_Sigma1"]}, flush=True)

# disturbance budget at r = 2 r_g (Sgr A*, 4e6 Msun) for a station of areal density Sigma and size A
M = 4e6 * Msun; rg = G * M / c ** 2; tg = rg / c
P_rad = sig * T ** 4 / c                                    # recoil pressure scale (W/m^2 / c)
budget = dict(P_rad_scale_Pa=P_rad)
for n_cc in [1e7, 1e3, 1.0, 1e-2]:
    for vr in [0.01, 0.1]:
        budget[f"drag_pressure_Pa|n={n_cc:g}cc|vrel={vr}c"] = n_cc * 1e6 * mp * (vr * c) ** 2
budget["n_max_cc_for_recoil_gt_drag|vrel=0.1c"] = P_rad / (mp * (0.1 * c) ** 2) / 1e6
budget["n_max_cc_for_recoil_gt_drag|vrel=0.01c"] = P_rad / (mp * (0.01 * c) ** 2) / 1e6
# GW: specific energy loss rate for station mass m at r (quadrupole, circular, leading order): (32/5) (m/M) r^-5 per t_g
r2 = [d for d in rows if abs(d["r"] - 2.0) < 1e-9][0]
grad = r2["mu_dl_plate"] * sig * T ** 4 / (np.pi * c ** 2)   # dl/dtau per unit Sigma [1/s * kg/m^2]
# GW dl/dt per unit mass ~ (dE/dt)/Omega ; dE/dt = (32/5)(m/M) r^-5 / t_g
m_equal = grad / ((32 / 5) * r2["r"] ** -5 / tg / r2["Omega"]) * M   # station mass at which GW torque = radiation torque (Sigma = 1)
budget["station_mass_kg_GW_equals_recoil|Sigma=1kg/m2,r=2"] = m_equal
out = dict(experiment="E17", python=platform.python_version(), numpy=np.__version__, a=a, NSKY=NSKY, rows=rows, budget=budget)
json.dump(out, open(os.path.join(ROOT, "DATA", "E17_kerr_orbit_sweep.json"), "w"), indent=1, default=float)
print(json.dumps(budget, indent=1))
