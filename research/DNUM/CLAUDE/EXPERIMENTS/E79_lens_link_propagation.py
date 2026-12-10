"""
CLAUDE-DNUM E79 — Directive 20 item 9: from geometric alignment (E72) to received gain.

A  Exact Schwarzschild null geodesics for source and receiver at FINITE radii (G = c = M = 1). Rays from the receiver at
   r_B with impact parameter b reach r_A after sweeping dphi(b) = Int du / sqrt(1/b^2 - u^2 + 2u^3) (both legs).
   Images: dphi = pi - chi (primary), pi + chi (secondary), chi = source offset from the antipodal axis (seen from the hole).
   Magnification against a flat reference at distance d = r_A + r_B:
       mu = d^2 sin(theta) |d theta / d chi| / (r_A^2 sin chi),   sin(theta) = b sqrt(1 - 2/r_B) / r_B   (static observer).
   Compared with the weak-field thin-lens result mu = (y^2+2)/(y sqrt(y^2+4)), y = beta/theta_E with beta = chi r_A/d and
   theta_E = b_E/r_B (weak-field b_E^2 = 4 M r_A r_B/(r_A + r_B)).
B  Wave optics, point lens: |F|^2 on axis = pi w / (1 - exp(-pi w)), w = 4 G M omega / c^3; off-axis |F(w,y)|^2 via 1F1
   (mpmath) for moderate w; geometric limit for w y >> 1. Finite source of angular radius y_s caps mu at sqrt(1 + 4/y_s^2).
C  Bandwidth: image delay difference dt ~ (4GM/c^3)[y sqrt(y^2+4)/2 + ln((sqrt(y^2+4)+y)/(sqrt(y^2+4)-y))]; coherent
   interference fringes every 1/dt in frequency. Plasma: refractive deflection scales as (omega_p/omega)^2 (negligible in the
   optical for n_e < 1e12 m^-3; dominant in the radio) — order-of-magnitude only.
Output: DATA/E79_lens_link_propagation.json
"""
import json, os, platform, warnings
warnings.filterwarnings('ignore')
import numpy as np, mpmath as mp
from scipy.integrate import quad
from scipy.optimize import brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E79", python=platform.python_version())
G, c, Msun = 6.67430e-11, 2.99792458e8, 1.98892e30

def turning_u(b):
    roots = np.roots([2.0, -1.0, 0.0, 1 / b**2]); rr = sorted(r_.real for r_ in roots if abs(r_.imag) < 1e-12 and r_.real > 0)
    return rr[0]
def leg(b, uA):
    ut = turning_u(b)
    f = lambda t: 2 * t / np.sqrt(max(1 / b**2 - (ut - t * t)**2 + 2 * (ut - t * t)**3, 1e-300))   # u = ut - t^2
    return quad(f, 0, np.sqrt(ut - uA), limit=400, epsabs=1e-13, epsrel=1e-12)[0]
def dphi(b, rA, rB): return leg(b, 1 / rA) + leg(b, 1 / rB)
bc = np.sqrt(27.0)
A = {}
for r in [10.0, 20.0, 100.0, 1000.0]:            # in units of M (r_s = 2M): 5, 10, 50, 500 r_s
    rA = rB = r; d = rA + rB
    bE = brentq(lambda b: dphi(b, rA, rB) - np.pi, bc * (1 + 1e-9), r * 0.999)
    bE_weak = np.sqrt(4 * rA * rB / (rA + rB))     # weak field: b^2 = 4M rA rB/(rA+rB)
    th = lambda b: np.arcsin(b * np.sqrt(1 - 2 / rB) / rB)
    chiE_weak = d * bE_weak / (rA * rB)            # chi at y = 1: beta = chi rA/d (observer angle), theta_E = b_E/rB
    rows = {}
    for y in [0.01, 0.03, 0.1, 0.3, 1.0]:
        chi = y * chiE_weak; mu = 0.0
        for sgn in (+1, -1):                       # primary (pi - chi) and secondary (pi + chi)
            target = np.pi - sgn * chi
            try:
                b = brentq(lambda b: dphi(b, rA, rB) - target, bc * (1 + 1e-12), r * 0.999)
            except ValueError:
                continue
            h = 1e-6 * b
            dchi = abs((dphi(b + h, rA, rB) - dphi(b - h, rA, rB)) / (2 * h))
            dth = abs(th(b + h) - th(b - h)) / (2 * h)
            mu += d**2 * np.sin(th(b)) * dth / dchi / (rA**2 * np.sin(chi))
        mu_weak = (y**2 + 2) / (y * np.sqrt(y**2 + 4))
        rows[f"y={y}"] = dict(mu_exact=mu, mu_weak=mu_weak, ratio=mu / mu_weak)
    A[f"r={r:g}M"] = dict(r_over_rs=r / 2, b_E_exact=bE, b_E_weak=bE_weak, b_crit=bc, rows=rows)
out["A_finite_distance_exact"] = A

# B wave optics
def F2(w, y):
    mp.mp.dps = 40
    xm = (y + mp.sqrt(y * y + 4)) / 2; phim = (xm - y)**2 / 2 - mp.log(xm)
    F = mp.exp(mp.pi * w / 4 + 1j * w / 2 * (mp.log(w / 2) - 2 * phim)) * mp.gamma(1 - 1j * w / 2) * mp.hyp1f1(1j * w / 2, 1, 1j * w * y * y / 2)
    return float(abs(F)**2)
B = {}
for w in [1.0, 10.0, 100.0]:
    B[f"w={w:g}"] = {f"y={y}": dict(wave=F2(w, y), geometric=(y**2 + 2) / (y * np.sqrt(y**2 + 4)) if y > 0 else None)
                     for y in [0.0, 0.01, 0.1, 0.5, 1.0]}
    B[f"w={w:g}"]["on_axis_formula"] = np.pi * w / (1 - np.exp(-np.pi * w))
lam = 1e-6
for Mname, M in [("10 Msun", 10.0), ("4e6 Msun", 4e6), ("0.6 Msun white dwarf (as point mass)", 0.6)]:
    w = 4 * G * M * Msun / c**3 * 2 * np.pi * c / lam
    B[f"optical_1um|{Mname}"] = dict(w=w, max_on_axis_gain=np.pi * w,
                                     finite_source_caps={f"y_s={ys:g}": np.sqrt(1 + 4 / ys**2) for ys in [1e-2, 1e-4, 1e-6]})
out["B_wave_optics"] = B
# C delays and fringes
C = {}
for Mname, M in [("10 Msun", 10.0), ("4e6 Msun", 4e6)]:
    tM = 4 * G * M * Msun / c**3
    for y in [0.1, 1.0]:
        s4 = np.sqrt(y * y + 4); dt = tM * (y * s4 / 2 + np.log((s4 + y) / (s4 - y)))
        C[f"{Mname}|y={y}"] = dict(delay_s=dt, fringe_spacing_Hz=1 / dt)
out["C_delays"] = C
out["C_plasma"] = ("plasma deflection/geometric ∝ (omega_p/omega)^2: at 1 um, omega = 1.9e15 s^-1; omega_p = 56.4 sqrt(n_e) s^-1, "
                   "so (omega_p/omega)^2 = 8.8e-25 n_e[m^-3]: negligible optically unless n_e > 1e20 m^-3; at 1 GHz it is "
                   "8e-17 n_e and accretion-flow plasma dominates.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E79_lens_link_propagation.json"), "w"), indent=1, default=float)
for k, v in A.items(): print(k, v["r_over_rs"], round(v["b_E_exact"], 4), round(v["b_E_weak"], 4), {q: round(w_["ratio"], 4) for q, w_ in v["rows"].items()})
for k, v in B.items(): print(k, v)
print(C)
