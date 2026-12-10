"""
CLAUDE-DNUM E34 — OQ-38 and Directive 14 item 10 / Addendum A item 6.
A  Orbiting vs static radiators in Schwarzschild (G = c = M = 1). An emitter isotropic in its own frame, either static or
   on a circular geodesic at radius r. Fractions captured by the hole: photon number, emitted energy, Killing energy.
   Sky seen by the radiator: shadow fraction, and absorbed power from an isotropic far background at temperature T_b
   (relative to a radiator far from the hole), including aberration and Doppler boosting.
   Capture test from the static-frame direction: b = r sin(psi)/sqrt(f); r > 3: captured iff inward and b < sqrt(27);
   2 < r < 3: captured iff inward or b > sqrt(27).
B  Nested networks: material delivery to holes (tidal disruptions, Bondi accretion of ambient gas), two-body close-encounter
   rates in a nuclear star cluster. Literature inputs are labelled and not independently verified.
Output: DATA/E34_orbiting_radiators_nested.json
"""
import json, os, platform
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E34", python=platform.python_version(), numpy=np.__version__)


def fib_sphere(n):
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n; phi = np.pi * (1 + 5**0.5) * i; s = np.sqrt(1 - z * z)
    return np.stack([s * np.cos(phi), s * np.sin(phi), z], 1)   # columns: (r, theta, phi) components; z -> phi direction


def captured(nr, nperp, r):
    f = 1 - 2 / r; b = r * nperp / np.sqrt(f); inward = nr < 0
    return (inward & (b < np.sqrt(27))) if r > 3 else (inward | (b > np.sqrt(27)))


def analyse(r, orbit, n):
    f = 1 - 2 / r
    v = 1 / np.sqrt(r - 2) if orbit else 0.0; gam = 1 / np.sqrt(1 - v * v)
    d = fib_sphere(n); nr, nth, nph = d[:, 0], d[:, 1], d[:, 2]          # emitter-frame directions (phi = orbital motion)
    den = 1 + v * nph
    sr, sth, sph = nr / (gam * den), nth / (gam * den), (nph + v) / den    # static-frame direction
    Es = gam * den                                                         # static-frame energy per unit emitter energy
    cap = captured(sr, np.sqrt(sth**2 + sph**2), r)
    res = dict(v_local=v, number_captured=cap.mean(),
               energy_captured_static_frame=(Es * cap).sum() / Es.sum(),   # = Killing-energy fraction (sqrt f common)
               killing_energy_emitted_per_emitted_energy=np.sqrt(f) * Es.mean())
    # sky: propagation direction k' = -d in the radiator frame; incoming photon from static-frame direction k
    k = -d; den2 = 1 + v * k[:, 2]
    kr, kth, kph = k[:, 0] / (gam * den2), k[:, 1] / (gam * den2), (k[:, 2] + v) / den2
    shadow = captured(-kr, np.sqrt(kth**2 + kph**2), r)                    # reversed ray falls into the hole
    ratio = 1 / (gam * den2)                                                 # E'/E_static for the incoming photon
    I_rel = (ratio**4) / f**2                                                # I'/I_inf: blueshift T/sqrt(f), then Doppler
    res.update(shadow_fraction=shadow.mean(), background_absorbed_rel_far=(I_rel * ~shadow).mean())
    return res


A = {}
for r in [2.5, 3.5, 4.0, 5.0, 6.0, 8.0, 10.0, 20.0, 50.0]:
    for orbit in ([False, True] if r > 3 else [False]):
        a1, a2 = analyse(r, orbit, 200000), analyse(r, orbit, 800000)
        key = f"r={r}|{'orbit' if orbit else 'static'}"
        A[key] = {kk: float(vv) for kk, vv in a2.items()}
        A[key]["convergence_number_captured"] = float(abs(a1["number_captured"] - a2["number_captured"]))
# analytic check, static: captured fraction = (1 - cos alpha)/2 with sin alpha = sqrt(27 f)/r (r > 3)
chk = {}
for r in [3.5, 6.0, 10.0]:
    al = np.arcsin(np.sqrt(27 * (1 - 2 / r)) / r)
    chk[str(r)] = abs(A[f"r={r}|static"]["number_captured"] - (1 - np.cos(al)) / 2)
out["A_check_static_vs_analytic"] = chk
out["A_radiators"] = A

# ------------------------------------------------------------------ B: nested networks
G, c, Msun, yr, pc, mp, kB = 6.67430e-11, 2.99792458e8, 1.98892e30, 3.15576e7, 3.0857e16, 1.67262192e-27, 1.380649e-23
Lsun = 3.828e26
B = {}
for rate in [1e-5, 1e-4]:                                   # lit: observed ~1e-5, theory ~1e-4 per galaxy per yr
    for eta in [0.057, 0.321]:
        mdot = rate * 0.5 * Msun / yr                         # assume ~0.5 Msun accreted per disruption (assumption)
        B[f"TDE rate={rate:g}/yr|eta={eta}"] = dict(mean_mdot_kg_s=mdot, mean_power_W=eta * mdot * c**2,
                                                   mean_power_Lsun=eta * mdot * c**2 / Lsun)


def bondi(M, n_cm3, T, v_kms, mu=1.27):
    cs = np.sqrt(5 / 3 * kB * T / (mu * mp)); rho = n_cm3 * 1e6 * mu * mp
    return 4 * np.pi * G**2 * (M * Msun)**2 * rho / (cs**2 + (v_kms * 1e3)**2)**1.5


ENV = {"warm ISM (0.3 cm^-3, 8000 K, 40 km/s)": (0.3, 8000, 40), "molecular cloud (1e3, 20 K, 5 km/s)": (1e3, 20, 5),
       "Galactic-centre hot gas (100, 1e7 K, 100 km/s)": (100, 1e7, 100), "dense core (1e5, 20 K, 1 km/s)": (1e5, 20, 1)}
for name, (n, T, v) in ENV.items():
    for M in [10.0, 1e3]:
        md = bondi(M, n, T, v)
        B[f"Bondi|{name}|M={M:g}"] = dict(mdot_kg_s=md, power_eta_0p1_W=0.1 * md * c**2,
                                         eddington_ratio=0.1 * md * c**2 / (4 * np.pi * G * M * Msun * c * mp / 6.6524587e-29))
# two-body close encounters in a nuclear star cluster (assumed n = 1e6 pc^-3, sigma = 100 km/s, m = 10 + 1 Msun)
for d_AU in [1.0, 100.0]:
    d = d_AU * 1.496e11; n = 1e6 / pc**3; v = 1e5; mt = 11 * Msun
    Gam = n * np.pi * d**2 * v * (1 + 2 * G * mt / (d * v**2))
    B[f"encounter within {d_AU:g} AU (n=1e6/pc3, sigma=100 km/s)"] = dict(rate_per_object_per_yr=Gam * yr, mean_interval_yr=1 / (Gam * yr))
out["B_nested"] = B
json.dump(out, open(os.path.join(ROOT, "DATA", "E34_orbiting_radiators_nested.json"), "w"), indent=1, default=float)
for k, v in A.items(): print(k, {a: round(b, 4) for a, b in v.items()})
print("check", chk)
for k, v in B.items(): print(k, {a: f"{b:.3g}" for a, b in v.items()})
