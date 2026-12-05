"""
CLAUDE-DNUM E72 — Directive 19 item 8: audit of E64's 1e-14–1e-13 s alignment windows; moving-node geometry; other lenses.

A  Reproduce E64-E: window = (diffraction-peak spot at lambda = 1 um) / orbital speed. This is the time inside the AIRY CORE
   of a point-source focus only; it scales with lambda and is not the useful-gain window.
B  Geometric-optics window (weak field, z >> r_s): source and receiver each at distance z from the lens, receiver displaced
   by Delta: u = Delta/(2 sqrt(r_s z)), magnification mu = (u^2+2)/(u sqrt(u^2+4)) ~ 1/u. Window for mu >= 10, 100.
C  Co-orbiting nodes: two nodes on the SAME circular orbit at opposite phase stay aligned through the lens indefinitely
   (up to perturbations) — the E64 conclusion does not generalise.
D  Other lenses: minimum focal distance z_min = R^2 c^2/(4 G M) and point-mass gain 4 pi^2 r_s/lambda for the Sun, an M dwarf,
   a white dwarf and a neutron star (plasma/magnetospheric effects not modelled).
E  Multi-target economics: one SGL spacecraft per target vs an array of equal collecting area (E64): crossover N.
Output: DATA/E72_lens_alignment_audit.json
"""
import json, os, platform
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, Msun, Rsun, AU = 6.67430e-11, 2.99792458e8, 1.98892e30, 6.957e8, 1.495978707e11
out = dict(experiment="E72", python=platform.python_version())
e64 = json.load(open(os.path.join(ROOT, "DATA", "E64_lens_communication.json")))
mu_of_u = lambda u: (u * u + 2) / (u * np.sqrt(u * u + 4))
def u_for_mu(mu):
    lo, hi = 1e-8, 10.0
    for _ in range(200):
        mid = np.sqrt(lo * hi); (lo, hi) = (mid, hi) if mu_of_u(mid) > mu else (lo, mid)
    return lo
A, B = {}, {}
for M in [10, 4e6]:
    rs = 2 * G * M * Msun / c**2
    for zr in [10, 100]:
        z = zr * rs; v = np.sqrt(G * M * Msun / z)             # Newtonian circular speed (z >> r_s)
        k = f"M={M:g}|z={zr}rs"
        spot = lambda lam: 2.405 * lam / (2 * np.pi) * np.sqrt(z / (2 * rs))
        A[k] = dict(E64_alignment_s=e64["E_bh_internode"][k]["alignment_s"], recomputed_1um=spot(1e-6) / v,
                    at_1mm=spot(1e-3) / v, at_1m=spot(1.0) / v)
        row = dict(weak_field_ok=bool(zr >= 100), einstein_radius_m=np.sqrt(rs * z), orbital_speed_c=v / c)
        for mu in [10, 100]:
            Delta = 2 * np.sqrt(rs * z) * u_for_mu(mu)
            row[f"window_s_mu>={mu}"] = 2 * Delta / v
        row["ratio_to_E64"] = row["window_s_mu>=10"] / A[k]["E64_alignment_s"]
        B[k] = row
out["A_E64_reproduction"] = A
out["B_geometric_window"] = B
out["C_co_orbiting"] = ("Same-radius circular orbits at phase difference pi: the line of sight passes through the lens centre at "
                        "all times (Schwarzschild, unperturbed); alignment is permanent, limited by station keeping. E64-E applies "
                        "only to nodes on different orbits and to the Airy core.")
D = {}
for name, M, R in [("Sun", 1.0, 1.0), ("M dwarf 0.1 Msun", 0.1, 0.15), ("white dwarf 0.6 Msun", 0.6, 0.0126),
                   ("neutron star 1.4 Msun", 1.4, 12e3 / Rsun)]:
    rs = 2 * G * M * Msun / c**2
    D[name] = dict(z_min_AU=(R * Rsun)**2 * c**2 / (4 * G * M * Msun) / AU, gain_1um=4 * np.pi**2 * rs / 1e-6,
                   gain_1mm=4 * np.pi**2 * rs / 1e-3)
out["D_other_lenses"] = D
mm = e64["B_matched_mass"]["lambda=1e-06|z=650AU|rho_a=0.5|mu=1.0|t=25yr"]
out["E_multi_target"] = dict(array_mass_kg=mm["array_mass_kg"], sgl_spacecraft_kg=mm["sgl_spacecraft_kg"],
                             crossover_N_targets=mm["array_mass_kg"] / mm["sgl_spacecraft_kg"],
                             note="An equal-area array serves every direction at once; one SGL craft per target and per "
                                  "endpoint pair. SGL wins on mass below ~5e6 targets, ignoring launch Δv and time to 650 AU.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E72_lens_alignment_audit.json"), "w"), indent=1, default=float)
for k in A: print(k, {a: f"{b:.3g}" for a, b in A[k].items()}, {a: (f"{b:.3g}" if isinstance(b, float) else b) for a, b in B[k].items()})
for k, v in D.items(): print(k, {a: f"{b:.3g}" for a, b in v.items()})
