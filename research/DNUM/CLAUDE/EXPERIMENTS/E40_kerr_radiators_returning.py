"""
CLAUDE-DNUM E40 — Directive 15 item 5 (P01 extension; OQ-44).
A  Kerr equatorial radiators: emitter isotropic in its own frame, on a prograde or retrograde circular geodesic, or a
   ZAMO (zero angular momentum, not static), or a static observer (outside the ergoregion). Outputs:
   - Killing-energy fraction of the emitted waste heat captured by the hole (exact Kerr escape classification);
   - Killing energy at infinity per unit locally emitted energy;
   - sky: shadow fraction and absorbed isotropic far background relative to a radiator far away (I'/I_inf = g^4), using
     time reversal: a photon arriving with local direction k came from the hole iff the photon with direction -k in the
     spin-reversed spacetime (a -> -a, frame velocity -> -beta) is captured.
   Checks: a = 0 static reproduces E34-A (r = 6 captured 0.146 by Killing energy).
B  Returning radiation of a Schwarzschild Novikov–Thorne disk (a = 0): fraction of the disk's Killing-energy output
   (Lambertian, both faces, comoving emitters) that re-crosses the equatorial plane at r_isco < r < r_out = 1000 before
   escaping or falling in. Each geodesic lies in a plane through the hole; it re-crosses the disk plane when its in-plane
   azimuth advances by pi. Integrated with u'' = 3u^2 - u (u = 1/r, M = 1).
Output: DATA/E40_kerr_radiators_returning.json
"""
import json, os, sys, platform
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K
from scipy.integrate import cumulative_trapezoid
out = dict(experiment="E40", python=platform.python_version(), numpy=np.__version__)

def fib(n):
    i = np.arange(n) + 0.5; z = 1 - 2 * i / n; ph = np.pi * (1 + 5**0.5) * i; s = np.sqrt(1 - z * z)
    return np.stack([s * np.cos(ph), s * np.sin(ph), z], 1)      # (r, theta, phi) components

def static_beta(r, a):
    m = K.metric_functions(r, np.pi / 2, a)
    v = m["e_psi"] * (0.0 - m["omega"]) / m["alpha"]
    return np.array([0.0, 0.0, float(v)])

def analyse(r, a, kind, n):
    th = np.pi / 2
    if kind == "prograde": beta = K.frame_velocity_circular(r, a, True)
    elif kind == "retrograde": beta = K.frame_velocity_circular(r, a, False)
    elif kind == "zamo": beta = np.zeros(3)
    else: beta = static_beta(r, a)
    if abs(beta[2]) >= 1: return None
    d = fib(n)
    E, L, Q, sr, sth = K.local_to_constants(r, th, a, d, beta)
    esc, an = K.classify_escape(r, a, E, L, Q, sr)
    capE = np.sum(E * ~esc) / np.sum(E)
    Einf_per_local = E.mean()
    # sky: reversed rays in the spin-reversed spacetime
    beta_r = -beta
    E2, L2, Q2, sr2, sth2 = K.local_to_constants(r, th, -a, -d, beta_r)
    esc2, an2 = K.classify_escape(r, -a, E2, L2, Q2, sr2)
    shadow = ~esc2
    g = 1.0 / E2                       # local energy / energy at infinity for a photon arriving from infinity
    bg = np.mean(g**4 * ~shadow)
    neg = E < 0
    return dict(beta=float(beta[2]), killing_captured=float(capE), Einf_per_local=float(Einf_per_local),
                negative_energy_photon_fraction=float(neg.mean()),
                captured_negative_killing_per_local=float(np.sum(E * (~esc) * neg) / len(E)),
                escaping_killing_per_local=float(np.sum(E * esc) / len(E)),
                shadow_fraction=float(shadow.mean()), background_absorbed_rel_far=float(bg),
                anomalous=int(an.sum() + an2.sum()))

A = {}
n = 40000
for a in [0.0, 0.9, 0.998]:
    ri_p, ri_r = K.r_isco(a, True), K.r_isco(a, False)
    radii = sorted(set([round(x, 3) for x in [ri_p, 2.0, 3.0, 4.0, 6.0, 9.0, 12.0, 20.0, ri_r] if x >= ri_p]))
    for r in radii:
        for kind in ["prograde", "retrograde", "zamo", "static"]:
            if kind == "retrograde" and r < ri_r: continue
            if kind == "prograde" and r < ri_p: continue
            if kind == "static" and r <= 2.0: continue
            res = analyse(r, a, kind, n)
            if res: A[f"a={a}|r={r}|{kind}"] = res
out["A_radiators"] = A
out["A_check_r6_static_a0_vs_E34"] = dict(this=A.get("a=0.0|r=6.0|static", {}).get("killing_captured"), E34=0.146)

# ---------------- B returning radiation, Schwarzschild disk
def returning(r_e, n=6000, r_out=1000.0, steps=3000):
    v = 1 / np.sqrt(r_e - 2); gam = 1 / np.sqrt(1 - v * v); f = 1 - 2 / r_e
    d = fib(n); nr, nth, nph = d[:, 0], d[:, 1], d[:, 2]
    w = np.abs(nth)                                            # Lambertian about the disk normal (theta), both faces
    den = 1 + v * nph
    sr, sth, sph = nr / (gam * den), nth / (gam * den), (nph + v) / den
    Ekill = np.sqrt(f) * gam * den                             # Killing energy per unit emitted energy
    sperp = np.sqrt(sth**2 + sph**2)
    b = r_e * sperp / np.sqrt(f)
    # in-plane ODE: (du/dphi)^2 = 1/b^2 - u^2 + 2u^3 ; u'' = 3u^2 - u ; outward => du/dphi < 0
    u = np.full(n, 1 / r_e)
    up = -np.sign(sr) * np.sqrt(np.maximum(1 / b**2 - u**2 + 2 * u**3, 0))
    up = np.where(sr == 0, 0, up)
    alive = np.ones(n, bool); fate = np.zeros(n, int)          # 0 alive, 1 escaped, 2 captured, 3 returned
    hphi = np.pi / steps
    for _ in range(steps):
        # RK4 on (u, up)
        def F(u_, p_): return p_, 3 * u_**2 - u_
        k1u, k1p = F(u, up); k2u, k2p = F(u + .5 * hphi * k1u, up + .5 * hphi * k1p)
        k3u, k3p = F(u + .5 * hphi * k2u, up + .5 * hphi * k2p); k4u, k4p = F(u + hphi * k3u, up + hphi * k3p)
        u = np.where(alive, u + hphi / 6 * (k1u + 2 * k2u + 2 * k3u + k4u), u)
        up = np.where(alive, up + hphi / 6 * (k1p + 2 * k2p + 2 * k3p + k4p), up)
        esc = alive & (u <= 1 / r_out * 0 + 1e-6); cap = alive & (u >= 0.5)
        fate[esc] = 1; fate[cap] = 2; alive &= ~(esc | cap)
    # at phi = pi: crossing the disk plane
    hit = alive & (u > 1 / r_out) & (u < 1 / 6.0)
    fate[hit] = 3
    fate[alive & ~hit & (u >= 1 / 6.0)] = 4                      # crosses inside r_isco (plunging region)
    fate[alive & ~hit & (u <= 1 / r_out)] = 1
    W = w * Ekill
    tot = W.sum()
    return {k: float(W[fate == i].sum() / tot) for i, k in [(1, "escaped"), (2, "captured"), (3, "returned_to_disk"),
                                                            (4, "crosses_inside_isco"), (0, "undetermined")]}

ri = 6.0
r_grid = ri * np.exp(np.linspace(0, np.log(1000 / ri), 40))
E_, L_ = K.circular_E_L(r_grid, 0.0); Om = K.omega_circular(r_grid, 0.0)
rr = ri * np.exp(np.linspace(0, np.log(1e5 / ri), 60000))
E2, L2 = K.circular_E_L(rr, 0.0); O2 = K.omega_circular(rr, 0.0)
I = cumulative_trapezoid((E2 - O2 * L2) * np.gradient(L2, rr), rr, initial=0.0)
dLdr = E2 * (-np.gradient(O2, rr)) / (E2 - O2 * L2)**2 * I
wts = np.interp(r_grid, rr, dLdr) * np.gradient(r_grid)
Bres = []
for r_e in r_grid:
    Bres.append(returning(r_e))
keys = Bres[0].keys()
tot = {k: float(np.sum([b[k] * w for b, w in zip(Bres, wts)]) / wts.sum()) for k in keys}
out["B_returning_schwarzschild"] = dict(per_radius={f"{r:.3f}": b for r, b in zip(r_grid[::5], Bres[::5])},
                                        luminosity_weighted=tot,
                                        weights_cover_fraction=float(wts.sum() / np.trapezoid(dLdr, rr)))
out["B_check_captured_vs_E35"] = dict(this=tot["captured"], E35_a0_captured_share=None)

json.dump(out, open(os.path.join(ROOT, "DATA", "E40_kerr_radiators_returning.json"), "w"), indent=1)
print(out["A_check_r6_static_a0_vs_E34"])
for k, v in A.items():
    print(k, {x: round(y, 4) if isinstance(y, float) else y for x, y in v.items()})
print("returning", tot, out["B_returning_schwarzschild"]["weights_cover_fraction"])
