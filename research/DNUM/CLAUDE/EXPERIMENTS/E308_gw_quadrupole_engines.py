"""
CLAUDE-DNUM E308 — mass-quadrupole gravitational-wave engines: laboratory rotors, binaries, compactness scaling (artificial track).
Registered in CLAUDE/VALIDATION/CP41_preregistration.md (commit 7612cb2); constraints C3 in CP41_analytic_constraints.md.
Linearised GR (quadrupole order); test of order-of-magnitude feasibility, not strong-field dynamics.
E308a numerical d³Q/dt³ (spectral) vs (32/5)(G/c⁵)ΔI²Ω⁶ to 1e-8.  E308b Peters–Mathews Ṗ_b for Hulse–Taylor (recalled elements) vs −2.40e-12 to 1 %.
E308c material-limited rotors ≤ 1e6 kg: P_GW,max < 1e-20 W.  E308d accounting.  E308e P/(c⁵/G) vs compactness slope 5 ± 0.25.
Output: DATA/E308_gw_engines.json
"""
import json, os, math, time
import numpy as np
from scipy.optimize import minimize_scalar
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G = 6.6743e-11; c = 299792458.0; MSUN = 1.98847e30; LP = c**5 / G


def quad_power_numeric(m, r, Om, n=256):
    """two point masses m at ±r rotating in the xy plane; trace-free Q_ij(t); third derivative by FFT; P = G/(5c^5) <Q'''_ij Q'''_ij>."""
    T = 2 * math.pi / Om; t = np.arange(n) * T / n; Q = np.zeros((n, 3, 3))
    for s in (+1, -1):
        x = np.stack([s * r * np.cos(Om * t), s * r * np.sin(Om * t), np.zeros(n)], 1)
        Q += m * (np.einsum("ti,tj->tij", x, x) - np.eye(3)[None] * (x**2).sum(1)[:, None, None] / 3)
    w = 2 * math.pi * np.fft.fftfreq(n, d=T / n); d3 = np.real(np.fft.ifft((1j * w)[:, None, None]**3 * np.fft.fft(Q, axis=0), axis=0))
    return G / (5 * c**5) * float(np.mean(np.sum(d3**2, axis=(1, 2))))


def rotor_power(dI, Om): return 32 / 5 * G / c**5 * dI**2 * Om**6


def peters_pdot(Pb, e, m1, m2):
    f = (1 + 73 / 24 * e**2 + 37 / 96 * e**4) / (1 - e**2)**3.5
    return -192 * math.pi * G**(5 / 3) / (5 * c**5) * (Pb / (2 * math.pi))**(-5 / 3) * f * m1 * m2 * (m1 + m2)**(-1 / 3)


MATERIALS = {"steel_HS": (2.0e9, 7850.0), "Ti_alloy": (1.1e9, 4430.0), "CF_composite": (3.5e9, 1600.0), "hypothetical_50GPa": (5.0e10, 2200.0)}


def best_bar(M, sy, rho):
    """solid square bar (length L, side w), spinning about the transverse axis through its centre; centre stress ρΩ²L²/8 ≤ σ_y.
    ΔI = M(L² − w²)/12, w² = M/(ρL). Maximise P over L (w < L)."""
    def negP(lnL):
        L = math.exp(lnL); w = math.sqrt(M / (rho * L))
        if w >= L: return 0.0
        Om = math.sqrt(8 * sy / (rho * L**2)); return -rotor_power(M * (L**2 - w**2) / 12, Om)
    Lmin = (M / rho)**(1 / 3) * 1.0001
    r = minimize_scalar(negP, bounds=(math.log(Lmin), math.log(Lmin * 1e4)), method="bounded", options=dict(xatol=1e-10))
    L = math.exp(r.x); w = math.sqrt(M / (rho * L)); Om = math.sqrt(8 * sy / (rho * L**2)); dI = M * (L**2 - w**2) / 12
    return dict(L=L, w=w, Omega=Om, rim_speed=Om * L / 2, dI=dI, P_GW=-r.fun, E_rot=0.5 * (M * (L**2 + w**2) / 12) * Om**2)


def accounting(P, E, Om, area=100.0):
    lam = 2 * math.pi * c / (2 * Om)                         # GW frequency 2Ω
    P_rec = P * area / (4 * math.pi * lam**2) if area < 4 * math.pi * lam**2 else P
    return dict(lifetime_s=E / P, lambda_GW_m=lam, P_received_at_lambda_W=P_rec,
                eta_per_rotation=P_rec * (2 * math.pi / Om) / E,    # fraction of stored energy delivered to the receiver per rotation
                eta_GW_per_rotation=P * (2 * math.pi / Om) / E)


if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E308", Planck_luminosity_W=LP)
    # E308a
    rows = []
    for (m, r, Om) in ((1.0, 1.0, 1.0), (1e3, 2.5, 100.0), (1.4 * MSUN, 3e4, 1000.0)):
        pn = quad_power_numeric(m, r, Om); pa = rotor_power(2 * m * r**2, Om); rows.append(dict(m=m, r=r, Om=Om, numeric=pn, analytic=pa, rel=abs(pn / pa - 1)))
    out["E308a_rows"] = rows; out["E308a"] = bool(max(r["rel"] for r in rows) < 1e-8)
    # E308b Hulse–Taylor (recalled elements)
    pd = peters_pdot(0.322997448918 * 86400, 0.6171340, 1.438 * MSUN, 1.390 * MSUN)
    out["E308b_Pdot"] = pd; out["E308b_rel_vs_recalled"] = abs(pd / -2.40e-12 - 1); out["E308b"] = bool(out["E308b_rel_vs_recalled"] < 0.01)
    # textbook beam: 490 t, 20 m, 28 rad/s
    beam = rotor_power(490e3 * 20**2 / 12, 28.0); out["textbook_beam_W"] = beam
    # E308c material-limited rotors
    rot = {}
    for name, (sy, rho) in MATERIALS.items():
        for M in (1e3, 1e6):
            b = best_bar(M, sy, rho); b.update(accounting(b["P_GW"], b["E_rot"], b["Omega"])); rot[f"{name}|{M:.0e}"] = b
    out["E308c_rotors"] = rot
    cur = [v["P_GW"] for k, v in rot.items() if not k.startswith("hypothetical") and k.endswith("1e+06")]
    out["E308c_max_current_W"] = max(cur); out["E308c"] = bool(max(cur) < 1e-20)
    out["E308c_max_hypothetical_W"] = rot["hypothetical_50GPa|1e+06"]["P_GW"]
    out["E308d_max_eta_per_rotation_lab"] = max(v["eta_per_rotation"] for v in rot.values())
    # E308e compact binaries: equal masses, P/L_P vs ζ = G M_tot/(a c²)
    ze = np.geomspace(1e-4, 1 / 6, 25); PP = []
    for z in ze:
        m = 1.4 * MSUN; a = G * 2 * m / (z * c**2); P = 32 / 5 * G**4 / c**5 * m**4 * (2 * m) / a**5; PP.append(P / LP)
    slope = np.polyfit(np.log(ze), np.log(PP), 1)[0]
    out["E308e_slope"] = float(slope); out["E308e"] = bool(abs(slope - 5) < 0.25)
    out["E308e_rows"] = dict(zeta=ze.tolist(), P_over_LP=PP)
    # astrophysical examples (accounting): NS binary at a = 10 GM_tot/c²; Crab-like spinning NS with ellipticity 1e-6
    m = 1.4 * MSUN; a = 10 * G * 2 * m / c**2; P = 32 / 5 * G**4 / c**5 * m**4 * 2 * m / a**5; Eorb = G * m * m / (2 * a)
    tgw = 5 / 256 * c**5 * a**4 / (G**3 * m * m * 2 * m)
    out["NSNS_a10"] = dict(a_m=a, P_GW_W=P, P_over_LP=P / LP, E_orb_J=Eorb, inspiral_time_s=tgw)
    I3 = 1e38; eps = 1e-6; Om = 2 * math.pi * 30; Pns = rotor_power(eps * I3, Om)
    out["spinning_NS_eps1e-6_30Hz"] = dict(P_GW_W=Pns, E_rot_J=0.5 * I3 * Om**2, spin_down_time_s=0.5 * I3 * Om**2 / Pns)
    out["H41_4"] = bool(out["E308c"] and out["E308d_max_eta_per_rotation_lab"] < 1e-30)
    out["wall_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ROOT, "DATA", "E308_gw_engines.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if not isinstance(v, (dict, list))}, indent=1))
    for k, v in rot.items(): print(k, f"L={v['L']:.3g} w={v['w']:.3g} rim={v['rim_speed']:.0f} P={v['P_GW']:.3e} E={v['E_rot']:.3e} life={v['lifetime_s']:.3e} eta={v['eta_per_rotation']:.3e}")
