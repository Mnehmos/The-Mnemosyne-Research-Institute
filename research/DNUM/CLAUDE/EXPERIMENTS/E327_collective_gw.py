#!/usr/bin/env python3
"""E327 — collective gravitational response of organised matter (CP42, VO24 §7; H42-4; constraint D5).

Independent of QGC (Campaign 7 absent, MS 83). Linearised GR in TT gauge, one polarisation, 1+1D:
    h_tt = c² h_xx − ω_c² h − 2Γ h_t,   ω_c² = 16πGμ/c²,  Γ = 8πGη/c²     (anisotropic stress π = −μh − ηh_t)
a) dispersion and damping: periodic leapfrog, mode fit (dimensionless, c = 1);
b) slab phase: soft source, Mur absorbing boundaries, lock-in phase behind a slab vs vacuum;
   pre-registration typo noted: Δφ = ω_c²L/(2c²k) (the registered "2ck" lacks a c; identical at c = 1);
c) physical scales (recalled μ, ρ); d) Lense–Thirring for GP-B and a laboratory rotor.
Output DATA/E327_collective_gw.json
"""
import json, math
import numpy as np
from scipy.optimize import curve_fit

G, c = 6.6743e-11, 299792458.0
YR, MAS = 3.15576e7, math.pi / (180 * 3600 * 1000)


def mode_run(wc, Gam, nwl=8, ppw=256, cfl=0.25, nper=20):
    N = nwl * ppw
    dx = 1.0 / N
    x = np.arange(N) * dx
    k = 2 * math.pi * nwl
    dt = cfl * dx
    w_th = math.sqrt(k * k + wc * wc)
    h0 = np.cos(k * x)
    # exact-start: h(−dt) from the continuum damped solution (cos mode, zero velocity at t=0 is fine: fit handles phase)
    hm = h0.copy()
    h = h0.copy()
    steps = int(nper * 2 * math.pi / w_th / dt)
    ts, amps = [], []
    for n in range(steps):
        lap = (np.roll(h, -1) - 2 * h + np.roll(h, 1)) / dx ** 2
        hp = (2 * h - (1 - Gam * dt) * hm + dt * dt * (lap - wc * wc * h)) / (1 + Gam * dt)
        hm, h = h, hp
        if n % 4 == 0:
            ts.append((n + 1) * dt)
            amps.append(2 * np.mean(h * np.cos(k * x)))
    ts, amps = np.array(ts), np.array(amps)
    f = lambda t, A, g, w, ph: A * np.exp(-g * t) * np.cos(w * t + ph)
    wd_th = math.sqrt(max(w_th ** 2 - Gam ** 2, 0))
    p, _ = curve_fit(f, ts, amps, p0=[1, Gam, wd_th, 0], maxfev=20000, xtol=1e-14, ftol=1e-14)
    w_fit = math.sqrt(p[2] ** 2 + p[1] ** 2)       # undamped frequency implied by the fit
    return dict(k=k, wc=wc, Gamma=Gam, w_theory=w_th, w_fit=w_fit, rel_w=abs(w_fit / w_th - 1),
                Gamma_fit=p[1], rel_G=(abs(p[1] / Gam - 1) if Gam else abs(p[1]) / w_th))


def E327a():
    rows = [mode_run(wc, G_) for wc, G_ in ((0.0, 0.0), (25.0, 0.0), (50.0, 0.0), (25.0, 0.5), (50.0, 1.0))]
    ok = all(r["rel_w"] < 1e-3 and r["rel_G"] < 1e-3 for r in rows)
    return dict(rows=rows, E327a=bool(ok))


def slab_run(wc, L=20.0, ppw=128, cfl=0.5, tend=70.0):
    k = 2 * math.pi           # λ = 1, ω = k (c = 1)
    w = k
    xs, x1 = 3.0, 6.0
    Ltot = x1 + L + 6.0
    N = int(Ltot * ppw)
    dx = Ltot / N
    x = np.arange(N + 1) * dx
    dt = cfl * dx
    wc2 = np.where((x > x1) & (x < x1 + L), wc * wc, 0.0)
    src = np.exp(-((x - xs) / 0.15) ** 2)
    det = int(round((x1 + L + 3.0) / dx))
    h = np.zeros(N + 1)
    hm = np.zeros(N + 1)
    mur = (dt - dx) / (dt + dx)
    nsteps = int(tend / dt)
    acc_c = acc_s = 0.0
    t_lock = tend - 10 * (2 * math.pi / w)
    for n in range(nsteps):
        t = n * dt
        ramp = 1 - math.exp(-(t / 3.0) ** 2)
        lap = np.zeros_like(h)
        lap[1:-1] = (h[2:] - 2 * h[1:-1] + h[:-2]) / dx ** 2
        hp = 2 * h - hm + dt * dt * (lap - wc2 * h + ramp * math.sin(w * t) * src)
        hp[0] = h[1] + mur * (hp[1] - h[0])
        hp[-1] = h[-2] + mur * (hp[-2] - h[-1])
        hm, h = h, hp
        tt = (n + 1) * dt
        if tt >= t_lock:
            acc_c += h[det] * math.cos(w * tt)
            acc_s += h[det] * math.sin(w * tt)
    return math.atan2(acc_c, acc_s)


def E327b():
    rows = []
    for ratio in (0.05, 0.1):
        wc = ratio * 2 * math.pi
        L = 20.0
        d = slab_run(0.0, L) - slab_run(wc, L)
        d = (d + math.pi) % (2 * math.pi) - math.pi
        k = 2 * math.pi
        wkb = wc * wc * L / (2 * k)
        exact = L * (k - math.sqrt(k * k - wc * wc))
        # d = φ_vac − φ_slab < 0: the slab ADVANCES the phase (k_medium < k; v_phase > c, v_group < c).
        # Run 1 compared the signed d with the magnitude formula (comparator sign bug; log kept as INVALID).
        rows.append(dict(wc_over_k=ratio, dphi_num=d, phase_advance=bool(d < 0), dphi_wkb=wkb, dphi_exact_uniform=exact,
                         rel_wkb=abs(abs(d) / wkb - 1), rel_exact=abs(abs(d) / exact - 1)))
    return dict(rows=rows, E327b=bool(all(r["rel_wkb"] < 0.01 for r in rows)))


def E327c():
    mats = [("steel", 8.0e10, 7850.0), ("Earth mantle (seismic)", 7.0e10, 4500.0), ("white-dwarf crust", 1e22, 1e9),
            ("neutron-star crust", 1e30, 1e17)]
    rows = []
    for nm, mu, rho in mats:
        wc2 = 16 * math.pi * G * mu / c ** 2
        rows.append(dict(material=nm, mu_Pa=mu, rho=rho, omega_c=math.sqrt(wc2), period_s=2 * math.pi / math.sqrt(wc2),
                         causal_bound_omega=math.sqrt(16 * math.pi * G * rho), causal_ok=bool(mu <= rho * c * c)))
    f = 100.0
    w = 2 * math.pi * f
    wc2 = 16 * math.pi * G * 7.0e10 / c ** 2
    L = 1.2742e7
    dphi = wc2 * L / (2 * c * w)                         # = ω_c² L/(2 c² k)
    eta_eff = 7.0e10 / (300 * w)                          # recalled seismic Q ≈ 300 → η_eff = μ/(Qω)
    att = 8 * math.pi * G * eta_eff / c ** 2 * (L / c)
    eta_ss = 1e21                                         # recalled long-timescale mantle viscosity (not applicable at 100 Hz)
    att_ss = 8 * math.pi * G * eta_ss / c ** 2 * (L / c)
    return dict(rows=rows, LIGO_100Hz_through_Earth=dict(dphi_rad=dphi, amp_atten_Q300=att, amp_atten_if_eta_1e21=att_ss),
                E327c=bool(all(r["causal_ok"] for r in rows)))


def E327d():
    I_E, om_E = 8.04e37, 7.2921159e-5
    a = 6.371e6 + 642e3
    lt = G * I_E * om_E / (2 * c * c * a ** 3) * YR / MAS
    rotor = dict(I=500.0, omega=1000.0, a=1.0)
    lt_rot = G * rotor["I"] * rotor["omega"] / (2 * c * c * rotor["a"] ** 3)
    return dict(GPB_LT_mas_per_yr=lt, recalled_prediction=39.2, recalled_measurement="37.2 ± 7.2", rel=abs(lt / 39.2 - 1),
                lab_rotor=rotor, lab_rotor_rad_s=lt_rot, E327d=bool(abs(lt / 39.2 - 1) < 0.10))


def main():
    a = E327a(); print("a", a["E327a"], [(round(r["rel_w"], 8), round(r["rel_G"], 8)) for r in a["rows"]], flush=True)
    b = E327b(); print("b", b, flush=True)
    cc = E327c(); print("c", json.dumps(cc, default=float)[:600], flush=True)
    d = E327d(); print("d", d, flush=True)
    out = dict(experiment="E327", E327a=a, E327b=b, E327c=cc, E327d=d,
               H42_4=bool(a["E327a"] and b["E327b"] and cc["E327c"] and d["E327d"]))
    json.dump(out, open("../../DATA/E327_collective_gw.json", "w"), indent=1, default=float)
    print("H42_4", out["H42_4"])


if __name__ == "__main__":
    main()
