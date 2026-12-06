"""
CLAUDE-DNUM E98 — continuous black-hole host mass 1..1e11 M_sun: energy sources, entropy sinks and observability
(Verification Order 05 items 5-6, primary; PR05.4).

A  PR05.4 geometric scaling: open radiator sphere at fixed r/r_g, fixed power: T ∝ M^{-1/2}; reproduced from the E90 reference.
B  Relativistic capture by ray tracing (Schwarzschild, geometric optics). Emitter at r = lam GM/c^2, isotropic in its rest frame,
   either static or on a circular geodesic (local speed v = sqrt(M/(r-2M)), r > 3M). Static-frame angle psi from the outward radial:
   impact parameter b = r sin psi / sqrt(1-2M/r); for r > 3M a photon is captured iff it is ingoing and b < 3 sqrt3 M
   (inside 3M: captured unless outgoing with b < 3 sqrt3 M). Energy weighting uses the Doppler factor. Monte Carlo, 4e5 photons.
C  Enclosed-cavity bound (new, exact in geometric optics): radiation that reaches the hole has specific intensity I_nu/nu^3
   conserved along rays, so it cannot exceed a blackbody at T_inf = N T_loc of the hottest radiator; the hole absorbs a
   blackbody field through its capture cross-section 27 pi M^2 from all directions:
        P_sink <= 4 sigma T_inf^4 * 27 pi (GM/c^2)^2 = 108 pi sigma T_inf^4 (GM/c^2)^2.
   (Wavelengths >~ r_g are suppressed further — greybody — irrelevant for thermal IR and M >~ 1e-3 M_sun.) Equality needs a radiator
   enclosure around the hole (all non-captured rays return to the enclosure). Hence, at fixed P, T_inf ∝ M^{-1/2} exactly.
D  Host-mass optimiser: for P = 1.1e26 W waste heat and material limits T_max in {300, 1000, 2000} K: hidden fraction,
   enclosure radius (>= 10 r_g and tidal limit), enclosure mass (areal density 1 kg/m^2), replacement, static-support acceleration,
   tidal gradient, light-crossing latency, host-luminosity limit (Eddington ratio) for which the enclosure still dumps P,
   natural Bondi supply vs the jet requirement, spin-reservoir lifetime, distance to the nearest host of that class.
E  Observability: escaping waste heat, WISE W3 1 mJy distance, confusion with the host's natural luminosity, angular size, and the
   'dark nucleus' signature of an enclosed hole.
Output: DATA/E98_host_mass_entropy_sinks.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
c, G, sig, Msun, yr, pc, h, kB = 2.99792458e8, 6.67430e-11, 5.670374419e-8, 1.98892e30, 3.15576e7, 3.0857e16, 6.62607015e-34, 1.380649e-23
Mearth = 5.9722e24
P = 1.1e26
out = dict(experiment="E98", python=platform.python_version(), P_waste_W=P)
rg = lambda M: G * M * Msun / c**2

# ---------------- A: PR05.4 table
ref_T, ref_M = 6.0e5, 12.0
out["A_PR05_scaling"] = [dict(M_Msun=M, T_K=ref_T * (ref_M / M)**0.5) for M in [12, 1e3, 1e5, 4e6, 1e8, 1e9]]

# ---------------- B: capture by ray tracing
rng = np.random.default_rng(98)
def capture(lam, orbiting, N=400000):
    M = 1.0; r = lam * M; f = 1 - 2 * M / r
    mu = rng.uniform(-1, 1, N); ph = rng.uniform(0, 2 * np.pi, N)
    # rest-frame direction: (n_r, n_phi, n_theta)
    nr, nphi, nth = mu, np.sqrt(1 - mu**2) * np.cos(ph), np.sqrt(1 - mu**2) * np.sin(ph)
    w = np.ones(N)
    if orbiting:
        if r <= 3 * M: return np.nan
        v = np.sqrt(M / (r - 2 * M)); gam = 1 / np.sqrt(1 - v**2)
        D = gam * (1 + v * nphi)                 # energy in the static frame / energy in the rest frame
        nphi_s = (nphi + v) / (1 + v * nphi); nr_s = nr / D; nth_s = nth / D
        nr, nphi, nth, w = nr_s, nphi_s, nth_s, D
    sinpsi = np.sqrt(np.clip(1 - nr**2, 0, 1))
    b = r * sinpsi / np.sqrt(f); bc = 3 * np.sqrt(3) * M
    if r > 3 * M: cap = (nr < 0) & (b < bc)
    else: cap = ~((nr > 0) & (b < bc))
    return float(np.sum(w * cap) / np.sum(w))
lams = [2.2, 3, 4, 6, 10, 30, 100, 1e3]
capB = [dict(r_over_rg=l, static=capture(l, False), orbiting=capture(l, True),
             analytic_static=float((1 - np.sqrt(1 - min(1, 27 * (1 - 2 / l) / l**2))) / 2) if l >= 3 else None) for l in lams]
out["B_capture_raytrace"] = capB
print(capB)

# ---------------- C: enclosure bound
def P_sink(M, T): return 108 * np.pi * sig * T**4 * rg(M)**2
def T_req(M, Pw=P): return (Pw / (108 * np.pi * sig * rg(M)**2))**0.25
def M_min(T, Pw=P): return np.sqrt(Pw / (108 * np.pi * sig * T**4)) * c**2 / G / Msun
out["C_enclosure_bound"] = dict(formula="P_sink <= 108 pi sigma T_inf^4 (GM/c^2)^2",
    T_required_K={f"{M:g}": T_req(M) for M in [12, 1e3, 1e5, 4e6, 1e8, 1e9, 1e10, 1e11]},
    M_min_Msun={f"T={T:g}K": M_min(T) for T in [2.7255, 30, 60, 300, 1000, 2000]},
    PR05_table_vs_bound=[dict(M_Msun=r["M_Msun"], PR05_T=r["T_K"], enclosure_T=T_req(r["M_Msun"]), ratio=r["T_K"] / T_req(r["M_Msun"])) for r in out["A_PR05_scaling"]])
print(out["C_enclosure_bound"]["M_min_Msun"])

# ---------------- D: host-mass optimiser
def Ledd(M): return 1.26e31 * M
def bondi(M, n, cs): return 4 * np.pi * 1.12 * (G * M * Msun)**2 * n * 1e6 * 1.6726e-27 / (cs * 1e3)**3
ENV = [  # (class, M range, n_cm3, cs_kms, nearest host distance pc, natural Eddington-ratio range)
    ("stellar", (1, 100), (0.1, 100), (10, 30), 10.0, (1e-12, 1e-6)),
    ("intermediate", (1e2, 1e5), (0.1, 1), (10, 30), 3e3, (1e-12, 1e-6)),
    ("supermassive", (1e5, 1e9), (1, 1e3), (300, 1000), 8.2e3, (1e-9, 1e-1)),
    ("ultramassive", (1e9, 1e11), (0.1, 10), (500, 1000), 1.6e7, (1e-7, 1e-2))]
def env_of(M):
    for e in ENV:
        if e[1][0] <= M < e[1][1] * 1.0000001: return e
    return ENV[-1]
rows = []
for M in np.logspace(0, 11, 45):
    e = env_of(M); r_g = rg(M)
    row = dict(M_Msun=float(M), cls=e[0], r_g_m=r_g)
    for Tm in (300.0, 1000.0, 2000.0):
        cap = P_sink(M, Tm)
        row[f"hidden_fraction_T{int(Tm)}"] = float(min(1.0, cap / P))
        row[f"L_host_max_W_T{int(Tm)}"] = float(max(0.0, cap - P))
        row[f"eddington_ratio_max_T{int(Tm)}"] = float(max(0.0, cap - P) / Ledd(M))
    row["T_required_K"] = float(T_req(M))
    # enclosure: radius >= 10 r_g and tidal gradient <= 1 m/s^2 per km; mass 1 kg/m^2; static support at that radius
    R_t = (2 * G * M * Msun * 1e3 / 1.0)**(1 / 3)
    R = max(10 * r_g, R_t)
    row.update(R_enclosure_m=R, R_over_rg=R / r_g, enclosure_mass_Mearth=4 * np.pi * R**2 * 1.0 / Mearth,
               replacement_1Gyr_Mearth=4 * np.pi * R**2 / Mearth * 0.05 * 1e9 / 3e4,
               static_accel_m_s2=G * M * Msun / (R**2 * np.sqrt(1 - 2 * r_g / R)),
               tidal_m_s2_per_km=2 * G * M * Msun * 1e3 / R**3, latency_s=2 * R / c,
               orbital_period_s=2 * np.pi * np.sqrt(R**3 / (G * M * Msun)))
    # supply: jet requirement vs Bondi range; natural luminosity range; spin reservoir
    mreq = P / (1.0 * c**2)
    mb_lo, mb_hi = bondi(M, e[2][0], e[3][1]), bondi(M, e[2][1], e[3][0])
    row.update(mdot_jet_kg_s=mreq, bondi_kg_s=(mb_lo, mb_hi), natural_supply_fraction=(min(1, mb_lo / mreq), min(1, mb_hi / mreq)),
               natural_L_W=(e[5][0] * Ledd(M), e[5][1] * Ledd(M)),
               spin_reservoir_yr=0.29 * M * Msun * c**2 / P / yr, nearest_host_pc=e[4])
    # enclosure compatible with the class's natural luminosity? (enclosure cuts external supply; inner residual flow ignored)
    row["dark_sink_possible_T300_quiescent"] = bool(row["L_host_max_W_T300"] >= row["natural_L_W"][0])
    row["dark_sink_possible_T300_typical"] = bool(row["L_host_max_W_T300"] >= np.sqrt(row["natural_L_W"][0] * row["natural_L_W"][1]))
    rows.append(row)
out["D_host_mass"] = rows
thr = {f"T={T}": float(M_min(T)) for T in (300, 1000, 2000)}
out["D_thresholds_Msun_full_hiding"] = thr
print(thr)

# ---------------- E: observability across host mass
def W3_dist_pc(Lw, T):
    nu = c / 12e-6; x = h * nu / (kB * T)
    Lnu = Lw * np.pi * (2 * h * nu**3 / c**2) / np.expm1(x) / (sig * T**4)
    return np.sqrt(Lnu / (4 * np.pi * 1e-29)) / pc
obs = []
for r in rows[::4]:
    M = r["M_Msun"]
    for Tm in (300.0, 1000.0):
        f_h = r[f"hidden_fraction_T{int(Tm)}"]; Pesc = P * (1 - f_h)
        d = W3_dist_pc(Pesc, Tm) if Pesc > 0 else 0.0
        Lnat = np.sqrt(r["natural_L_W"][0] * r["natural_L_W"][1])
        obs.append(dict(M_Msun=M, T=Tm, hidden=f_h, P_escape_W=Pesc, W3_1mJy_pc=d, nearest_host_pc=r["nearest_host_pc"],
                        detectable_at_nearest_host=bool(d >= r["nearest_host_pc"]),
                        escape_over_natural_host=Pesc / Lnat if Lnat > 0 else None,
                        enclosure_angular_size_arcsec_at_nearest=2 * r["R_enclosure_m"] / (r["nearest_host_pc"] * pc) * 206265))
out["E_observability"] = dict(rows=obs, signatures=[
    "full enclosure: the escaping waste heat vanishes; what remains is a hole whose emission is far below its Bondi prediction "
    "('dark nucleus'); natural radiatively inefficient flows already reach L/(Mdot_B c^2) ~ 1e-6 (Sgr A*-like), so attribution needs "
    "emission limits well below natural RIAF levels or a missing jet/variability signature",
    "partial enclosure: escaping heat at T_max; compare with the host's natural luminosity (confusion) and the W3 horizon",
    "the enclosure's own mass (<< hole mass) is dynamically invisible; occultation of background sources or lensed rings is the "
    "direct geometric signature (not modelled)"])
json.dump(out, open(os.path.join(ROOT, "DATA", "E98_host_mass_entropy_sinks.json"), "w"), indent=1, default=float)
for r in rows[::4]:
    print(f"{r['M_Msun']:.1e} {r['cls']:12s} hide300={r['hidden_fraction_T300']:.2e} Treq={r['T_required_K']:.3g} Lmax300/Ledd={r['eddington_ratio_max_T300']:.1e} "
          f"R/rg={r['R_over_rg']:.3g} mass={r['enclosure_mass_Mearth']:.2e} lat={r['latency_s']:.2e} supply={r['natural_supply_fraction'][0]:.1e}-{r['natural_supply_fraction'][1]:.1e} dark_q={r['dark_sink_possible_T300_quiescent']}")
