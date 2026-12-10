"""
CLAUDE-DNUM E102 — gravitational entropy infrastructure: verification of PR06.2/PR06.4/PR06.5 numbers, reconciliation of
CP20's "P_sink <= 108 pi sigma T_inf^4 r_g^2" (CL-152) with the historical Class I / Class II bounds (E08, CL-08/CL-09),
fixed-local vs fixed-Tolman temperature, Kerr, directional radiators and finite coverage, environment, attainable fraction
(Verification Order 06 item 3; Priority A).

Units: x = r/r_g (r_g = GM/c^2), N = sqrt(1 - 2/x). Powers are Killing powers (per unit Killing time, energy at infinity):
the "world-tube" normalization of E08.
A  PR06 widgets: M_min = (c^2/G) sqrt(P/(108 pi sigma T^4)); host fractions; scaling table; Kardashev (Sagan) index;
   erasure widget; deposited-mass widget.
B  Static inward-facing closed enclosure at x (E08-A closed forms):
     fixed LOCAL T:   P/(pi sigma T^4 r_g^2) = 108 (1 - 2/x)^2 (x >= 3);  4 x (x - 2) (2 < x < 3)  [max over x: 108 as x -> inf]
                      global over any static distribution: 112 (Class I 108 + Class II 4; E08-B, CL-08)
     fixed TOLMAN T_inf (= T_loc N): 108 (x >= 3);  4 x^3/(x - 2) (2 < x < 3)  -> diverges at the horizon (E08, C02-5)
     outward face inside the photon sphere (Class II): adds 4 x^3 (1 - 27 (x-2)/x^3)/(x - 2) at fixed T_inf.
   Static support: a thin DEC shell needs p_t/sigma = 1/(2(x-2)) <= 1 (E08-C; = E93 light-shell x/(4(1-x)) with 2m/r = 2/x)
   => x >= 5/2 => at fixed T_inf the static-DEC maximum is 125 (one-sided) and 142 (two-sided), i.e. 1.157x and 1.315x of 108.
   Orbiting radiators exist only for x > 3: Class I only, 108 exactly.
   => CL-152 is a bound for Class I channels (radiators at or outside the photon sphere, orbiting or static), not a global bound.
C  Kerr: shadow area A(i) from the photon-orbit parameters (Bardeen), averaged over isotropic directions:
   P_cap = 4 <A> sigma T_inf^4; captured angular momentum per unit captured energy <xi> (spin-down of the host).
D  Directional radiators and coverage (etendue): local capture half-angle sin(theta_c) = sqrt(27) N/x for x >= 3. A Lambertian
   panel facing the hole sends only sin^2(theta_c) of its power into the hole; an ideal concentrator (CPC) sends all of it
   but needs aperture A_rad/sin^2(theta_c). Summed over a closed sphere both give 108 (etendue conservation): optics cannot
   raise the ceiling, only the captured fraction of partial coverage.
E  Environment: external radiation u_env loads the enclosure; a radiator facing the hole at T_r needs the leakage of the
   outer shield to satisfy eps_eff c u_env/4 << sigma T_r^4; effective environmental floor T_env = (eps_eff c u_env/(4 sigma))^(1/4).
   Electron-scattering depth of a starved hot flow (order of magnitude).
F  Attainable fraction (Monte Carlo, model): coverage, optical efficiency, host luminosity load, environmental load, support
   class (static x>=2.5 vs orbiting x>3).
Output: DATA/E102_entropy_sink_reconciliation.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G = 6.67430e-11; c = 2.99792458e8; SB = 5.670374419e-8; kB = 1.380649e-23; Msun = 1.98892e30; Mearth = 5.9722e24
yr = 3.15576e7; aRAD = 4 * SB / c
out = dict(experiment="E102", python=platform.python_version())
rg = lambda M: G * M * Msun / c**2
Mmin = lambda P, T, A=108 * np.pi: c**2 / G * np.sqrt(P / (A * SB * T**4)) / Msun
# ---------------- A: PR06 widgets
A = dict(M_min_1e26_300K=Mmin(1e26, 300.0))
A["table_300K"] = {f"1e{e}": Mmin(10.0**e, 300.0) for e in (16, 20, 24, 26, 28, 32, 36)}
A["fractions_1e26_300K"] = {name: min(1.0, (M / A["M_min_1e26_300K"])**2) for name, M in
                            [("stellar 10", 10.0), ("IMBH 1e4", 1e4), ("Sgr A* 4.0e6", 4.0e6), ("Sgr A* 4.3e6 (PR06)", 4.3e6), ("M87* 6.5e9", 6.5e9)]}
A["sagan_K_1e26"] = (np.log10(1e26) - 6) / 10
M9 = 1e9
P1K = 108 * np.pi * SB * 1.0**4 * rg(M9)**2
A["erasure_widget"] = dict(E_bit_1K=kB * np.log(2), P_cap_W=P1K, Ndot=P1K / (kB * np.log(2)),
                           formula_check=108 * np.pi * SB * G**2 / (c**4 * kB * np.log(2)) * (M9 * Msun)**2 * 1.0**3,
                           ratio_to_CMB=1 / 2.7255)
A["deposited_mass"] = dict(Mdot_kg_s=1e26 / c**2, M_1Gyr_Mearth=1e26 / c**2 * 1e9 * yr / Mearth)
out["A_PR06_widgets"] = A
print(A)
# ---------------- B: static enclosures
def P_local(x):           # inward face, fixed local T, units pi sigma T^4 r_g^2
    return 108 * (1 - 2 / x)**2 if x >= 3 else 4 * x * (x - 2)
def P_tolman(x):          # inward face, fixed T_inf
    return 108.0 if x >= 3 else 4 * x**3 / (x - 2)
def P_tolman_out(x):      # outward face Class II, fixed T_inf (only inside photon sphere)
    return 0.0 if x >= 3 else 4 * x**3 * (1 - 27 * (x - 2) / x**3) / (x - 2)
rows = []
for x in [2.05, 2.2, 2.5, 2.75, 3.0, 4.0, 6.0, 10.0, 100.0]:
    rows.append(dict(x=x, local=P_local(x), tolman_in=P_tolman(x), tolman_out=P_tolman_out(x),
                     pt_over_sigma=1 / (2 * (x - 2)), DEC_static=bool(1 / (2 * (x - 2)) <= 1), orbit_exists=bool(x > 3)))
xs = 2.5
out["B_enclosures"] = dict(rows=rows, units="pi sigma T^4 r_g^2 (Killing power)",
    static_DEC_limit_x=xs, tolman_one_sided_at_limit=P_tolman(xs), tolman_two_sided_at_limit=P_tolman(xs) + P_tolman_out(xs),
    ratio_one_sided=P_tolman(xs) / 108, ratio_two_sided=(P_tolman(xs) + P_tolman_out(xs)) / 108,
    local_T_global_bound=112, M_min_factor_static_DEC=np.sqrt(108 / (P_tolman(xs) + P_tolman_out(xs))),
    verdict="CL-152 holds for Class I channels (radiators at x >= 3, static or orbiting, or an enclosure fed at fixed T_inf from "
            "outside the photon sphere). At fixed T_inf a static DEC enclosure inside the photon sphere exceeds it by up to "
            "1.157x (one-sided) / 1.315x (two-sided); at fixed local T the global bound is 112 (E08). Without the DEC the Tolman "
            "capacity is unbounded but cannot be statically supported.")
print(out["B_enclosures"]["tolman_one_sided_at_limit"], out["B_enclosures"]["tolman_two_sided_at_limit"])
# check of the closed form at x < 3 by direct counting: all inward local directions fall in => inward face = full hemisphere
out["B_check_inward_hemisphere"] = [dict(x=x, direct=4 * x**2 * (1 - 2 / x), closed=P_local(x)) for x in (2.2, 2.6, 2.9)]
# ---------------- C: Kerr shadow
def shadow_area(a, inc, n=6000):
    if a < 1e-9:
        return 27 * np.pi, 0.0
    r1 = 2 * (1 + np.cos(2 / 3 * np.arccos(-a))); r2 = 2 * (1 + np.cos(2 / 3 * np.arccos(a)))
    r = np.linspace(r1, r2, n)
    xi = (r**2 * (3 - r) - a**2 * (r + 1)) / (a * (r - 1))
    eta = r**3 * (4 * a**2 - r * (r - 3)**2) / (a**2 * (r - 1)**2)
    b2 = eta + a**2 * np.cos(inc)**2 - xi**2 / np.tan(inc)**2
    m = b2 >= 0
    al = -xi[m] / np.sin(inc); be = np.sqrt(b2[m])
    o = np.argsort(al); al, be, xs_ = al[o], be[o], xi[m][o]
    area = 2 * np.trapezoid(be, al)
    Lz = 2 * np.trapezoid(be * (-al * np.sin(inc)), al)          # integral of xi over the shadow
    return area, Lz
kerr = []
incs = np.linspace(0.02, np.pi / 2, 400)
for a in [0.0, 0.5, 0.9, 0.998, 0.9999]:
    vals = np.array([shadow_area(a, i) for i in incs])
    w = np.sin(incs)
    Aavg = np.trapezoid(vals[:, 0] * w, incs) / np.trapezoid(w, incs)
    Lavg = np.trapezoid(vals[:, 1] * w, incs) / np.trapezoid(vals[:, 0] * w, incs)
    kerr.append(dict(a=a, mean_shadow_area_over_pi=Aavg / np.pi, capacity_over_108pi=4 * Aavg / (108 * np.pi),
                     mean_xi_captured=Lavg, area_equatorial=shadow_area(a, np.pi / 2)[0] / np.pi))
out["C_kerr"] = dict(rows=kerr, note="capacity = 4 <A> sigma T_inf^4 (r_g units); <xi> = captured L_z per captured energy (units r_g): "
                     "negative => an isotropic bath spins the hole down (geometric optics; superradiance ignored)")
print(kerr)
# ---------------- D: directional radiators / coverage
D = []
for x in [3.0, 6.0, 30.0, 300.0, 3e4]:
    N = np.sqrt(1 - 2 / x); s2 = 27 * N**2 / x**2
    D.append(dict(x=x, sin2_theta_c=s2, lambertian_captured_fraction=s2,
                  closed_sphere_capacity_local_T=4 * x**2 * s2 * N**2, cpc_aperture_per_radiating_area=1 / s2,
                  aperture_area_full_sphere_rg2=4 * np.pi * x**2))
out["D_directional"] = dict(rows=D, statement="closed sphere of Lambertian panels or of CPCs both give 108 (1-2/x)^2 at local T "
                            "(etendue); partial coverage f gives f times the capacity only with concentrators; with Lambertian "
                            "panels the captured fraction of emitted power is sin^2(theta_c) and the rest escapes.")
# ---------------- E: environment
ev = 1.602176634e-19 * 1e6     # eV/cm^3 -> J/m^3
envs = {"CMB only (intergalactic)": 0.26 * ev, "Milky Way disc ISRF + CMB": 1.26 * ev,
        "galactic nucleus, 1e3 eV/cm^3 (order of magnitude)": 1e3 * ev, "galactic nucleus, 1e5 eV/cm^3 (order of magnitude)": 1e5 * ev}
E = []
for name, u in envs.items():
    for eps in (1e-2, 1e-4, 1e-6):
        E.append(dict(environment=name, u_J_m3=u, eps_eff=eps, T_env_floor_K=(eps * c * u / (4 * SB))**0.25,
                      black_equivalent_T_K=(c * u / (4 * SB))**0.25))
# hot-flow electron-scattering depth at r = 10 r_g (order of magnitude): rho = Mdot/(4 pi r^2 v_ff)
sT = 6.6524587e-29; mp = 1.67262192e-27
tau = []
for M in (4.3e6, 6.5e9):
    LEdd = 1.26e31 * M
    for lam in (1e-11, 1e-9, 1e-7):
        Mdot = lam * LEdd / (0.1 * c**2); r = 10 * rg(M); vff = c * np.sqrt(2 / 10)
        n = Mdot / (4 * np.pi * r**2 * vff * mp)
        tau.append(dict(M_Msun=M, eddington_ratio=lam, tau_es_10rg=n * sT * r))
out["E_environment"] = dict(rows=E, tau_es=tau, note="thermal-IR radiators: free-free and dust opacities of a starved flow are not modelled; "
                            "the nucleus radiation densities are order-of-magnitude placeholders (sources not recovered)")
# ---------------- F: attainable fraction (model Monte Carlo)
rng = np.random.default_rng(102)
n = 20000
cov = rng.uniform(0.5, 0.99, n); opt = rng.uniform(0.7, 0.98, n); leak = 10**rng.uniform(-4, -1, n)
host = 10**rng.uniform(-3, 0, n) * 0.1        # host luminosity as a fraction of capacity (starved hosts)
env_load = 10**rng.uniform(-6, -1, n)         # external load absorbed by the enclosure, fraction of capacity
frac = np.clip(cov * opt * (1 - leak) - host - env_load, 0, 1)
out["F_attainable"] = dict(p5=float(np.percentile(frac, 5)), p50=float(np.median(frac)), p95=float(np.percentile(frac, 95)),
                           model="fraction of the Class I ideal = coverage x optical efficiency x (1 - leakage) - host load - environmental load",
                           ranges=dict(coverage=[0.5, 0.99], optical=[0.7, 0.98], leakage=[1e-4, 0.1], host=[1e-4, 0.1], env=[1e-6, 0.1]),
                           caveat="ranges are assumptions, not data; the static-inside-photon-sphere bonus (<= 1.315x) is excluded")
# fixed local temperature: required mass vs radiator radius
loc = []
for x in [3.0, 6.0, 30.0, 300.0]:
    fac = (1 - 2 / x)**2
    loc.append(dict(x=x, capacity_fraction_of_108pi=fac, M_min_1e26_300K_local=Mmin(1e26, 300.0) / np.sqrt(fac),
                    aperture_area_m2=4 * np.pi * (x * rg(Mmin(1e26, 300.0) / np.sqrt(fac)))**2))
out["F_local_temperature"] = loc
out["verdict"] = ("PR06 widget arithmetic verified. The 108 pi law is the Class I (photon-sphere-and-outside) capacity: exact for any "
                  "closed enclosure at x >= 3 at fixed T_inf, and the limit x -> inf at fixed local T. Historical global bounds: "
                  "112 pi at fixed local T (E08); unbounded at fixed T_inf without support; 125-142 pi with DEC static support. "
                  "Kerr reduces the capacity (a = 0.998: see C) and an isotropic bath spins the host down. Optics cannot raise the "
                  "ceiling; partial coverage needs concentrators to avoid leakage. Environmental radiation in galactic nuclei, not "
                  "the hole, sets the coldest usable radiator temperature.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E102_entropy_sink_reconciliation.json"), "w"), indent=1, default=float)
print(out["F_attainable"], loc)
