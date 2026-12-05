"""
CLAUDE-DNUM E02 — Capture étendue, aperture throughput and heat-pump optimality.

  E02-A  Kerr shadow area A(i) two ways: (1) analytic critical-curve quadrature,
         (2) independent impact-plane Monte Carlo through the radial-root classifier.
  E02-B  Capture étendue at infinity  G_inf(a) = ∫ dΩ A(i)   (Schwarzschild exact: 108 π^2 r_g^2)
  E02-C  Throughput ceilings and critical masses: NEON CP01 assumptions vs the Liouville bound
         P_rest <= (σ T^4/π) g_max^2 G_inf   (radiators whose captured rays come from past infinity)
  E02-D  Heat-pump optimality: exact first-order condition vs NEON's "T_rad,opt < T_c"
  E02-E  Historical/NEON arithmetic audit (ballast, Carnot, Kardashev, Eddington, sensible-entropy bound)

Run: python3 E02_etendue_thermo.py
Output: DATA/E02_etendue_thermo.json
"""
import json, os, sys, time, platform
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar, brentq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K

# SI constants (CODATA 2018)
SIG = 5.670374419e-8; G = 6.67430e-11; C = 2.99792458e8; MSUN = 1.98847e30
MP = 1.67262192e-27; KB = 1.380649e-23; SIGT = 6.6524587e-29; YR = 3.15576e7
RG1 = G * MSUN / C ** 2   # metres per solar mass


def shadow_area_analytic(a, inc, n=200001):
    """Area enclosed by the Kerr critical curve on the observer sky (units r_g^2)."""
    if a < 1e-12:
        return 27 * np.pi
    r1, r2 = K.r_photon_circular(a, True), K.r_photon_circular(a, False)
    r = np.linspace(r1, r2, n)
    lam = -(r ** 3 - 3 * r ** 2 + a * a * r + a * a) / (a * (r - 1))
    eta = r ** 3 * (4 * a * a - r * (r - 3) ** 2) / (a * a * (r - 1) ** 2)
    s, c = np.sin(inc), np.cos(inc)
    alpha = -lam / s
    b2 = eta + a * a * c * c - lam * lam * c * c / (s * s)
    ok = b2 >= 0
    beta = np.sqrt(np.where(ok, b2, 0.0))
    # area = 2 |∫ beta dalpha| over the valid r interval
    return float(2 * abs(np.trapezoid(beta * ok, alpha)))


def shadow_area_mc(a, inc, n=400000, seed=0):
    """Independent: classify rays from infinity on the impact plane via R(r) roots."""
    rng = np.random.default_rng(seed)
    L = 8.0   # must enclose the edge-on extreme-Kerr shadow (alpha_max ~ 7.0); 6.5 truncated it (fixed)
    al = rng.uniform(-L, L, n); be = rng.uniform(-L, L, n)
    s, c = np.sin(inc), np.cos(inc)
    lam = -al * s
    eta = be ** 2 + (al ** 2 - a * a) * c * c
    rp, _ = K.horizons(a)
    roots = K.quartic_roots(K.radial_poly(a, lam, eta))
    real = np.abs(roots.imag) <= 1e-9 * (1 + np.abs(roots.real))
    turns = np.any(real & (roots.real > rp), axis=1)
    p = (~turns).mean()
    return float(p * (2 * L) ** 2), float(np.sqrt(p * (1 - p) / n) * (2 * L) ** 2)


def e02ab():
    out = {"shadow": [], "G_inf": []}
    for a in [0.0, 0.5, 0.9, 0.998]:
        incs = np.linspace(1e-3, np.pi / 2, 61)
        A = np.array([shadow_area_analytic(a, i) for i in incs])
        for i in [np.radians(5), np.radians(45), np.radians(89.9)]:
            mc, se = shadow_area_mc(a, i)
            out["shadow"].append(dict(a=a, inc_deg=float(np.degrees(i)), analytic=shadow_area_analytic(a, i),
                                      mc=mc, mc_se=se))
            print("shadow", out["shadow"][-1], flush=True)
        Ginf = 4 * np.pi * np.trapezoid(A * np.sin(incs), incs)
        out["G_inf"].append(dict(a=a, G_inf_rg2=float(Ginf), G_inf_over_108pi2=float(Ginf / (108 * np.pi ** 2)),
                                 A_min=float(A.min()), A_max=float(A.max()),
                                 equivalent_isotropic_cross_section=float(Ginf / (4 * np.pi))))
        print("G_inf", out["G_inf"][-1], flush=True)
    return out


def e02c(Ginf_by_a, Pi_isco):
    T = 300.0
    res = {}
    # (1) NEON CP01 assumptions, recomputed
    F_neon = 0.9 * SIG * T ** 4 * np.sin(np.radians(14)) ** 2
    def M_from_area_coeff(Q, coeff):   # P = coeff * r_g^2  -> M
        return np.sqrt(Q / coeff) / RG1
    res["neon_F_cap_W_m2"] = F_neon
    res["neon_Mcrit_1e26W_300K_Msun_recomputed"] = M_from_area_coeff(1e26, F_neon * 2 * np.pi)
    res["neon_Mcrit_stated_Msun"] = 1.7e8
    # (2) Schwarzschild static Liouville ceiling: P <= sigma T^4 * 108 pi r_g^2 (g <= 1)
    coeff_schw = SIG * T ** 4 * 108 * np.pi
    res["schw_static_ceiling_coeff_W_per_rg2"] = coeff_schw
    res["schw_static_Mcrit_1e26W_300K_Msun"] = M_from_area_coeff(1e26, coeff_schw)
    # CP01 historical: shell at r=20, eps=0.9  -> 4.40e24 W claimed
    rg = 4e6 * RG1
    sin_a = 3 * np.sqrt(3) * np.sqrt(1 - 2 / 20) / 20
    res["cp01_shell_r20_capacity_W_recomputed"] = 0.9 * SIG * T ** 4 * np.sin(np.arcsin(sin_a)) ** 2 * 4 * np.pi * (20 * rg) ** 2
    res["cp01_shell_r20_capacity_W_stated"] = 4.40e24
    res["cp01_shell_area_m2_recomputed"] = 4 * np.pi * (20 * rg) ** 2
    res["cp01_one_Lsun_sink_temperature_K_recomputed"] = (3.828e26 / (0.9 * SIG * np.sin(np.arcsin(sin_a)) ** 2 * 4 * np.pi * (20 * rg) ** 2)) ** 0.25
    hosts = {"Sgr A*": 4e6, "M87*": 6.5e9, "Phoenix-class": 1e11}
    rows = []
    for name, m in hosts.items():
        rg = m * RG1
        row = dict(host=name, M=m, neon_capacity_W=2 * np.pi * rg ** 2 * F_neon,
                   schw_liouville_ceiling_W=coeff_schw * rg ** 2)
        for a, Gi in Ginf_by_a.items():
            row[f"kerr_a{a}_liouville_ceiling_gmax1_W"] = SIG * T ** 4 / np.pi * Gi * rg ** 2
        rows.append(row)
    res["hosts"] = rows
    # Per-area flux at the ISCO ring with the best planar captured projected solid angle
    res["isco_best_planar_Pi_sr"] = Pi_isco
    res["isco_best_planar_flux_W_m2_eps0.9"] = 0.9 * SIG * T ** 4 * Pi_isco / np.pi
    res["isco_flux_gain_vs_14deg_cone"] = (Pi_isco / np.pi) / np.sin(np.radians(14)) ** 2
    # temperature needed at Sgr A* for 1e26 W under the Schwarzschild static ceiling
    rg = 4e6 * RG1
    res["sgrA_T_needed_for_1e26W_under_schw_ceiling_K"] = (1e26 / (SIG * 108 * np.pi * rg ** 2)) ** 0.25
    return res


def e02d():
    """Minimise W_tot(T) = W_pump + mu*sigA*A(T), A = (Q+W_pump)/F(T), F = k T^4, T >= T_c."""
    out = []
    Tc, eta = 300.0, 0.75
    k = 0.9 * SIG * np.sin(np.radians(14)) ** 2     # NEON's aperture flux coefficient
    Fc = k * Tc ** 4
    crit = Fc / (4 * eta - 1)                       # pumping beneficial iff mu*sigA > crit
    for musig in [0.02, 0.2, 2.0, crit * 0.999, crit * 1.001, 20.0, 200.0]:
        def W(T):
            Wp = (T / Tc - 1) / eta
            return Wp + musig * (1 + Wp) / (k * T ** 4)     # per unit Q
        r = minimize_scalar(W, bounds=(Tc, 20 * Tc), method="bounded", options=dict(xatol=1e-6))
        out.append(dict(mu_sigmaA_W_m2=musig, T_opt_K=float(r.x), W_tot_over_Q=float(r.fun),
                        W_at_Tc_over_Q=float(W(Tc)), pumping_beneficial_predicted=bool(musig > crit),
                        pumping_beneficial_found=bool(r.x > Tc + 1e-3)))
    return dict(T_c=Tc, eta=eta, F_c_W_m2=Fc, critical_mu_sigmaA_W_m2=crit,
                cp03_mu_sigmaA_W_m2=0.01 * 2, scans=out)


def e02e():
    out = {}
    out["kardashev_1e26"] = (np.log10(1e26) - 6) / 10
    out["ballast_kg_s_1e26W_1MJkg"] = 1e26 / 1e6
    out["ballast_Msun_yr"] = 1e26 / 1e6 * YR / MSUN
    out["carnot_lift_300K_to_1e9K_W_per_Q"] = 1e9 / 300 - 1
    out["T1500_flux_ratio"] = (1500 / 300) ** 4
    out["T1500_flux_W_m2_14deg_eps0.9"] = 0.9 * SIG * 1500 ** 4 * np.sin(np.radians(14)) ** 2
    out["tidal_ratio_sgr_to_1e11"] = (1e11 / 4e6) ** 2
    LEdd = 4 * np.pi * G * 4e6 * MSUN * MP * C / SIGT
    out["LEdd_sgrA_W"] = LEdd
    Mdot = 1e-6 * LEdd / C ** 2
    out["mdot0_1e-6_kg_s"] = Mdot
    out["mdot0_1e-6_Msun_yr"] = Mdot * YR / MSUN
    cp = 2.5 * KB / MP
    Ma = 0.2 * Mdot
    Qhot = Ma * cp * (1.1e9 - 1e9)
    Qcold = 300 * Ma * cp * np.log(1.1)
    out["cp03_hot_stream_enthalpy_W_recomputed"] = Qhot
    out["cp03_hot_stream_enthalpy_W_stated"] = 2.31e26
    out["cp03_cold_entropy_acceptance_W_recomputed"] = Qcold
    out["cp03_cold_entropy_acceptance_W_stated"] = 6.60e19
    out["sgrA_accretion_vs_ballast_ratio_at_1e-8Msun_yr"] = out["ballast_Msun_yr"] / 1e-8
    out["peters_tGW_yr_1000rg"] = 5 / 256 * C ** 5 * (1000 * 4e6 * RG1) ** 4 / (G ** 3 * 4e6 * MSUN * 10 * MSUN * (4e6 + 10) * MSUN) / YR
    out["peters_tGW_yr_100rg"] = out["peters_tGW_yr_1000rg"] / 1e4
    out["ring_period_days_1000rg"] = 2 * np.pi * 1000 ** 1.5 * 4e6 * RG1 / C / 86400
    out["ring12_binding_J"] = 12 * 10 * MSUN * C ** 2 / 2000
    out["ring_N_for_mu_2.5e-6"] = (2.299 / 2.5e-6) ** (1 / 3)
    out["ring_N_for_mu_2.5e-4"] = (2.299 / 2.5e-4) ** (1 / 3)
    out["earth_intercept_W"] = 1361 * np.pi * 6.371e6 ** 2
    out["solar_flux_0.5AU_W_m2"] = 1361 * 4
    out["gaia_bh1_light_years_480pc"] = 480 * 3.26156
    out["reversible_1e19_fits_under_neon_sgrA_cap"] = 1e19 < 5.30e21
    out["neon_stellar_bh_10Msun_capacity_W"] = 2 * np.pi * (10 * RG1) ** 2 * 0.9 * SIG * 300 ** 4 * np.sin(np.radians(14)) ** 2
    out["cp02_10000_sinks_W_under_neon_formula"] = 1e4 * out["neon_stellar_bh_10Msun_capacity_W"]
    return out


if __name__ == "__main__":
    t0 = time.time()
    OUT = dict(experiment="E02", python=platform.python_version(), numpy=np.__version__,
               started=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    OUT["E02-AB"] = e02ab()
    Ginf = {g["a"]: g["G_inf_rg2"] for g in OUT["E02-AB"]["G_inf"]}
    Pi_isco = None
    p = os.path.join(ROOT, "DATA", "E01_vacuum_transport.json")
    if os.path.exists(p):
        h = json.load(open(p))["E01-H"]
        Pi_isco = [x for x in h if x["frame"] == "circular"][0]["Pi_best_sr"]
    OUT["E02-C"] = e02c(Ginf, Pi_isco if Pi_isco else 3.03)
    OUT["E02-D"] = e02d()
    OUT["E02-E"] = e02e()
    OUT["wall_s"] = time.time() - t0
    json.dump(OUT, open(os.path.join(ROOT, "DATA", "E02_etendue_thermo.json"), "w"), indent=1, default=float)
    print(json.dumps(OUT["E02-C"], indent=1, default=float))
    print(json.dumps(OUT["E02-D"], indent=1, default=float))
    print(json.dumps(OUT["E02-E"], indent=1, default=float))
