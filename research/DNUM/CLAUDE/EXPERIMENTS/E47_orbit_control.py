"""
CLAUDE-DNUM E47 — Directive 16 item 4: closed-loop station keeping on bound-unstable prograde Kerr circular orbits
(r_mb < r < r_isco), with disturbances, navigation noise, sampling, propulsion and lifecycle cost.

1  Orbit data. Equatorial timelike radial equation (r^2 dr/dtau)^2 = R(r) = [E(r^2+a^2) - aL]^2 - Delta[r^2 + (L-aE)^2];
   at a circular orbit R = R' = 0 and the proper-time Lyapunov exponent is lambda_tau = sqrt(R''(r0) / (2 r0^4)).
   Checked against the Schwarzschild closed form sqrt((6 - r)/(r^3 (r - 3))). D = dt/dtau from dnum.kerr.
2  Control problem (radial unstable mode, proper time, local proper length): x'' = lambda^2 x + u + w,
   y_k = x(t_k) + v_k. w white with two-sided PSD S_w (m^2 s^-3); v ~ N(0, sigma_m^2); sample interval dt.
   Discrete LQG (Kalman + LQR, control-effort-weighted). Simulated; reports E|u| (= Delta-v rate, m/s per proper s).
   Dimensionless scaling: E|u| = lambda^2 sigma_m * g(lambda dt, S_w / (lambda^3 sigma_m^2)).
   Plus a secular term: drag must be cancelled in full (it changes E and L); radial pressure shifts the equilibrium only.
3  Sgr A* environment (ASSUMPTIONS, scanned): electron density n_e = 1e5-1e8 cm^-3 near the ISCO (RIAF range), relative
   gas speed 0.1-0.3 c, area-to-mass A/m = 1e-4-1e-2 m^2/kg, luminosity 1e29 W (Sgr A* order) with flare fluctuations
   of 100 % rms on a t_g correlation time.
4  Lifecycle: propellant fraction per proper year exp(-dv_yr / v_e) for ion (5e4 m/s), fusion (1e7 m/s) and photon (c)
   exhaust; photon-rocket power per kg = a c. Loss-of-control time t_loss = ln(dr_tol / sigma) / lambda.
   Comparison with hovering at the same D (proper acceleration of a static observer).
Output: DATA/E47_orbit_control.json
"""
import json, os, sys, platform
import numpy as np
from scipy.linalg import solve_discrete_are, expm

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K
G, c, Msun = 6.67430e-11, 2.99792458e8, 1.98892e30
MSGR = 4.15e6 * Msun; tg = G * MSGR / c**3; rg = G * MSGR / c**2
out = dict(experiment="E47", python=platform.python_version(), Sgr_tg_s=tg)

def Rpoly(r, a, E, L):
    Delta = r * r - 2 * r + a * a
    return (E * (r * r + a * a) - a * L)**2 - Delta * (r * r + (L - a * E)**2)
def lam_tau(r, a):
    E, L = K.circular_E_L(r, a)
    h = 1e-4 * r
    R2 = (Rpoly(r + h, a, E, L) - 2 * Rpoly(r, a, E, L) + Rpoly(r - h, a, E, L)) / h**2
    return np.sqrt(max(R2, 0) / (2 * r**4))
chk = [dict(r=r, numeric=lam_tau(r, 0.0), closed=np.sqrt((6 - r) / (r**3 * (r - 3)))) for r in [4.2, 5.0, 5.8]]
out["check_schwarzschild"] = chk

def r_mb(a): return 2 - a + 2 * np.sqrt(1 - a)
orbits = {}
for a in [0.0, 0.9, 0.998, 0.9999]:
    rmb, ris = r_mb(a), K.r_isco(a)
    rows = []
    for f in [0.02, 0.1, 0.3, 0.6, 0.9]:
        r = rmb + f * (ris - rmb)
        D = 1 / K.clock_rate_circular(r, a); lt = lam_tau(r, a)
        E, L = K.circular_E_L(r, a)
        rows.append(dict(frac=f, r=r, D=D, E=E, lambda_tau_per_M=lt, efold_proper_s_Sgr=tg / lt,
                         efold_coord_s_Sgr=tg * D / lt, width_to_isco_m=(ris - r) * rg))
    orbits[f"a={a}"] = rows
out["orbits"] = orbits

# ---------------- LQG simulation (dimensionless: lambda = 1, sigma_m = 1)
def lqg_cost(ldt, Sw_hat, n=40000, seed=0, rho=1e-2):
    A = np.array([[0, 1], [1, 0]], float)
    Ad = expm(A * ldt)
    # input: impulsive delta-v at sample instants (B = [0,1]); process noise covariance from white accel
    Bd = np.array([[0.0], [1.0]])
    # Qd = int e^{As} [0 0;0 Sw] e^{A's} ds
    ss = np.linspace(0, ldt, 201); Qd = np.zeros((2, 2))
    for i in range(200):
        s = 0.5 * (ss[i] + ss[i + 1]); E = expm(A * s); Qd += E @ np.diag([0, Sw_hat]) @ E.T * (ss[1] - ss[0])
    Cm = np.array([[1.0, 0.0]]); Rm = np.array([[1.0]])
    P = solve_discrete_are(Ad.T, Cm.T, Qd + 1e-15 * np.eye(2), Rm)
    Kf = P @ Cm.T @ np.linalg.inv(Cm @ P @ Cm.T + Rm)
    Qc = np.diag([1.0, 0.0]); Rc = np.array([[rho]])
    Be = Ad @ Bd                                  # impulse applied at the sample instant, then free evolution
    S = solve_discrete_are(Ad, Be, Qc, Rc)
    Kc = np.linalg.inv(Rc + Be.T @ S @ Be) @ Be.T @ S @ Ad
    rng = np.random.default_rng(seed); L = np.linalg.cholesky(Qd + 1e-18 * np.eye(2))
    x = np.zeros(2); xh = np.zeros(2); Pk = P.copy(); du = 0.0; xs = []
    for k in range(n):
        y = x[0] + rng.normal()
        xh = xh + (Kf @ (np.array([y]) - Cm @ xh)).ravel()
        u = float(-(Kc @ xh)[0])
        x = Ad @ (x + Bd.ravel() * u) + L @ rng.normal(size=2)
        xh = Ad @ (xh + Bd.ravel() * u)
        du += abs(u); xs.append(x[0])
    return du / (n * ldt), float(np.std(xs))
sims = []
for ldt in [0.03, 0.1, 0.3, 1.0]:
    for Sw in [0.0, 1e-2, 1.0, 1e2]:
        # minimise delta-v over the control-effort weight (state excursion stays bounded by stabilisation)
        trials = [(lqg_cost(ldt, Sw, rho=rho), rho) for rho in [1e-2, 1.0, 1e2, 1e4, 1e6]]
        (g, xrms), rho = min(trials, key=lambda t: t[0][0])
        sims.append(dict(lambda_dt=ldt, Sw_hat=Sw, g=g, x_rms_over_sigma_m=xrms, rho_best=rho))
out["lqg_dimensionless"] = sims
print({(s["lambda_dt"], s["Sw_hat"]): (round(s["g"], 3), round(s["x_rms_over_sigma_m"], 2), s['rho_best']) for s in sims})

def g_interp(ldt, Swh):
    # nearest grid in log space
    best = min(sims, key=lambda s: abs(np.log(s["lambda_dt"] / ldt)) + abs(np.log((s["Sw_hat"] + 1e-6) / (Swh + 1e-6))))
    return best["g"]

# ---------------- Sgr A* lifecycle
yr = 3.15576e7; mp = 1.6726e-27
cases = []
for a, frac in [(0.9, 0.3), (0.998, 0.3), (0.998, 0.02), (0.9999, 0.3)]:
    o = [x for x in orbits[f"a={a}"] if x["frac"] == frac][0]
    lam = 1 / o["efold_proper_s_Sgr"]
    rr = o["r"] * rg
    for ne in [1e5, 1e7, 1e8]:
        for Am in [1e-4, 1e-2]:
            for vrel in [0.1, 0.3]:
                rho = ne * 1e6 * mp; gam = 1 / np.sqrt(1 - vrel**2)
                a_drag = rho * (gam * vrel * c)**2 * Am
                a_rad = 1e29 / (4 * np.pi * rr**2 * c) * Am
                Sw = a_rad**2 * 2 * tg          # 100 % rms fluctuation, correlation time t_g (coordinate; order of magnitude)
                for sig in [1e-3, 1.0]:
                    gnoise = g_interp(0.3, Sw / (lam**3 * sig**2))     # sample interval 0.3 / lambda
                    a_ctrl = lam**2 * sig * gnoise
                    dv_yr = (a_drag + a_ctrl) * yr
                    cases.append(dict(a=a, frac=frac, D=o["D"], n_e_cm3=ne, A_over_m=Am, v_rel_c=vrel, sigma_m=sig,
                                      lambda_proper_s=lam, a_drag=a_drag, a_rad_mean=a_rad, a_ctrl_noise=a_ctrl,
                                      dv_per_proper_yr=dv_yr,
                                      prop_frac_ion=1 - np.exp(-dv_yr / 5e4), prop_frac_fusion=1 - np.exp(-dv_yr / 1e7),
                                      prop_frac_photon=1 - np.exp(-dv_yr / c), photon_power_W_per_kg=(a_drag + a_ctrl) * c,
                                      t_loss_proper_s=np.log(o["width_to_isco_m"] / 2 / sig) / lam))
out["sgr_cases"] = cases
# hover comparison: static observer at the same D in Schwarzschild-equivalent (a=0 lapse): f = 1/D^2, r = 2/(1 - 1/D^2)
hov = {}
for D in [5.8, 43, 185]:
    r = 2 / (1 - 1 / D**2)
    acc = (1 / r**2) / np.sqrt(1 - 2 / r) * c**2 / rg
    hov[f"D={D}"] = dict(r_over_rg=r, proper_accel_m_s2=acc, dv_per_proper_yr=acc * yr,
                         photon_power_W_per_kg=acc * c)
out["hover_comparison"] = hov
json.dump(out, open(os.path.join(ROOT, "DATA", "E47_orbit_control.json"), "w"), indent=1, default=float)
print(chk)
for a, rows in orbits.items():
    for r in rows: print(a, {k: f"{v:.4g}" for k, v in r.items()})
for cse in cases:
    if cse["sigma_m"] == 1.0 and cse["v_rel_c"] == 0.3 or cse["n_e_cm3"] == 1e5 and cse["A_over_m"] == 1e-4 and cse["v_rel_c"] == 0.1:
        print({k: (f"{v:.3g}" if isinstance(v, float) else v) for k, v in cse.items()})
print(hov)
