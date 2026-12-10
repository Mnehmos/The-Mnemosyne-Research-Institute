"""
CLAUDE-DNUM E88 — PR04.1 resource-access inequality, PR04.2 volume bound, material-strength strengthening, and stability of the
asymptotically sharp configurations (Verification Order 04 items 3, 4, 5).

A  PR04.1: D <= min[exp(2 sqrt2 G M_p/(c^2 R_c)), c t_RTT/(2 R_c)] (central node). Extension to nodes at depth delta below the
   cavity wall (flat cavity, constant lapse): t_RTT >= 2 D delta / c + 2 T_env (T_env >= 0), so D <= c t_RTT/(2 delta). A facility
   of volume V_op inside the cavity has a node at depth >= delta_min(V_op) = R_c - (R_c^3 - 3 V_op/(4 pi))^(1/3).
B  PR04.2: V_p >= c^2 R_c ln D/(2 sqrt2 G rho_max) (M_p <= rho_max V_p by definition of M_p = Int rho dV_p).
C  Bounded stress |p_r|, |p_t| <= eps rho c^2 (material strength): rigorous lemmas
     (i)  ln D <= (1+eps)/sqrt(1-x_max) Int dM_p/r;
     (ii) Int u ds = x_end - x_0 + Int x ds  =>  ln(R_out/R_c) >= 2 (1-x_max) ln D /((1+eps) x_max) - 1;
   with x_max(eps) the largest compactness reachable under the stress bound (numerical optimal control; compared with the
   Andreasson-type bound 1 - 1/(1+2 Omega)^2, Omega = 3 eps, proved there for p >= 0 only).
D  Stability: causal isotropic stiff stars p = rho - rho_s (the explicit sharp family of E86): turning-point (Harrison-Zel'dovich-
   Novikov) analysis of M(rho_c) for radial modes, plus a direct radial-pulsation eigenvalue check (Chandrasekhar's equation).
Output: DATA/E88_access_volume_strength_stability.json
"""
import json, os, platform
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import differential_evolution
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E88", python=platform.python_version())
c, G, MJ, Msun = 2.99792458e8, 6.67430e-11, 1.89813e27, 1.98892e30
r8 = 2 * np.sqrt(2)

# ---------------- A
def joint(Mp_kg, t_rtt, Rc=1.0, delta=None):
    delta = Rc if delta is None else delta
    lnD_mass = r8 * G * Mp_kg / (c**2 * Rc)
    D_lat = c * t_rtt / (2 * delta)
    return dict(lnD_mass_bound=lnD_mass, D_mass_bound=float(np.exp(lnD_mass)) if lnD_mass < 700 else float("inf"), D_latency_bound=D_lat,
                D_max=min(np.exp(min(lnD_mass, 700)), D_lat), binding="latency" if D_lat < np.exp(min(lnD_mass, 700)) else "mass")
w = joint(5 * MJ, 1.0)
out["A_PR04_widget"] = dict(Mp_MJ=5, t_rtt_s=1.0, Rc_m=1.0, **w)
def delta_min(Vop, Rc=1.0):
    Vc = 4 / 3 * np.pi * Rc**3
    return Rc - (Rc**3 - 3 * Vop / (4 * np.pi))**(1 / 3) if Vop < Vc else Rc
tab = []
for f in [1e-6, 1e-3, 0.1, 0.5, 0.875, 1.0]:
    Vop = f * 4 / 3 * np.pi; dm = delta_min(Vop)
    tab.append(dict(volume_fraction=f, delta_min_m=dm, D_max_t1s=c * 1.0 / (2 * dm)))
out["A_finite_volume"] = dict(rows=tab, note=("Nodes hugging the wall (shell of thickness delta) evade the cavity crossing; only the envelope "
                                               "transit then binds (OQ-88, unproved). The PR04.1 latency bound is a central-node / "
                                               "volume-filling statement; the mass bound applies to the whole configuration."),
                              sufficiency=("Both constraints are necessary only. Existence needs an explicit static solution (E74, E86 stiff "
                                           "family) and stability (part D), neither implied by the inequalities."))
# PR03/PR04 central round trip at D = 1e10
out["A_round_trip_D1e10_min"] = 2 * 1e10 / c / 60

# ---------------- B
Mp_min = c**2 * 1.0 * np.log(1e10) / (r8 * G)
mats = {"water": 1e3, "iron": 7.87e3, "osmium": 2.26e4, "white dwarf (1e9)": 1e9, "nuclear (2.3e17)": 2.3e17}
out["B_volume"] = dict(Mp_min_kg=Mp_min, rows={k: dict(rho_max=v, V_min_m3=Mp_min / v, equivalent_radius_m=(3 * Mp_min / v / (4 * np.pi))**(1 / 3))
                                               for k, v in mats.items()},
                       note="Proper volume (Int sqrt(g_rr) dV_flat), not coordinate volume; necessary only.")

# ---------------- C: stress-limited matter
def run_profile(useg, eps, S_each, nus=None):
    """piecewise-constant u segments; v = nu*u (default +eps u: maximal tangential support); returns trajectory metrics.
       Stops when |z| would exceed eps u (pressure support exhausted) or x >= 0.9999."""
    x, z, lnD, Kp, s0 = 0.0, 0.0, 0.0, 0.0, 0.0; xmax = 0.0; ok = True
    for j, u in enumerate(useg):
        nu = eps if nus is None else nus[j] * eps
        def f(s, y):
            X, Z, l, k = y
            return [u - X, 2 * nu * u - (u + Z) * (X + Z) / (2 * (1 - X)), 0.5 * (u + Z) / (1 - X), 0.5 * u / np.sqrt(1 - X)]
        def ev(s, y): return eps * u - abs(y[1]) + 1e-15
        ev.terminal = True
        def ev2(s, y): return 0.9999 - y[0]
        ev2.terminal = True
        sol = solve_ivp(f, (0, S_each), [x, z, lnD, Kp], events=[ev, ev2], rtol=1e-9, atol=1e-12, max_step=S_each / 50)
        x, z, lnD, Kp = sol.y[:, -1]; xmax = max(xmax, sol.y[0].max())
        if sol.status == 1: ok = False; break
    return dict(xmax=xmax, lnD=lnD, Kp=Kp, z=z, ok=ok)
strength = []
for eps in [1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0]:
    def negx(par):
        us = 10**par[:5]; nus = np.tanh(par[5:10]); S_each = 10**par[10]
        rp = run_profile(us, eps, S_each, nus)
        # a valid static configuration must close: no stress-bound violation and p_r -> 0 at the outer surface
        if not rp["ok"]: return 1.0
        pen = abs(rp["z"]) / (1e-3 * eps)
        return -rp["xmax"] + (0 if pen < 1 else 0.5 + 0.1 * np.log10(pen))
    res = differential_evolution(negx, [(-4, 1)] * 5 + [(-3, 3)] * 5 + [(-2, 1)], seed=88, maxiter=60, popsize=10, tol=1e-9, polish=False)
    xm = max(0.0, -res.fun)
    Om = 3 * eps; andre = 1 - 1 / (1 + 2 * Om)**2
    strength.append(dict(eps=eps, xmax_found=xm, andreasson_type=andre, coef_rigorous_given_xmax=(1 + eps) / np.sqrt(1 - xm),
                         note="closed configurations (|z_end| < 1e-3 eps); search value is a lower estimate of the true sup"))
out["C_strength"] = dict(rows=strength,
                         lemma_i="ln D <= (1+eps)/sqrt(1-x_max) Int dM_p/r (since (u+z)/(1-x) <= (1+eps) u/((1-x)) and 1/sqrt(1-x) <= 1/sqrt(1-x_max))",
                         lemma_ii="ln(R_out/R_c) >= 2(1-x_max) ln D/((1+eps) x_max) - 1",
                         materials={"steel": 1e9 / (7.87e3 * c**2), "carbon nanotube (1e11 Pa, 1300 kg/m3)": 1e11 / (1.3e3 * c**2),
                                    "nuclear matter (~0.1-0.3)": 0.2})
# extent implied for D = 1e10 at eps for nuclear matter, using the Andreasson-type x_max
ext = {}
for name, eps in [("nuclear eps=0.2", 0.2), ("eps=0.01", 0.01), ("CNT", 1e11 / (1.3e3 * c**2))]:
    xm = 1 - 1 / (1 + 6 * eps)**2
    lnRo = 2 * (1 - xm) * np.log(1e10) / ((1 + eps) * xm) - 1
    ext[name] = dict(eps=eps, x_max_assumed=xm, log10_Rout_over_Rc_min=lnRo / np.log(10), coef=(1 + eps) / np.sqrt(1 - xm))
out["C_extent_D1e10"] = ext

# ---------------- D: stability of the stiff causal family
def stiff(pc):
    def f(r, y):
        m, P, lnN = y
        if P <= 0: return [0, 0, 0]
        rh = P + 1.0; dn = (m + 4 * np.pi * r**3 * P) / (r * (r - 2 * m))
        return [4 * np.pi * r**2 * rh, -(rh + P) * dn, dn]
    ev = lambda r, y: y[1] - 1e-12 * pc; ev.terminal = True; ev.direction = -1
    r0 = 1e-6 / np.sqrt(pc + 1)
    sol = solve_ivp(f, (r0, 1e3), [4 / 3 * np.pi * r0**3 * (pc + 1), pc, 0.0], events=ev, rtol=1e-11, atol=1e-14, method="LSODA", dense_output=True)
    return sol
pcs = np.logspace(-2, 8, 400)
Ms, Rs, lnDs = [], [], []
for pc in pcs:
    sol = stiff(pc); R = sol.t[-1]; M = sol.y[0, -1]; Ms.append(M); Rs.append(R)
    lnDs.append(sol.y[2, -1] - 0.5 * np.log(1 - 2 * M / R))
Ms = np.array(Ms); lnDs = np.array(lnDs)
ext_i = [i for i in range(1, len(Ms) - 1) if (Ms[i] - Ms[i - 1]) * (Ms[i + 1] - Ms[i]) < 0]
i_max = ext_i[0]
# ratio lnD/(2 sqrt2 Kp) along the family (recompute Kp)
def Kp_of(pc):
    def f(r, y):
        m, P, k = y
        if P <= 0: return [0, 0, 0]
        rh = P + 1.0; dn = (m + 4 * np.pi * r**3 * P) / (r * (r - 2 * m))
        return [4 * np.pi * r**2 * rh, -(rh + P) * dn, 4 * np.pi * r * rh / np.sqrt(1 - 2 * m / r)]
    ev = lambda r, y: y[1] - 1e-12 * pc; ev.terminal = True; ev.direction = -1
    r0 = 1e-6 / np.sqrt(pc + 1)
    s = solve_ivp(f, (r0, 1e3), [4 / 3 * np.pi * r0**3 * (pc + 1), pc, 0.0], events=ev, rtol=1e-11, atol=1e-14, method="LSODA")
    return s.y[2, -1]
ratio_at_max = lnDs[i_max] / (r8 * Kp_of(pcs[i_max]))
# radial pulsation (Chandrasekhar 1964) eigenvalue sign via shooting for selected configurations; Gamma from EOS: Gamma = (rho+p)/p dp/drho
def omega2_sign(pc):
    sol = stiff(pc); R = sol.t[-1]
    # Sturm-Liouville form (Bardeen, Thorne & Meltzer 1966 / Chanmugam 1977): (Pi xi')' + (Q + w^2 W) xi = 0, xi = r^2 e^{-nu} dr ... use
    # the standard variables: zeta = r^2 e^{-nu} xi; here we use the simpler criterion: count sign changes of the zero-frequency solution
    rr = np.linspace(sol.t[0] * 10, R * (1 - 1e-6), 6000)
    m, P, nu = sol.sol(rr); rho = P + 1.0; e2l = 1 / (1 - 2 * m / rr)
    nu = nu - nu[-1] + 0.5 * np.log(1 - 2 * m[-1] / R)
    Gam = (rho + P) / P                                  # dp/drho = 1
    dP = -(rho + P) * (m + 4 * np.pi * rr**3 * P) / (rr * (rr - 2 * m))
    e3n = np.exp(3 * nu); el = np.sqrt(e2l)
    Pi = el * e3n * Gam * P / rr**2
    Q = el * e3n * (dP**2 / ((rho + P) * rr**2) - 4 * dP / rr**3 - 8 * np.pi * e2l * P * (rho + P) / rr**2)
    # zero-frequency Sturm-Liouville: (Pi u')' + Q u = 0 with u ~ r^3 at the centre; number of nodes = number of unstable modes
    from scipy.interpolate import interp1d
    fPi = interp1d(rr, Pi, fill_value="extrapolate"); fQ = interp1d(rr, Q, fill_value="extrapolate")
    def g(r, y): return [y[1] / fPi(r), -fQ(r) * y[0]]
    r0 = rr[0]
    s2 = solve_ivp(g, (r0, rr[-1]), [r0**3, 3 * r0**2 * fPi(r0)], rtol=1e-8, atol=1e-30, max_step=(rr[-1] - r0) / 3000)
    u = s2.y[0]; nodes = int(np.sum(np.sign(u[1:]) != np.sign(u[:-1])))
    return nodes
checks = []
for pc in [pcs[max(i_max - 40, 0)], pcs[max(i_max - 5, 0)], pcs[min(i_max + 5, len(pcs) - 1)], pcs[min(i_max + 60, len(pcs) - 1)], 1e6]:
    try:
        checks.append(dict(pc=float(pc), zero_mode_nodes=omega2_sign(pc)))
    except Exception as e_:
        checks.append(dict(pc=float(pc), error=str(e_)))
rat_family = [dict(pc=float(pcs[i]), M=float(Ms[i]), lnD=float(lnDs[i])) for i in range(0, len(pcs), 25)]
out["D_stability"] = dict(eos="p = rho - rho_s", n_models=len(pcs), first_mass_max=dict(pc=float(pcs[i_max]), M=float(Ms[i_max]), lnD=float(lnDs[i_max]),
                          ratio_CL127=float(ratio_at_max), compactness=float(2 * Ms[i_max] / Rs[i_max])),
                          n_extrema=len(ext_i), extrema_pc=[float(pcs[i]) for i in ext_i[:6]], pulsation_checks=checks, family_sample=rat_family,
                          verdict=("Radial stability (turning-point criterion, adiabatic perturbations obeying the same EOS) is lost at the first "
                                   "mass maximum; the stable branch reaches only the lnD and CL-127 ratio listed. Configurations approaching "
                                   "the sharp ratio (rho_c/rho_s -> inf) lie beyond many extrema and have many unstable radial modes."),
                          limits="Isotropic stiff fluid only. Non-radial modes, anisotropic/elastic/collisionless/tension matter (E74) need constitutive "
                                 "laws for perturbations and were not analysed; stability is NOT inferred from the DEC.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E88_access_volume_strength_stability.json"), "w"), indent=1, default=float)
print(out["A_PR04_widget"]); print(tab); print(out["B_volume"]["rows"])
for q in strength: print(q)
print(ext); print(out["D_stability"]["first_mass_max"], out["D_stability"]["n_extrema"], out["D_stability"]["extrema_pc"], checks)
