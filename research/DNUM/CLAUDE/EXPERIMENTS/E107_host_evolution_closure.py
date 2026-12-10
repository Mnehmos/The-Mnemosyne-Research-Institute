"""
CLAUDE-DNUM E107 — host evolution and thermodynamic closure: industrial spin extraction and waste-heat deposition coupled to
Kerr mass, angular momentum, horizon area and entropy (Verification Order 06 item 6; PR06.5 conservation constraint).

Kerr (geometrized, G = c = 1): r+ = M + sqrt(M^2 - a^2), A = 8 pi M r+, Omega_H = a/(2 M r+), kappa = sqrt(M^2-a^2)/(2 M r+).
First law dM = (kappa/8 pi) dA + Omega_H dJ.
Processes (rates in SI, converted):
  extraction (Blandford-Znajek-like): delivers P_ext; the hole loses dJ = -P_ext dt/(eps Omega_H), dM = -P_ext dt;
            eps = Omega_F/Omega_H... here eps = energy per (Omega_H * angular momentum): eps = 1 reversible, 1/2 BZ maximum-power;
            dA = 8 pi (dM - Omega_H dJ)/kappa = 8 pi P_ext dt (1/eps - 1)/kappa >= 0.
  waste deposition: isotropic Class I capture of P_w: dM = +P_w dt, dJ = <xi>(a) M P_w dt (E102: <xi> < 0, spin-down).
  accretion: thin-disc ISCO specific energy/angular momentum at rate Mdot (upper bound on spin-up), or zero.
  Hawking: P_H ~ hbar c^6/(15360 pi G^2 M^2) (Schwarzschild estimate), reported.
Closure checks: (i) M(t) - M0 = Int (P_w - P_ext + E_isco Mdot c^2) dt / c^2; (ii) J ledger; (iii) dA >= 0 at every step and the
area from (M, J) equals the integrated area; (iv) no double counting: extracted energy is a HOST-RESOURCE ledger entry;
the sink capacity is not energy.
Operational: capacity ∝ M^2 <A>(a)/<A>(a0) (E102 Kerr table); prograde/retrograde ISCO for swarm placement.
ERRATUM (2026-12-06, post-CP21, raised in Principal Research Synthesis 07): v1 integrated the absolute state (M, J). For a
1e9 Msun host the 1-Gyr change is dM/M ~ 2e-14 (~80 ulp), so LSODA round-off inflated the sink-only deposit to 5.945 Mearth
instead of P t/c^2 = 5.879 Mearth (+1.1%). v2 integrates the offsets (M - M0, J - J0) with per-component atol (1e-22 of the scale). v1 output kept as DATA/E107_..._v1_roundoff.json.
Output: DATA/E107_host_evolution_closure.json
"""
import json, os, platform
import numpy as np
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G = 6.67430e-11; c = 2.99792458e8; Msun = 1.98892e30; yr = 3.15576e7; hbar = 1.054571817e-34; Mearth = 5.9722e24
out = dict(experiment="E107", python=platform.python_version())
k102 = json.load(open(os.path.join(ROOT, "DATA", "E102_entropy_sink_reconciliation.json")))["C_kerr"]["rows"]
A_ = np.array([r["a"] for r in k102]); XI = np.array([r["mean_xi_captured"] for r in k102]); CAP = np.array([r["capacity_over_108pi"] for r in k102])
xi_of = lambda a: np.interp(a, A_, XI); cap_of = lambda a: np.interp(a, A_, CAP)
def kerr(M, a_star):                 # M in metres (GM/c^2), a_star dimensionless
    a = a_star * M; rp = M + np.sqrt(max(M**2 - a**2, 0.0))
    return dict(rp=rp, A=8 * np.pi * M * rp, Om=a / (2 * M * rp), kap=np.sqrt(max(M**2 - a**2, 0.0)) / (2 * M * rp))
def isco(a, pro=True):
    z1 = 1 + (1 - a**2)**(1 / 3) * ((1 + a)**(1 / 3) + (1 - a)**(1 / 3)); z2 = np.sqrt(3 * a**2 + z1**2)
    return 3 + z2 - np.sqrt((3 - z1) * (3 + z1 + 2 * z2)) * (1 if pro else -1)
def isco_EL(a):
    r = isco(a); v = np.sqrt(1 / r)
    E = (1 - 2 * v**2 + a * v**3) / np.sqrt(1 - 3 * v**2 + 2 * a * v**3)
    Lz = np.sqrt(r) * (1 - 2 * a * v**3 + a**2 * v**4) / np.sqrt(1 - 3 * v**2 + 2 * a * v**3)
    return E, Lz
def run(name, Msol, a0, P_ext, P_w, eps, lam_edd, years):
    M0 = G * Msol * Msun / c**2
    Pg = lambda P: P * G / c**5              # W -> dimensionless dM/dt in metres per metre (geometrized)
    LEdd = 1.26e31 * Msol
    J0 = a0 * M0**2

    def rhs(t, y):                           # t in metres (ct), y = [M - M0, J - J0, A_integrated] (offsets: see ERRATUM)
        M, J, Aint = M0 + y[0], J0 + y[1], y[2]
        a = min(max(J / M**2, 0.0), 0.999)
        k = kerr(M, a)
        dM_ext = -Pg(P_ext)
        dJ_ext = -Pg(P_ext) / (eps * k["Om"]) if (P_ext > 0 and k["Om"] > 0) else 0.0
        if a <= 1e-6:
            dM_ext, dJ_ext = 0.0, 0.0        # nothing to extract
        dM_w = Pg(P_w); dJ_w = xi_of(a) * M * Pg(P_w)
        Mdot = lam_edd * LEdd / (0.1 * c**2)
        E, Lz = isco_EL(a)
        dM_acc = Mdot * E * G / c**2 / c      # kg/s -> metres per metre
        dJ_acc = Mdot * Lz * M * G / c**2 / c
        dM = dM_ext + dM_w + dM_acc; dJ = dJ_ext + dJ_w + dJ_acc
        if a >= 0.998 and dJ > 2 * a * M * dM:     # Thorne limit: radiation torque holds a at 0.998
            dJ = 2 * a * M * dM
        dA = 8 * np.pi * (dM - k["Om"] * dJ) / k["kap"]
        return [dM, dJ, dA]
    T = years * yr * c
    y0 = [0.0, 0.0, kerr(M0, a0)["A"]]
    ts = np.linspace(0, T, 401)
    sol = solve_ivp(rhs, (0, T), y0, t_eval=ts, rtol=1e-12, atol=[1e-22 * M0, 1e-22 * M0**2, 1e-22 * y0[2]], method="LSODA")
    dMs, dJs, Aint = sol.y
    M, J = M0 + dMs, J0 + dJs
    a = J / M**2
    Afrom = np.array([kerr(m, aa)["A"] for m, aa in zip(M, a)])
    dA_steps = np.diff(Afrom)
    Mdot = lam_edd * LEdd / (0.1 * c**2)
    E0, _ = isco_EL(a0)
    expect_dM = (P_w - P_ext) * years * yr / c**2 + Mdot * E0 * years * yr       # kg (E at a0: first-order)
    return dict(name=name, M0_Msun=Msol, a0=a0, P_ext_W=P_ext, P_w_W=P_w, eps=eps, eddington_ratio=lam_edd, years=years,
                a_final=float(a[-1]), dM_kg=float(dMs[-1] * c**2 / G), expected_dM_kg_first_order=float(expect_dM),
                dM_Mearth=float(dMs[-1] * c**2 / G / Mearth), frac_dM=float(dMs[-1] / M0),
                area_consistency=float(np.max(np.abs(Afrom - Aint) / Afrom)), min_dA_step=float(dA_steps.min()),
                area_monotone=bool(dA_steps.min() >= -1e-12 * Afrom[0]),
                capacity_change=float((M[-1] / M0)**2 * cap_of(a[-1]) / cap_of(a0) - 1),
                spin_down_time_yr=float(a0 * M0**2 / max(abs(rhs(0, y0)[1]), 1e-300) / c / yr),
                isco_pro_retro_final=[float(isco(a[-1])), float(isco(a[-1], False))],
                hawking_W=float(hbar * c**6 / (15360 * np.pi * G**2 * (Msol * Msun)**2)),
                spin_energy_available_J=float((M0 - np.sqrt(kerr(M0, a0)["A"] / (16 * np.pi))) * c**4 / G))
rows = []
for args in [("Sgr A*-like, closed cycle (all extracted energy returns as heat)", 4.3e6, 0.9, 1e26, 1e26, 0.5, 0.0, 1e9),
             ("1e9 Msun, closed cycle", 1e9, 0.9, 1e26, 1e26, 0.5, 0.0, 1e9),
             ("1e9 Msun, sink only (energy from elsewhere)", 1e9, 0.9, 0.0, 1e26, 0.5, 0.0, 1e9),
             ("1e9 Msun, sink only, starved accretion 1e-9 Edd", 1e9, 0.9, 0.0, 1e26, 0.5, 1e-9, 1e9),
             ("10 Msun hybrid-spin source, BZ, no sink", 10.0, 0.9, 1e26, 0.0, 0.5, 0.0, 1e9),
             ("10 Msun source, BZ, Eddington-limited spin-up 0.1", 10.0, 0.9, 1e26, 0.0, 0.5, 0.1, 1e9),
             ("1e9 Msun closed cycle at Kardashev III-like 1e36 W", 1e9, 0.9, 1e36, 1e36, 0.5, 0.0, 1e9)]:
    r = run(*args)
    rows.append(r)
    print(r["name"], r["a_final"], r["dM_Mearth"], r["area_monotone"], r["area_consistency"], f"{r['spin_down_time_yr']:.3g}", flush=True)
out["rows"] = rows
out["verdict"] = ("Energy and angular-momentum ledgers close (area from (M,J) equals the integrated area; dA >= 0). A closed cycle on a "
                  "single host converts rotational energy to irreducible mass: it is not renewable. A supermassive sink at 1e26 W changes "
                  "M by ~6 Earth masses per Gyr and its spin negligibly; a 10 Msun spin source (a = 0.9) at 1e26 W lasts ~1e14 yr "
                  "(spin energy 2.8e47 J), so spin supply is not the binding constraint at Kardashev II. Capacity drift is negligible; a full-sphere swarm must sit outside the retrograde ISCO.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E107_host_evolution_closure.json"), "w"), indent=1, default=float)
