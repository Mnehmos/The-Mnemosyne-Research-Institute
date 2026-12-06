"""
CLAUDE-DNUM E75 — Directive 20 item 3: mandatory audit of E70's spin-replenishment efficiencies (0.97 / 0.65).

Units G = c = M = 1 at the current instant. Kerr hole (M, J), a* = J/M^2. Thin-disk ISCO accretion of rest mass dm adds
dM = E_isco dm, dJ = L_isco dm (L in units of M). Extraction with field angular velocity Omega_F removes
dM = -de, dJ = -de/Omega_F (dE = Omega_F dJ for the extracted flux). First law: dM = Omega_H dJ + kappa dA/8pi.
Checks:
 A  synthesis formula (constant a*): eps = (L - 2aE)/(1/Omega_F - 2a), eta = 1 - E + eps; reproduce 0.320994 / 0.592118 / 0.337114
 B  E70 diagnosis: E70 restored J only. Show that its 'cycle' leaves M larger, so a* drops: not a closed cycle.
 C  eta(a) for continuous constant-spin operation, Omega_F in {Omega_H, Omega_H/2, Omega_ISCO}
 D  finite cycles a1 -> a2 (accretion) -> a1 (extraction): efficiency per accreted rest mass, horizon area monotonic
 E  bound: any process returning a* has eta = 1 - dM/dm; the area theorem alone allows eta -> 1 (reversible capture),
    so the ISCO-accretion efficiency limit is a property of the accretion mode, not of thermodynamics
Literature (search snippets only, papers unread): Li & Paczynski 2000 (astro-ph/0003187) alternate accretion spin-up and
magnetic spin-down, up to ~43% of accreted rest mass; Thorne 1974 a_eq = 0.998 with photon capture (30.8% vs 32.4% bare);
Gammie, Shapiro & McKinney 2004 (astro-ph/0310886) MHD spin equilibrium j ~ 0.9.
Output: DATA/E75_spin_equilibrium_audit.json
"""
import json, os, platform
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E75", python=platform.python_version())

def kerr(a):
    rp = 1 + np.sqrt(1 - a * a)
    z1 = 1 + (1 - a * a)**(1 / 3) * ((1 + a)**(1 / 3) + (1 - a)**(1 / 3)); z2 = np.sqrt(3 * a * a + z1 * z1)
    r = 3 + z2 - np.sqrt((3 - z1) * (3 + z1 + 2 * z2))
    E = (r**1.5 - 2 * r**0.5 + a) / (r**0.75 * np.sqrt(r**1.5 - 3 * r**0.5 + 2 * a))
    L = (r * r - 2 * a * r**0.5 + a * a) / (r**0.75 * np.sqrt(r**1.5 - 3 * r**0.5 + 2 * a))
    return dict(rp=rp, OmH=a / (2 * rp), E=E, L=L, r_isco=r, Om_isco=1 / (r**1.5 + a),
                A=8 * np.pi * rp, kappa=np.sqrt(1 - a * a) / (2 * rp))   # A in units M^2

def omega_F(a, mode):
    k = kerr(a)
    return dict(rev=k["OmH"], bz=k["OmH"] / 2, isco=k["Om_isco"])[mode]

def eps_const(a, mode):
    k = kerr(a); OF = omega_F(a, mode)
    return (k["L"] - 2 * a * k["E"]) / (1 / OF - 2 * a)

# --- A
A = {}
for a in [0.5, 0.9, 0.95, 0.99, 0.998]:
    k = kerr(a)
    A[f"a={a}"] = dict(E_isco=k["E"], L_isco=k["L"], Omega_H=k["OmH"], Omega_isco=k["Om_isco"],
                       accretion_eff=1 - k["E"], **{f"eta_{m}": 1 - k["E"] + eps_const(a, m) for m in ["rev", "bz", "isco"]},
                       **{f"eps_{m}": eps_const(a, m) for m in ["rev", "bz", "isco"]})
out["A_constant_spin"] = A
syn = dict(accretion=0.320994, rev=0.592118, bz=0.337114)
a998 = A["a=0.998"]
out["A_synthesis_check"] = dict(accretion=a998["accretion_eff"], rev=a998["eta_rev"], bz=a998["eta_bz"],
                                abs_diff=dict(accretion=abs(a998["accretion_eff"] - syn["accretion"]),
                                              rev=abs(a998["eta_rev"] - syn["rev"]), bz=abs(a998["eta_bz"] - syn["bz"])))

# --- B: E70 diagnosis. E70: per unit extracted energy, dJ_out = lam/Omega_H; accrete dm = dJ_out/L; hole dM = -1 + dm E
B = {}
for lam, name in [(1.0, "rev"), (2.0, "bz")]:
    a = 0.998; k = kerr(a)
    dJ = lam / k["OmH"]; dm = dJ / k["L"]; dM = -1 + dm * k["E"]
    eff_E70 = (1 + dm * (1 - k["E"])) / dm
    # after one 'cycle' (per unit extracted, hole of mass 1): J unchanged, M -> 1 + dM*delta for small step delta
    da_per_unit = -2 * a * dM            # d a* = (dJ - 2 a M dM)/M^2 with dJ = 0
    B[name] = dict(dm=dm, dM_hole=dM, E70_efficiency=eff_E70, da_star_per_unit_extracted=da_per_unit,
                   cycles_to_drop_a_by_0p01=0.01 / abs(da_per_unit) if da_per_unit else None,
                   verdict="J restored, a* = J/M^2 NOT restored (M grew): not a closed cycle")
out["B_E70_diagnosis"] = B

# --- C: eta(a) curves and maxima
C = {}
agrid = np.linspace(0.0, 0.998, 500)
for m in ["rev", "bz", "isco"]:
    eta = np.array([(1 - kerr(a)["E"] + eps_const(a, m) if a > 0 else 1 - kerr(1e-9)["E"])
                    if (m != "isco" or kerr(max(a, 1e-9))["Om_isco"] <= kerr(max(a, 1e-9))["OmH"]) else np.nan for a in agrid])
    i = int(np.nanargmax(eta))
    C[m] = dict(a_at_max=float(agrid[i]), eta_max=float(eta[i]), eta_at_0998=float(eta[-1]),
                curve=[[float(a), float(e)] for a, e in zip(list(agrid[::25]) + [agrid[-1]], list(eta[::25]) + [eta[-1]])])
out["C_eta_of_a"] = C

# --- D: finite cycles a1 -> a2 by accretion, a2 -> a1 by extraction
def cycle(a1, a2, mode, check=False):
    # accretion: y = [M, J, m_acc, L_rad, areamin]; independent variable m (rest mass accreted)
    def facc(t, y):
        M, J = y[0], y[1]; a = J / M**2; k = kerr(min(a, 0.99999))
        return [k["E"], k["L"] * M, 1.0, 1 - k["E"]]
    ev = lambda t, y: y[1] / y[0]**2 - a2; ev.terminal = True
    s1 = solve_ivp(facc, [0, 50], [1.0, a1, 0.0, 0.0], events=ev, rtol=1e-11, atol=1e-13, dense_output=check)
    M, J, macc, Lrad = s1.y[:, -1]
    # extraction: variable e (energy extracted)
    def fext(t, y):
        M, J = y[0], y[1]; a = J / M**2; k = kerr(a)
        OF = omega_F(a, mode) / M          # Omega in physical units 1/M
        return [-1.0, -1.0 / OF]
    ev2 = lambda t, y: y[1] / y[0]**2 - a1; ev2.terminal = True
    s2 = solve_ivp(fext, [0, 50], [M, J], events=ev2, rtol=1e-11, atol=1e-13, dense_output=check)
    M2, J2 = s2.y[:, -1]; eext = s2.t[-1]
    res = dict(a1=a1, a2=a2, mode=mode, rest_mass=macc, accretion_rad=Lrad, extracted=eext, M_final=M2,
               a_final=J2 / M2**2, eta=(Lrad + eext) / macc, energy_balance=(1.0 + macc) - (M2 + Lrad + eext))
    if check:   # horizon area monotonic along both phases (first law with kappa dA/8pi = dM - Omega_H dJ >= 0)
        def area(M, J):
            a = J / M**2; return 8 * np.pi * M**2 * (1 + np.sqrt(max(1 - a * a, 0)))
        Aacc = [area(*s1.sol(t)[:2]) for t in np.linspace(0, s1.t[-1], 400)]
        Aext = [area(*s2.sol(t)) for t in np.linspace(0, s2.t[-1], 400)]
        tol = 1e-9 * max(Aacc + Aext)
        res["area_monotonic"] = bool(np.all(np.diff(Aacc) >= -tol) and np.all(np.diff(Aext) >= -tol))
        res["area_min_step_rel"] = float(min(np.min(np.diff(Aacc)), np.min(np.diff(Aext))) / max(Aacc + Aext))
        # extraction is physical only if Omega_F <= Omega_H throughout (else energy flows into the hole)
        res["OmegaF_le_OmegaH"] = bool(all(omega_F(min(J / M**2, 0.99999), mode) <= kerr(min(J / M**2, 0.99999))["OmH"] + 1e-15
                                           for M, J in (s2.sol(t) for t in np.linspace(0, s2.t[-1], 200))))
    return res
from scipy.optimize import brentq
a_cross = brentq(lambda a: kerr(a)["Om_isco"] - kerr(a)["OmH"], 0.05, 0.9)   # Omega_ISCO = Omega_H
out["D_isco_mode_valid_above_a"] = a_cross
D = {}
for mode in ["rev", "bz", "isco"]:
    for a1, a2 in [(0.9, 0.998), (0.5, 0.998), (0.0 + 1e-6, 0.998), (0.99, 0.998), (0.997, 0.998)]:
        if mode == "isco" and a1 < a_cross: continue
        D[f"{mode}|{a1:.3f}->{a2}"] = cycle(a1, a2, mode, check=True)
    # best small-cycle top end vs continuous
    lo = a_cross if mode == "isco" else 0.05
    best = max(((cycle(a1, 0.998, mode)["eta"], a1) for a1 in np.linspace(lo + 1e-3, 0.997, 60)))
    D[f"{mode}|best_a1_to_0.998"] = dict(eta=best[0], a1=best[1], continuous_eta_max=C[mode]["eta_max"],
                                         a1_lower_limit=lo)
out["D_finite_cycles"] = D
G2 = {}
for mode in ["rev", "isco"]:
    lo = a_cross + 1e-3 if mode == "isco" else 0.02
    best = (-1, None, None)
    for a1 in np.linspace(lo, 0.99, 30):
        for a2 in np.linspace(a1 + 0.005, 0.998, 12):
            e = cycle(a1, a2, mode)["eta"]
            if e > best[0]: best = (e, a1, a2)
    G2[mode] = dict(eta=best[0], a1=best[1], a2=best[2])
out["D_best_cycle_grid"] = G2

# --- E: thermodynamic ceiling
out["E_bound"] = ("For any operation returning a*, eta = 1 - dM_hole/dm. The area theorem permits dM_hole -> 0 only through "
                  "reversible (marginal) capture, so the only thermodynamic ceiling is eta < 1. The 0.59 (reversible "
                  "Omega_F = Omega_H) value is the ceiling for ISCO thin-disk accretion plus field extraction, not for all "
                  "accretion modes. E70's 0.97 came from not returning a*.")
out["F_literature_recalled"] = dict(
    LiPaczynski2000="~43% of accreted rest mass with alternating accretion and magnetic spin-down (search snippet)",
    Thorne1974="a_eq = 0.998 with photon capture; efficiency 30.8% (vs 32.4% bare, per Li-Paczynski snippet)",
    GammieShapiroMcKinney2004="MHD thick-flow spin equilibrium j ~ 0.9 (abstract snippet; 0.93 cited later)",
    status="papers unread (arXiv HTTP 000); E75 numbers are independent")
json.dump(out, open(os.path.join(ROOT, "DATA", "E75_spin_equilibrium_audit.json"), "w"), indent=1, default=float)
print(json.dumps(out["A_synthesis_check"], indent=1)); print(json.dumps(out["B_E70_diagnosis"], indent=1))
for m, v in C.items(): print(m, v["a_at_max"], v["eta_max"], v["eta_at_0998"])
for k, v in D.items(): print(k, {q: (round(w, 5) if isinstance(w, float) else w) for q, w in v.items()})
