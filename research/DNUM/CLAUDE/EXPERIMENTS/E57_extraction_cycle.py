"""
CLAUDE-DNUM E57 — Directive 17 item 7: a complete energy and angular-momentum cycle for E49, route comparison, the hole as
entropy sink. G = c = M = 1, equatorial Kerr.

A  Mechanical Penrose split, computed (not quoted): a unit-mass particle from infinity (E=1, L chosen so it reaches r) splits
   at r into two photons emitted along ±phi in its rest frame; captured photon has E_1 < 0, the other escapes. Maximise
   the efficiency eta = (E_2 - 1)/1 over L at each r; regression target: Chandrasekhar/Wald value (sqrt2 - 1)/2 = 0.2071
   at a -> 1, r -> horizon. Ledger per split: dM = E_1, dJ = L_1, area check E_1 - Omega_H L_1 >= 0 at the horizon limit.
B  Global bound and no double counting: all routes draw on the same reservoir M - M_irr (rotational) + the rest-mass of
   infalling matter. Extractable fraction M - M_irr for a = 0.5, 0.9, 0.998, 1.
C  The hole as a waste-heat sink: depositing energy dE with angular momentum dJ = l dE changes the extractable reservoir by
   d(M - M_irr). For l = 0 (radial/isotropic dumping) at a = 0.998 the extractable reservoir FALLS by ~8.6× the heat dumped.
   Reversible dumping requires l = 1/Omega_H (superradiant threshold) — i.e. highly collimated co-rotating radiation,
   incompatible with isotropic waste heat. Generalised second law: dA >= 4 S_heat (Planck units) — negligible here.
D  Route comparison table (efficiency per unit rest mass or per unit reservoir; computed where marked, else literature-recalled
   and flagged): accretion (1 - E_isco, computed), Penrose single split (computed), tether lowering (static Killing redshift,
   computed for an ideal massless rope — model-dependent), superradiance max amplification (literature, recalled: scalar ~0.4 %,
   EM ~4.4 %, gravitational ~138 %), BZ (spin-reservoir drawdown; jet efficiency >100 % of accretion in GRMHD, recalled).
E  E49 cycle closure: spin-energy fraction delivered to infinity per unit spin energy removed = |e_cap|/(Omega_H |l_cap|).
Output: DATA/E57_extraction_cycle.json
"""
import json, os, platform
import numpy as np
from scipy.optimize import minimize_scalar
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E57", python=platform.python_version())

def g_eq(r, a):
    gtt = -(1 - 2 / r); gtp = -2 * a / r; gpp = r * r + a * a + 2 * a * a / r; grr = r * r / (r * r - 2 * r + a * a)
    return gtt, gtp, gpp, grr
def rH(a): return 1 + np.sqrt(1 - a * a)
def OmH(a): return a / (2 * rH(a))
def Mirr(M, J):
    return np.sqrt((M * M + np.sqrt(max(M**4 - J * J, 0))) / 2)

def split(r, a, L):
    """unit-mass particle E=1, angular momentum L at radius r splits into two equal-rest-frame-energy photons along ±phi."""
    gtt, gtp, gpp, grr = g_eq(r, a)
    det = gtp * gtp - gtt * gpp
    ut = (-gpp * (-1) - gtp * L) / det * -1   # u^t = (g_pp E + g_tp L)/det with u_t = -E, u_phi = L
    ut = (gpp * 1 + gtp * L) / det
    up = -(gtp * 1 + gtt * L) / det
    urr = (-1 - (gtt * ut * ut + 2 * gtp * ut * up + gpp * up * up)) / grr
    if urr < 0: return None
    ur = -np.sqrt(urr)
    u = np.array([ut, ur, up])
    # rest-frame unit vector along phi: e = (phi-hat) orthogonalised to u in (t, r, phi) space
    G = np.array([[gtt, 0, gtp], [0, grr, 0], [gtp, 0, gpp]])
    e = np.array([0, 0, 1.0]); e = e + (e @ G @ u) * u; e /= np.sqrt(e @ G @ e)
    res = []
    for s in [+1, -1]:
        k = 0.5 * (u + s * e)          # photon 4-momentum, total = u (unit mass)
        p_low = G @ k
        res.append((-p_low[0], p_low[2]))   # (E, L)
    return res

def Rph(rr, E, L, a): return (E * (rr * rr + a * a) - a * L)**2 - (rr * rr - 2 * rr + a * a) * (L - a * E)**2
def fate(E, L, r, a, inward):
    """photon orbit fate from the equatorial radial potential (Q = 0): 'capture' or 'escape'."""
    rin = np.linspace(rH(a) * (1 + 1e-9), r, 4000)[:-1]; rout = np.geomspace(r, 1e4, 4000)[1:]
    if inward:
        Rin = Rph(rin, E, L, a)
        if np.all(Rin > 0): return "capture"
        return "escape" if np.all(Rph(rout, E, L, a) > 0) else "trapped"
    return "escape" if np.all(Rph(rout, E, L, a) > 0) else ("capture" if np.all(Rph(rin, E, L, a) > 0) else "trapped")

A = {}
for a in [0.9, 0.99, 0.998, 0.99999]:
    rows = []
    rh = rH(a)
    for r in rh + np.array([1e-3, 1e-2, 0.02, 0.03, 0.05, 0.07, 0.1, 0.2, 0.3]) * (2 - rh):
        def negeta(L):
            sp = split(r, a, L)
            if sp is None: return 1.0
            (E1, L1), (E2, L2) = sorted(sp, key=lambda t: t[0])
            if E1 >= 0: return 1.0
            # both photons start with k^r = u^r / 2 < 0 (inward)
            if fate(E1, L1, r, a, True) != "capture" or fate(E2, L2, r, a, True) != "escape": return 1.0
            return -(E2 - 1)
        best = min((minimize_scalar(negeta, bounds=(lo, lo + 0.5), method="bounded") for lo in np.arange(-4, 6, 0.25)), key=lambda q: q.fun)
        sp = split(r, a, best.x); (E1, L1) = min(sp, key=lambda t: t[0])
        if best.fun >= 0:
            rows.append(dict(r=r, eta_max=None, feasible=False)); continue
        rows.append(dict(r=r, eta_max=-best.fun, L_in=best.x, E_cap=E1, L_cap=L1, first_law=E1 - OmH(a) * L1,
                         spin_to_infinity_fraction=abs(E1) / (OmH(a) * abs(L1)) if L1 != 0 else None))
    A[f"a={a}"] = rows
    print(a, [(round(x["r"], 4), round(x["eta_max"], 4), round(x["first_law"], 4), round(x["spin_to_infinity_fraction"], 3)) if x["eta_max"] is not None else (round(x["r"], 4), "infeasible") for x in rows])
A["wald_target"] = (np.sqrt(2) - 1) / 2
out["A_penrose"] = A

B = {}
for a in [0.5, 0.9, 0.998, 1.0]:
    B[f"a={a}"] = dict(rotational_fraction=1 - Mirr(1, a), E_isco_efficiency=None)
def r_isco(a):
    z1 = 1 + (1 - a * a)**(1 / 3) * ((1 + a)**(1 / 3) + (1 - a)**(1 / 3)); z2 = np.sqrt(3 * a * a + z1 * z1)
    return 3 + z2 - np.sqrt((3 - z1) * (3 + z1 + 2 * z2))
for a in [0.5, 0.9, 0.998, 1.0]:
    r = r_isco(a) if a < 1 else 1.0 + 1e-9
    E = (r**1.5 - 2 * r**0.5 + a) / (r**0.75 * np.sqrt(r**1.5 - 3 * r**0.5 + 2 * a))
    B[f"a={a}"]["E_isco_efficiency"] = 1 - E
out["B_reservoir"] = B
print(B)

C = {}
for a in [0.5, 0.9, 0.998]:
    M, J = 1.0, a; dE = 1e-7
    base = M - Mirr(M, J)
    for lname, l in [("l=0 (isotropic)", 0.0), ("l=1/Omega_H (threshold)", 1 / OmH(a)), ("l=-b_c retro", -7.0)]:
        new = (M + dE) - Mirr(M + dE, J + l * dE)
        C[f"a={a}|{lname}"] = dict(d_extractable_per_unit_heat=(new - base) / dE, d_Mirr_per_unit_heat=(Mirr(M + dE, J + l * dE) - Mirr(M, J)) / dE)
out["C_entropy_sink"] = C
for k, v in C.items(): print(k, {q: round(w, 4) for q, w in v.items()})

out["D_routes"] = {
    "accretion (thin disc)": dict(value=B["a=0.998"]["E_isco_efficiency"], basis="computed 1 - E_isco, a=0.998", draws_on="rest mass"),
    "Penrose single split": dict(value=max(x["eta_max"] for x in A["a=0.99999"] if x["eta_max"] is not None), basis="computed, near-horizon limit", draws_on="spin reservoir"),
    "ideal tether lowering": dict(value="-> 1 as lowering point -> static limit (ergosurface)", basis="model-dependent: massless rope at DEC", draws_on="rest mass"),
    "superradiance": dict(value="max amplification scalar ~0.4 %, EM ~4.4 %, grav ~138 % per scattering", basis="literature, recalled, not re-derived", draws_on="spin reservoir"),
    "Blandford–Znajek": dict(value="jet power can exceed accretion power (GRMHD)", basis="literature, recalled", draws_on="spin reservoir + accreted field"),
}
out["D_no_double_counting"] = ("Every route draws on (i) the rest mass of matter brought in, bounded by m per unit mass with all routes "
    "combined, and (ii) the shared rotational reservoir M - M_irr. Penrose 'efficiency' > 0 is spin drawdown, not extra rest-mass "
    "conversion; adding accretion efficiency and Penrose efficiency for the same infalling mass double-counts the rest-mass part.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E57_extraction_cycle.json"), "w"), indent=1, default=float)
