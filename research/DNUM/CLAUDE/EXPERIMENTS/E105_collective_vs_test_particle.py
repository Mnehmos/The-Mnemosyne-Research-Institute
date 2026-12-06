"""
CLAUDE-DNUM E105 — stability: collective versus test-particle stability of collisionless (Einstein) shells, and the
cavity-resource coefficient restricted to collectively stable collisionless shells (Verification Order 06 item 2).

Shell of collisionless particles (total rest mass mu, specific angular momentum l, isotropic directions) at radius R between
Schwarzschild masses M- (inside; M- = 0 is a flat cavity) and M+ (outside). Rest-frame mass function m_s(R) = mu sqrt(1 + l^2/R^2).
Israel: sqrt(1 - 2M-/R + Rdot^2) - sqrt(1 - 2M+/R + Rdot^2) = m_s/R  =>  Rdot^2 + V(R) = 0,
   V(R) = 1 - 2M-/R - [dM/m_s(R) + m_s(R)/(2R)]^2,   dM = M+ - M-.
Static: V = V' = 0 (fixes l and dM given mu, R0, M-). Collective radial stability (mu, l, dM conserved): V''(R0) > 0.
Test-particle stability: a single particle with the shell's l displaced inward moves in M-, outward in M+; restoring
iff dV_eff/dr < 0 just inside and > 0 just outside, V_eff = (1 - 2M/r)(1 + l^2/r^2).
Collisionless shells have an equation of state fixed by the particles (P/sigma = l^2/(2(R^2 + l^2))), so the collective and
the single-particle problems differ: both are computed on the same static family.
Cavity case M- = 0: x = 2M+/R0 sets everything; kappa = M_p/(R ln D) with M_p = mu (rest mass), ln D = -1/2 ln(1-x).
Output: DATA/E105_collective_vs_test_particle.json
"""
import json, os, platform
import numpy as np
import sympy as sp
from scipy.optimize import brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E105", python=platform.python_version())
R, mu, l, dM, Mm = sp.symbols("R mu l dM M_m", positive=True)
ms = mu * sp.sqrt(1 + l**2 / R**2)
V = 1 - 2 * Mm / R - (dM / ms + ms / (2 * R))**2
V1, V2 = sp.diff(V, R), sp.diff(V, R, 2)
fV = sp.lambdify((R, mu, l, dM, Mm), V); fV1 = sp.lambdify((R, mu, l, dM, Mm), V1); fV2 = sp.lambdify((R, mu, l, dM, Mm), V2)
# Static family. Use the junction directly: given R0 = 1, M-, and outer compactness x+ = 2 M+/R0, the static Israel conditions
# give sigma and P; for collisionless matter P/sigma = l^2/(2(1 + l^2)) fixes l, and mu = m_s/sqrt(1 + l^2).
def static(xp, Mminus):
    qm, qp = np.sqrt(1 - 2 * Mminus), np.sqrt(1 - xp)
    s8 = 2 * (qm - qp)                               # 8 pi R sigma, R = 1
    P8 = (1 + qp**2) / (2 * qp) - (1 + qm**2) / (2 * qm)
    w = P8 / s8
    if not (0 < w < 0.5):
        return None
    l2 = 2 * w / (1 - 2 * w)
    msv = s8 / 2                                     # 4 pi R^2 sigma = R (q- - q+)
    return dict(l=np.sqrt(l2), mu=msv / np.sqrt(1 + l2), dM=xp / 2 - Mminus, w=w)
def test_particle(R0, lv, Mminus, Mplus):
    dVe = lambda r, M: 2 * M / r**2 * (1 + lv**2 / r**2) - (1 - 2 * M / r) * 2 * lv**2 / r**3
    return bool(dVe(R0, Mminus) < 0 < dVe(R0, Mplus))
rows = []
for Mminus in (0.0, 0.05, 0.15):
    for xp in np.linspace(2 * Mminus + 0.01, 0.99, 99):
        st = static(xp, Mminus)
        if st is None:
            continue
        chk = fV(1.0, st["mu"], st["l"], st["dM"], Mminus), fV1(1.0, st["mu"], st["l"], st["dM"], Mminus)
        v2 = fV2(1.0, st["mu"], st["l"], st["dM"], Mminus)
        row = dict(M_minus=Mminus, x_plus=float(xp), P_over_sigma=st["w"], l=st["l"], V=float(chk[0]), V1=float(chk[1]), V2=float(v2),
                   collective_stable=bool(v2 > 0), test_particle_stable=test_particle(1.0, st["l"], Mminus, xp / 2))
        if Mminus == 0.0:
            row["kappa"] = st["mu"] / (-0.5 * np.log(1 - xp))
            row["D"] = 1 / np.sqrt(1 - xp)
        rows.append(row)
def boundary(Mminus, key):
    r = [x for x in rows if x["M_minus"] == Mminus]
    flips = [(a["x_plus"], b["x_plus"]) for a, b in zip(r, r[1:]) if a[key] != b[key]]
    return flips
summary = {}
for Mminus in (0.0, 0.05, 0.15):
    summary[str(Mminus)] = dict(collective_flips=boundary(Mminus, "collective_stable"), test_particle_flips=boundary(Mminus, "test_particle_stable"),
                                max_residual=max(max(abs(x["V"]), abs(x["V1"])) for x in rows if x["M_minus"] == Mminus))
cav = [x for x in rows if x["M_minus"] == 0.0]
stable_cav = [x for x in cav if x["collective_stable"]]
best = min(stable_cav, key=lambda x: x["kappa"]) if stable_cav else None
out["A_rows"] = rows
out["A_summary"] = summary
out["B_cavity"] = dict(best_collective_stable=best, w_max_collisionless=0.5,
                       note="collisionless shells have P/sigma < 1/2 (l -> inf); the DEC shell optimum (P = sigma at x = 24/25) is not "
                            "collisionless: P/sigma = 1/2 is reached at a smaller compactness")
# compactness where P/sigma -> 1/2 for the cavity shell: (1+q^2)/(2q) - 1 = (1 - q)  =>  solve
q = sp.symbols("q", positive=True)
qs = [float(s) for s in sp.solve(sp.Eq((1 + q**2) / (2 * q) - 1, (1 - q)), q) if 0 < float(s) < 1]
out["B_cavity"]["x_at_w_half"] = [1 - v**2 for v in qs]
print(summary, best, out["B_cavity"]["x_at_w_half"])
json.dump(out, open(os.path.join(ROOT, "DATA", "E105_collective_vs_test_particle.json"), "w"), indent=1, default=float)
# ---------------- refine the collective boundary
def V2_of(xp, Mminus):
    st = static(xp, Mminus)
    return fV2(1.0, st["mu"], st["l"], st["dM"], Mminus)
ref = {}
for Mminus in (0.0, 0.05, 0.15):
    a, b = summary[str(Mminus)]["collective_flips"][0]
    xc = brentq(lambda x: V2_of(x, Mminus), a, b, xtol=1e-14)
    st = static(xc, Mminus)
    ref[str(Mminus)] = dict(x_crit=xc, P_over_sigma=st["w"], l=st["l"], R_over_Mplus=2 / xc,
                            kappa=(st["mu"] / (-0.5 * np.log(1 - xc))) if Mminus == 0 else None, D=1 / np.sqrt(1 - xc))
out["C_boundary"] = ref
out["verdict"] = ("Thin collisionless shells: test-particle stability holds throughout the static range (the shell sits at a kink of the "
                  "single-particle potential), but the collective radial mode is unstable beyond the x_crit listed. Collective stability "
                  "is the binding condition, the opposite ordering to a naive test-particle criterion. Restricted to collectively stable "
                  "collisionless cavity shells, kappa >= kappa(x_crit), far above the DEC shell value 0.497.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E105_collective_vs_test_particle.json"), "w"), indent=1, default=float)
print(ref)
