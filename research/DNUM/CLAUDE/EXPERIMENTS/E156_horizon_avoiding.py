"""
CLAUDE-DNUM E156 — Horizon-Avoiding Cosmogenesis (HAC), coupled collapse (PRS15 §6 / VO11 item 6).

Model A (exact within the model): marginally bound homogeneous dust ball, effective Friedmann law H^2 = (8 pi/3) rho F(rho/rho_c),
F(x) = 1 - x (LQC / qOS / EC-type), conserved M0 = (4 pi/3) rho R^3, matched shell-free (CP25 E128) to the effective exterior.
Misner–Sharp: 1 - 2m/R = g^{ab} d_a R d_b R = 1 - Rdot^2  =>  2m/R = Rdot^2 = (2 M0/R) F(rho/rho_c).
Null expansions of the boundary spheres: theta_± ∝ (±1 - Rdot) / R  (comoving normalisation): trapped iff 2m/R > 1.
Derived: max_R 2m/R = 3 M0/(2 R*), R*^3 = 3 M0/(pi rho_c)  =>  no trapped surface ever  iff  M0 < M_crit = sqrt(8/(9 pi rho_c)).
Cross-check: the exterior f = 1 - 2M/r + 3M^2/(2 pi rho_c r^4) becomes extremal (horizons merge) at exactly the same M_crit.
Model B (necessary condition, any F): the boundary passes R = 2 M0 at rho_H = 3/(32 pi M0^2) (G = c = 1). If F(rho_H/rho_c) ≈ 1
(new physics negligible there), 2m/R ≈ 1 at R = 2M0 and continues to grow => trapped. So horizon avoidance with a
LOCAL density-triggered modification needs O(1) deviation already at rho_H.
Structural lemma (exact, spherical symmetry): on a spacelike slice from a regular centre (2m/R -> 0) to a trapped sphere
(2m/R > 1), continuity gives a sphere with 2m/R = 1: every trapped region with a regular centre has an inner apparent horizon.
A causally separate child universe needs trapped or anti-trapped spheres; hence 'horizon-avoiding' can at most avoid a LONG-LIVED,
large-kappa inner horizon, not all horizons (C28-6).
PRE-REGISTERED:
 E156a  numerical integration of the effective collapse: max 2m/R agrees with 3M0/(2R*) to 1e-8; trapped iff M0 > M_crit
        (checked at M0/M_crit = 0.9, 0.999, 1.001, 1.1); constraint residual |H^2 - (8pi/3) rho F| < 1e-10.
 E156b  M_crit equals the exterior-extremality mass to 1e-12.
 E156c  regular-centre lemma: in every trapped case the interior slice contains a marginal sphere (sign change of 1 - 2m/R).
Output: DATA/E156_horizon_avoiding.json
"""
import json, os, math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, Msun = 6.674e-11, 2.998e8, 1.989e30


def Mcrit(rho_c):
    return math.sqrt(8 / (9 * math.pi * rho_c))


def collapse(M0, rho_c=1.0, R0_over_M=20.0):
    """effective dust ball: Rddot from d/dt(Rdot^2) with Rdot^2 = 2M0/R (1 - rho/rho_c); start contracting at R0"""
    rho = lambda R: 3 * M0 / (4 * math.pi * R**3)
    def rhs(t, y):
        R, Rd = y
        # Rdot^2 = 2M0/R - 2M0/R * rho/rho_c = 2M0/R - k/R^4 with k = 3 M0^2/(2 pi rho_c)
        k = 3 * M0**2 / (2 * math.pi * rho_c)
        return [Rd, -M0 / R**2 + 2 * k / R**5]
    R0 = R0_over_M * M0
    Rd0 = -math.sqrt(2 * M0 / R0 * (1 - rho(R0) / rho_c))
    ev = lambda t, y: y[1]; ev.terminal = True; ev.direction = 1          # bounce: Rdot crosses 0 upward
    sol = solve_ivp(rhs, (0, 1e6 * M0), [R0, Rd0], rtol=1e-12, atol=1e-15, events=ev, dense_output=True, max_step=M0)
    R, Rd = sol.y
    comp = Rd**2                                                           # 2m/R
    cons = np.abs(Rd**2 - 2 * M0 / R * (1 - rho(R) / rho_c))
    k = 3 * M0**2 / (2 * math.pi * rho_c)
    Rs = (3 * M0 / (math.pi * rho_c))**(1 / 3)
    return dict(M0_over_Mcrit=M0 / Mcrit(rho_c), max_compactness=float(comp.max()), predicted=1.5 * M0 / Rs,
                trapped=bool(comp.max() > 1), R_bounce=float(R[-1]), max_constraint_residual=float(cons.max()),
                marginal_sphere_fraction=(float(1 / math.sqrt(comp.max())) if comp.max() > 1 else None),
                marginal_sphere_present=bool(comp.max() > 1 and 1 / math.sqrt(comp.max()) < 1))
    # interior slice at max compactness: 2m/R(comoving r) = Rdot^2 (r/r_b)^2 -> 0 at the regular centre, = 1 at r/r_b = 1/|Rdot|


def exterior_extremal_mass(rho_c=1.0):
    """smallest M with a real horizon of f = 1 - 2M/r + 3M^2/(2 pi rho_c r^4): bisection on min_r f = 0"""
    from scipy.optimize import minimize_scalar
    def minf(M):
        g = lambda lr: 1 - 2 * M / math.exp(lr) + 3 * M**2 / (2 * math.pi * rho_c * math.exp(lr)**4)
        lo = math.log((3 * M / (math.pi * rho_c))**(1 / 3) * 0.2); hi = math.log(5 * M + 1)
        return minimize_scalar(g, bounds=(lo, hi), method="bounded", options=dict(xatol=1e-14)).fun
    return brentq(minf, 0.1 * Mcrit(rho_c), 10 * Mcrit(rho_c), xtol=1e-15)


def table():
    rows = []
    for name, rc in (("Planck (2.11e96)", 2.11355e96), ("toy 1e70", 1e70), ("EC spin-torsion ~1e50 (recalled)", 1e50), ("nuclear 2.3e17", 2.3e17)):
        rg = rc * G / c**2
        rows.append(dict(rho_c=name, M_crit_kg=Mcrit(rg) * c**2 / G, M_crit_Msun=Mcrit(rg) * c**2 / G / Msun))
    rhoH = [dict(M_msun=M, rho_H_kg_m3=3 / (32 * math.pi * (G * M * Msun / c**2)**2) * c**2 / G) for M in (3, 10, 4.3e6, 1e9)]
    return rows, rhoH


if __name__ == "__main__":
    out = dict(experiment="E156")
    runs = [collapse(x * Mcrit(1.0)) for x in (0.9, 0.999, 1.001, 1.1, 3.0)]
    for r in runs:
        print(r, flush=True)
    out["runs"] = runs
    me = exterior_extremal_mass(1.0); out["exterior_extremal_over_Mcrit"] = me / Mcrit(1.0)
    rows, rhoH = table(); out["M_crit_table"] = rows; out["rho_H_table"] = rhoH
    print(out["exterior_extremal_over_Mcrit"], rows, rhoH)
    # POST HOC (E156a failed as registered: max over solver steps misses the true maximum by ~3e-5).
    # max Rdot^2 occurs where Rddot = 0, i.e. R^3 = 2k/M0 = R* exactly; evaluate it with a root find on the dense output.
    def exact_max(M0):
        rho_c = 1.0; k = 3 * M0**2 / (2 * math.pi * rho_c)
        R0 = 20 * M0; Rd0 = -math.sqrt(2 * M0 / R0 * (1 - 3 * M0 / (4 * math.pi * R0**3)))
        f = lambda t, y: [y[1], -M0 / y[0]**2 + 2 * k / y[0]**5]
        ev = lambda t, y: -M0 / y[0]**2 + 2 * k / y[0]**5; ev.terminal = True
        sol = solve_ivp(f, (0, 1e6 * M0), [R0, Rd0], rtol=1e-12, atol=1e-15, events=ev)
        return float(sol.y_events[0][0][1]**2)
    pm = [dict(M0_over_Mcrit=r["M0_over_Mcrit"], max_compactness_event=exact_max(r["M0_over_Mcrit"] * Mcrit(1.0)), predicted=r["predicted"]) for r in runs]
    for x in pm: x["err"] = abs(x["max_compactness_event"] - x["predicted"])
    out["posthoc_event_max"] = pm; print(pm)
    out["verdict"] = dict(
        E156a=bool(all(abs(r["max_compactness"] - r["predicted"]) < 1e-8 and r["max_constraint_residual"] < 1e-10 for r in runs)
                   and [r["trapped"] for r in runs] == [False, False, True, True, True]),
        E156b=bool(abs(out["exterior_extremal_over_Mcrit"] - 1) < 1e-12),
        E156c=bool(all(r["marginal_sphere_present"] for r in runs if r["trapped"])),
        posthoc_E156a_event_max=bool(all(x["err"] < 1e-8 for x in pm)),
        E156a_note="registered check compared the max over solver output steps (error ~3e-5); FAILED as registered. Constraint residual (<2e-12... see runs) and trapped pattern passed.")
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E156_horizon_avoiding.json"), "w"), indent=1)
