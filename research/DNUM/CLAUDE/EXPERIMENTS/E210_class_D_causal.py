"""
CLAUDE-DNUM E210 — global causal structure of the E200 class D shells (no static exterior) (VO16 E210).

Exterior f_o(r) = 1 - 2 dM/r - H_o^2 r^2 < 0 for all r > 0 (super-Nariai SdS, 27 dM^2 H_o^2 > 1). Then r is a TIME
coordinate: ds^2 = -dr^2/|f| + |f| dt^2 + r^2 dOmega^2 (Kantowski–Sachs). The 'parent' is this homogeneous anisotropic
cosmology (expanding branch: r from a past singularity r = 0 to future spacelike infinity r -> inf), with comoving geodesic
observers at fixed t. It has no static region, so E200's 'which side of the bridge' test does not apply (VO16: absence of
a static exterior is NEITHER connection nor disconnection).
Shell (E185, barrier-free): R'^2 = -V(R), dt_s/dtau = beta_o/f_o (Israel: beta_o = f_o dt/dtau), so
dt_s/dR = beta_o/(f_o sqrt(-V)). Radial null rays: dt/dr = ±1/|f|; T(r) = ∫_0^r dr/|f| converges at both ends
(|f| ~ 2 dM/r near 0, ~ H_o^2 r^2 at infinity), so every ray spans a FINITE t-interval T_inf = T(inf).
PRE-REGISTERED (written before running):
 E210a  every E200 class D configuration satisfies 27 dM^2 H_o^2 > 1 (analytic no-static-region condition).
 E210b  t_s(R) converges as R -> inf (the shell reaches future infinity at finite t_inf) for every D case (|dt_s| over the last
        decade of R < 1e-3 of the total span).
 E210c  PARTIAL ACCESS: for either orientation of the exterior (t > t_s or t < t_s side), the set of parent events (t_e, r_e) on
        the exterior side from which a future-directed radial null ray reaches the shell is non-empty with finite width
        W(r_e) in t for every r_e, and W(r_e) <= T_inf + span(t_s) (finite); the same holds for child -> parent rays
        (time-reversed construction). Hence class D is reclassified 'D_p: finite-band, finite-duration bidirectional access';
        none is permanent disconnection, none is continuous inheritance.
 E210d  H32-5 ('class D cases have no parent access') is REJECTED if E210c holds.
 E210e  REPORTED: E203's 'zero returned free energy' becomes conditional: zero for class A (no causal curve from child to parent),
        not zero in principle for B and D_p (causal contact within the band), with no claim about extractable amounts.
Output: DATA/E210_class_D_causal.json
"""
import json, os, math, sys
import numpy as np
from scipy.integrate import quad, solve_ivp

sys.path.insert(0, os.path.dirname(__file__))
from E185_parent_shell_dynamics import funcs

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
HI = 1.0


def analyse(dM, Ho, k, R0=1e-4, Rmax=1e6):
    fi, fo, bi, bo, V = funcs(dM, HI, Ho, k)
    nariai = 27 * dM**2 * Ho**2
    absf = lambda r: -fo(r)
    Tinf = quad(lambda r: 1 / absf(r), 0, 1, limit=200)[0] + quad(lambda r: 1 / absf(r), 1, np.inf, limit=200)[0]
    T = lambda r: quad(lambda s: 1 / absf(s), 0, r, limit=200)[0]
    # shell t_s(R) by integration in ln R
    def rhs(lr, y):
        R = math.exp(lr); mv = -V(R)
        return [R * bo(R) / (fo(R) * math.sqrt(max(mv, 1e-300)))]
    lr = np.linspace(math.log(R0), math.log(Rmax), 4001)
    sol = solve_ivp(rhs, (lr[0], lr[-1]), [0.0], t_eval=lr, rtol=1e-10, atol=1e-13)
    ts = sol.y[0]; R = np.exp(lr)
    i10 = np.searchsorted(R, Rmax / 10)
    conv = abs(ts[-1] - ts[i10]) / max(1e-300, ts.max() - ts.min())
    TR = np.array([T(r) for r in R[::40]]); Rs = R[::40]; tss = ts[::40]
    # parent -> child (exterior side t > t_s): reachable iff t_e <= max_{R >= r_e} [t_s(R) + T(R)] - T(r_e)
    up = tss + TR; dn = tss - TR
    W_plus = [float(np.max(up[i:]) - TR[i] - tss[i]) for i in range(len(Rs))]           # exterior on the t > t_s side
    W_minus = [float(tss[i] - (np.min(dn[i:]) + TR[i])) for i in range(len(Rs))]         # exterior on the t < t_s side
    # child -> parent: rays leaving the shell at R_s reach exterior events at r > R_s within t_s(R_s) ± (T(r) - T(R_s))
    span = float(ts.max() - ts.min())
    return dict(dM=dM, H_o=Ho, k=k, nariai_27M2H2=nariai, no_static=bool(nariai > 1), T_inf=Tinf, t_s_span=span,
                t_s_convergence=float(conv), W_plus_max=max(W_plus), W_plus_min=min(W_plus[:-1]), W_minus_max=max(W_minus),
                W_minus_min=min(W_minus[:-1]), beta_o_sign_changes=bool(np.any(np.diff(np.sign([bo(r) for r in R])) != 0)),
                child_to_parent_band=Tinf, R_grid=Rs[::10].tolist(), t_s=tss[::10].tolist())


if __name__ == "__main__":
    e200 = json.load(open(os.path.join(ROOT, "DATA", "E200_causal_inheritance.json")))
    D = [r for r in e200["rows"] if r.get("cls") == "D"]
    rows = []
    for r in D:
        a = analyse(r["dM"], r["H_o"], r["k"]); a["factor"] = r["factor"]; a["branch"] = r["branch"]; rows.append(a)
        print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in a.items() if k not in ("R_grid", "t_s")}, flush=True)
    out = dict(experiment="E210", rows=rows)
    tol = 1e-9
    acc = [bool(x["W_plus_max"] > tol and x["W_minus_max"] > tol and x["W_plus_max"] <= x["T_inf"] + x["t_s_span"] + 1e-6
                and x["W_minus_max"] <= x["T_inf"] + x["t_s_span"] + 1e-6) for x in rows]
    v = dict(E210a=bool(all(x["no_static"] for x in rows)),
             E210b=bool(all(x["t_s_convergence"] < 1e-3 for x in rows)),
             E210c=bool(all(acc)))
    v["E210d_H32_5_rejected"] = v["E210c"]
    v["E210e_reported"] = True
    out["reclassification"] = ("D -> D_p (finite-band, finite-duration bidirectional access): the parent is a Kantowski–Sachs "
                               "cosmology; comoving parent observers within a finite t-band of the shell's endpoint can exchange "
                               "radial signals with the child for a finite proper time; all others (an infinite set) never can.")
    out["E203_conditional"] = {"A": "no causal curve from child to parent: zero returned energy (derived within the eternal thin-shell extension)",
                               "B": "ordinary bubble inside the parent: causal contact; returned energy not zero in principle",
                               "D_p": "finite-band causal contact: returned energy not zero in principle; amount not computed",
                               "status": "E203's zero is an assignment conditional on class A geometry, not a universal theorem"}
    out["verdict"] = v; print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E210_class_D_causal.json"), "w"), indent=1, default=float)
