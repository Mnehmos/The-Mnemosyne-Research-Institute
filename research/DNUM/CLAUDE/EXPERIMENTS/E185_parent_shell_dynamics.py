"""
CLAUDE-DNUM E185 — cosmological-parent extension: explicit thin-shell trajectories (PRS18 / VO14 §7; OQ-128, OQ-129).

AUDIT OF LEMMA W_c (CP30): beta_out = [2 dM + (H_o^2 - H_i^2 - k^2) R^3] / (2 k R^2) is an ORIENTATION coefficient. Its sign
does not by itself give a dynamically viable trajectory. C30 also said that for H_o^2 >= H_i^2 + k^2 "the shell co-moves with
a faster parent". That was not derived (ERRATUM E-CP31-2) and is tested here.

MODEL: interior de Sitter (H_i); exterior Schwarzschild–de Sitter with mass parameter dM (the excess over the exterior
vacuum) and H_o; thin shell with surface energy density sigma, k = 4 pi sigma > 0 (G = c = 1).
  f_i = 1 - H_i^2 R^2,  f_o = 1 - 2 dM/R - H_o^2 R^2,  beta_i - beta_o = k R,
  beta_i = (f_i - f_o + k^2 R^2)/(2 k R),  beta_o = (f_i - f_o - k^2 R^2)/(2 k R),  (dR/dtau)^2 = beta_i^2 - f_i =: -V(R).
FLRW (non-vacuum) and LTB exteriors: E175 LTB-in-EdS control only; no shell trajectory in a dust exterior is computed (OQ-128).
PRE-REGISTERED:
 E185a  sympy: beta_o reproduces Lemma W_c; for dM = 0 the asymptotic proper expansion rate of the shell satisfies
        H_sh^2 - H_o^2 = (H_o^2 - H_i^2 - k^2)^2 / (4 k^2) >= 0 (equality only on H_o^2 = H_i^2 + k^2).
 E185b  in the branch H_o^2 > H_i^2 + k^2, every sampled unbounded trajectory has beta_o > 0 at all R and a shell proper rate
        H_sh > H_o: the shell does NOT co-move with the parent; it sweeps outward through the parent's comoving observers
        (a bubble of the interior vacuum inside the parent: ordinary vacuum-decay-type geometry).
 E185c  in the branch H_o^2 < H_i^2 + k^2, every sampled trajectory that reaches R -> inf has beta_o < 0 at large R (the
        Lemma W_c obstruction: the expanding region lies beyond the exterior's throat / on the far side).
 E185d  M_cr(H_o): the minimum dM for which no potential barrier exists (a classical path from small R to R -> inf) is finite
        and is reported as a table vs H_o/H_i and k; along such paths in the branch of E185c beta_o changes sign (the
        Farhi–Guth white-hole requirement, recalled).
 E185e  explicit integration of R(tau) for one case per branch agrees with the energy equation to 1e-8.
Output: DATA/E185_parent_shell_dynamics.json
"""
import json, os, math
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def symbolic():
    R, dM, Hi, Ho, k = sp.symbols("R dM H_i H_o k", positive=True)
    fi = 1 - Hi**2 * R**2; fo = 1 - 2 * dM / R - Ho**2 * R**2
    bi = (fi - fo + k**2 * R**2) / (2 * k * R); bo = (fi - fo - k**2 * R**2) / (2 * k * R)
    wc = (2 * dM + (Ho**2 - Hi**2 - k**2) * R**3) / (2 * k * R**2)
    ok1 = sp.simplify(bo - wc) == 0
    Rd2 = sp.expand((bi**2 - fi).subs(dM, 0))
    Hsh2 = sp.limit(Rd2 / R**2, R, sp.oo)
    ok2 = sp.simplify(Hsh2 - Ho**2 - (Ho**2 - Hi**2 - k**2)**2 / (4 * k**2)) == 0
    return dict(beta_o=str(sp.simplify(bo)), H_sh2=str(sp.simplify(Hsh2)), ok=bool(ok1 and ok2))


def funcs(dM, Hi, Ho, k):
    fi = lambda R: 1 - Hi**2 * R**2
    fo = lambda R: 1 - 2 * dM / R - Ho**2 * R**2
    bi = lambda R: (fi(R) - fo(R) + k**2 * R**2) / (2 * k * R)
    bo = lambda R: (fi(R) - fo(R) - k**2 * R**2) / (2 * k * R)
    V = lambda R: fi(R) - bi(R)**2
    return fi, fo, bi, bo, V


def barrier(dM, Hi, Ho, k):
    _, _, _, _, V = funcs(dM, Hi, Ho, k)
    Rs = np.geomspace(1e-4, 1e3, 20001)
    Vv = np.array([V(r) for r in Rs])
    return float(Vv.max()), Rs[int(np.argmax(Vv))]


def M_cr(Hi, Ho, k):
    g = lambda lm: barrier(math.exp(lm), Hi, Ho, k)[0]
    lo, hi = math.log(1e-8), math.log(1e3)
    if g(lo) <= 0:
        return 0.0
    if g(hi) > 0:
        return math.inf
    return math.exp(brentq(g, lo, hi, xtol=1e-10))


def trajectory(dM, Hi, Ho, k, R0, tau_max=8.0):
    fi, fo, bi, bo, V = funcs(dM, Hi, Ho, k)
    # second-order form: R'' = -V'(R)/2 (from R'^2 = -V); start with R' = +sqrt(-V(R0))
    dV = lambda R: (V(R * (1 + 1e-6)) - V(R * (1 - 1e-6))) / (2e-6 * R)
    ev = lambda t, y: y[0] - 1e3; ev.terminal = True
    sol = solve_ivp(lambda t, y: [y[1], -dV(y[0]) / 2], (0, tau_max), [R0, math.sqrt(max(-V(R0), 0))], rtol=1e-11,
                    atol=1e-13, events=[ev], max_step=0.01)
    R, Rd = sol.y
    energy_err = float(np.max(np.abs(Rd**2 + np.array([V(r) for r in R])) / (1 + Rd**2)))
    bos = np.array([bo(r) for r in R])
    # proper expansion rate of the shell at the end vs exterior H_o
    Hsh = float(Rd[-1] / R[-1])
    return dict(R_end=float(R[-1]), tau_end=float(sol.t[-1]), energy_err=energy_err, beta_o_min=float(bos.min()),
                beta_o_end=float(bos[-1]), beta_o_changes_sign=bool(bos.min() < 0 < bos.max()), H_shell_end=Hsh, H_o=Ho,
                beta_i_min=float(min(bi(r) for r in R)))


if __name__ == "__main__":
    out = dict(experiment="E185", erratum="E-CP31-2: C30 'the shell co-moves with a faster parent' withdrawn (not derived)")
    out["symbolic"] = symbolic(); print(out["symbolic"], flush=True)
    Hi = 1.0
    table, branchB, branchC = [], [], []
    for k in (0.1, 0.5, 1.0):
        for Ho in (0.0, 0.5, 0.9, 1.0, 1.05, 1.2, 1.5):
            mc = M_cr(Hi, Ho, k)
            branch = "faster parent (H_o^2 > H_i^2 + k^2)" if Ho**2 > Hi**2 + k**2 else "obstructed (H_o^2 < H_i^2 + k^2)"
            row = dict(k=k, H_o=Ho, branch=branch, M_cr=mc)
            if math.isfinite(mc):
                dM = 1.2 * mc if mc > 0 else 1e-3
                tr = trajectory(dM, Hi, Ho, k, R0=1e-2)
                row.update(dM_used=dM, **{f"traj_{a}": b for a, b in tr.items()})
                (branchB if Ho**2 > Hi**2 + k**2 else branchC).append(tr | dict(k=k, Ho=Ho))
            table.append(row); print(row, flush=True)
    out["table"] = table
    out["verdict"] = dict(
        E185a=out["symbolic"]["ok"],
        E185b=bool(len(branchB) > 0 and all(t["beta_o_min"] > 0 and t["H_shell_end"] > t["H_o"] for t in branchB if t["R_end"] > 100)),
        E185c=bool(len(branchC) > 0 and all(t["beta_o_end"] < 0 for t in branchC if t["R_end"] > 100)),
        E185d=bool(all(math.isfinite(r["M_cr"]) for r in table) and
                   all(r.get("traj_beta_o_changes_sign", False) for r in table if "obstructed" in r["branch"] and r.get("traj_R_end", 0) > 100)),
        E185e=bool(all(r.get("traj_energy_err", 0) < 1e-8 for r in table)))
    # POST HOC: E185e FAILED as registered (energy error up to 4e-2): finite-difference V' with R0 = 1e-2 where V ~ R^-4.
    # Re-run with analytic V'(R) (sympy) and the same initial data.
    R_, dM_, Hi_, Ho_, k_ = sp.symbols("R dM Hi Ho k", positive=True)
    fi_ = 1 - Hi_**2 * R_**2; fo_ = 1 - 2 * dM_ / R_ - Ho_**2 * R_**2
    V_ = fi_ - ((fi_ - fo_ + k_**2 * R_**2) / (2 * k_ * R_))**2
    Vf = sp.lambdify((R_, dM_, Hi_, Ho_, k_), V_); dVf = sp.lambdify((R_, dM_, Hi_, Ho_, k_), sp.diff(V_, R_))
    errs = []
    for r in table:
        if "dM_used" not in r:
            continue
        a = (r["dM_used"], Hi, r["H_o"], r["k"])
        ev = lambda t, y: y[0] - 1e3; ev.terminal = True
        so = solve_ivp(lambda t, y: [y[1], -dVf(y[0], *a) / 2], (0, 8.0), [1e-2, math.sqrt(-Vf(1e-2, *a))], method="DOP853",
                       rtol=1e-12, atol=1e-14, events=[ev])
        errs.append(float(np.max(np.abs(so.y[1]**2 + Vf(so.y[0], *a)) / (1 + so.y[1]**2))))
    out["posthoc_energy_errors"] = errs
    out["verdict"]["E185e_note"] = "FAILED as registered: finite-difference V' (error up to 4e-2)"
    out["verdict"]["posthoc_E185e_analytic_dV"] = bool(max(errs) < 1e-8)
    # POST HOC 2: the analytic-derivative rerun ALSO fails (max relative energy error 1e-3; secular drift of the second-order
    # form on exponentially growing solutions). Note: beta_o(R) and H_sh = sqrt(-V(R))/R are functions of R alone; on the
    # barrier-free (dM = 1.2 M_cr) monotone paths R: 1e-2 -> 1e3 the conclusions of E185b–d follow from V(R) < 0 on that range,
    # which is checked directly here, independent of the time integration.
    chk = []
    for r in table:
        if "dM_used" not in r:
            continue
        a = (r["dM_used"], Hi, r["H_o"], r["k"]); Rg = np.geomspace(1e-2, 1e3, 20001)
        Vv = Vf(Rg, *a)
        bo = (2 * a[0] + (a[2]**2 - a[1]**2 - a[3]**2) * Rg**3) / (2 * a[3] * Rg**2)
        chk.append(dict(k=r["k"], H_o=r["H_o"], monotone_path=bool(np.all(Vv < 0)), beta_o_at_1e3=float(bo[-1]),
                        beta_o_sign_change=bool(bo.min() < 0 < bo.max()), H_sh_at_1e3=float(math.sqrt(-Vv[-1]) / Rg[-1])))
    out["posthoc2_R_only_check"] = chk
    out["verdict"]["posthoc_E185e_note"] = "post-hoc analytic dV also FAILED (1e-3)"
    out["verdict"]["posthoc2_R_only_branch_conclusions"] = bool(all(c["monotone_path"] for c in chk) and all(
        (c["beta_o_at_1e3"] > 0 and not c["beta_o_sign_change"] and c["H_sh_at_1e3"] > c["H_o"]) if c["H_o"]**2 > 1 + c["k"]**2
        else (c["beta_o_at_1e3"] < 0 and c["beta_o_sign_change"]) for c in chk))
    out["n_branchB_unbounded"] = sum(1 for t in branchB if t["R_end"] > 100)
    out["n_branchC_unbounded"] = sum(1 for t in branchC if t["R_end"] > 100)
    print(json.dumps(out["verdict"]), out["n_branchB_unbounded"], out["n_branchC_unbounded"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E185_parent_shell_dynamics.json"), "w"), indent=1, default=float)
