"""
CLAUDE-DNUM E295 — pinned composite wall (scalar-field wall; E288 apparatus) (CP40; registered in
CLAUDE/VALIDATION/CP40_preregistration.md, commit fc7c8f1, before this run).
V = V₃ + κ VS² (1 − u²)², u = φ/VS: raises the middle vacuum, keeps all three critical points.
 E295a  κ by bisection so the fully relaxed plateau width (u = ±½ crossings) is 12.0 ± 0.3; κ ∈ [1e-6, 1e-1]; m_M² > 0;
        +1 displacement of one sub-wall relaxes back within 0.1. κ = 0 reported.
 E295b  E288 arm rule on the pinned profile; A ∈ {0.03, 0.05, 0.1}; T iff ≥ 10/12 reversed above AND ≥ 10/12 ordinary below.
 E295c  |sub-wall shift| < 1.0 for A ≤ 0.05.  E295d linear prediction at A = 0.03 within 30 % in ≥ 6/8.
 E295e  fluctuation-operator bound states (pinned and unpinned); zero modes counted.
Pre-run analysis recorded in the CP40 log (before this script ran): V₃ = ½VS²W'(u)² is of BPS form, so the composite's plateau width is
an exact modulus; a constant middle-vacuum offset gives a constant attraction with no balancing repulsion. E295a is therefore
expected to fail; the registered procedure is run unchanged. If E295a fails, E295b–d are run POST HOC (labelled) on the
most-pinned converged profile found, for information only.
Output: DATA/E295_pinned_wall.json
"""
import json, os, math, sys, time
import numpy as np
from scipy.linalg import solve_banded, eigh_tridiagonal
sys.path.insert(0, os.path.dirname(__file__))
import E288_recoil_independent as W
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
VS = W.VS; V3o, dV3o, ddV3o = W.V3, W.dV3, W.ddV3


def set_kappa(k):
    def V3(p): u = p / VS; return V3o(p) + k * VS * VS * (1 - u * u)**2
    def dV3(p): u = p / VS; return dV3o(p) - 4 * k * VS * u * (1 - u * u)
    def ddV3(p): u = p / VS; return ddV3o(p) + k * (-4 + 12 * u * u)
    W.V3, W.dV3, W.ddV3 = V3, dV3, ddV3
    W.mL = math.sqrt(ddV3(-VS)); W.mH = math.sqrt(ddV3(VS))
    return math.sqrt(max(ddV3(0.0), 0.0)) if ddV3(0.0) > 0 else -math.sqrt(-ddV3(0.0))


def crossings(x, p):
    def cr(level):
        i = np.nonzero((p[:-1] - level) * (p[1:] - level) <= 0)[0]
        if len(i) == 0: return None
        i = i[np.argmin(np.abs(x[i]))]; return float(x[i] + (level - p[i]) / (p[i + 1] - p[i]) * (x[1] - x[0]))
    return cr(-0.5 * VS), cr(0.5 * VS)


def relax(p0, x, maxit=6000, tol=1e-9, dtau=2.0):
    dx = x[1] - x[0]; n = len(x); p = p0.copy(); lo, hi = p[0], p[-1]; hist = []
    for it in range(maxit):
        lap = np.zeros(n); lap[1:-1] = (p[2:] - 2 * p[1:-1] + p[:-2]) / dx**2
        r = lap - W.dV3(p); r[0] = r[-1] = 0; res = float(np.max(np.abs(r[5:-5])))
        if it % 200 == 0:
            a, b = crossings(x, p); hist.append((it, res, (b - a) if (a is not None and b is not None) else None))
        if res < tol: break
        ab = np.zeros((3, n)); ab[0, 1:] = -dtau / dx**2; ab[2, :-1] = -dtau / dx**2
        ab[1, :] = 1 + 2 * dtau / dx**2 + dtau * W.ddV3(p); ab[1, 0] = ab[1, -1] = 1; ab[0, 1] = 0; ab[2, -2] = 0
        p = p + solve_banded((1, 1), ab, dtau * r); p[0], p[-1] = lo, hi
    a, b = crossings(x, p)
    return p, dict(iters=it + 1, resid=res, width=(b - a) if (a is not None and b is not None) else None, xL=a, xH=b, hist=hist)


def bound_states(x, p, nev=6):
    dx = x[1] - x[0]; U = W.ddV3(p)[1:-1]
    d = 2 / dx**2 + U; e = -np.ones(len(d) - 1) / dx**2
    w = eigh_tridiagonal(d, e, select="i", select_range=(0, nev - 1), eigvals_only=True)
    return [float(v) for v in w]


if __name__ == "__main__":
    from multiprocessing import Pool
    t0 = time.time(); out = dict(experiment="E295")
    X, dx = 60.0, 0.01; x = np.arange(-X, X + dx / 2, dx)
    # κ = 0 reference (E288 potential) and its zero modes
    set_kappa(0.0); p0 = W.guess(x, "three"); pz, iz = relax(p0, x, maxit=6000)
    out["kappa0"] = dict(iz, bound=bound_states(x, pz), mM=math.sqrt(W.ddV3(0.0)))
    print("kappa0", {k: v for k, v in out["kappa0"].items() if k != "hist"}, flush=True)
    # E295a scan + bisection on width
    scan = []
    for k in np.geomspace(1e-6, 1e-1, 16):
        mM = set_kappa(float(k)); p, info = relax(W.guess(x, "three"), x)
        scan.append(dict(kappa=float(k), mM=mM, **{q: info[q] for q in ("iters", "resid", "width")}))
        print("scan", scan[-1], flush=True)
    out["E295a_scan"] = scan
    ok = [s for s in scan if s["width"] is not None and s["resid"] < 1e-9]
    target = None
    for i in range(len(ok) - 1):
        if (ok[i]["width"] - 12) * (ok[i + 1]["width"] - 12) <= 0: target = (ok[i]["kappa"], ok[i + 1]["kappa"])
    kap = None; pin = None
    if target:
        lo, hi = target
        for _ in range(30):
            mid = math.sqrt(lo * hi); set_kappa(mid); p, info = relax(W.guess(x, "three"), x)
            if info["width"] is None: break
            if abs(info["width"] - 12) <= 0.3: kap = mid; pin = (p, info); break
            if (info["width"] - 12) * (ok[0]["width"] - 12) > 0: lo = mid
            else: hi = mid
    out["E295a_kappa"] = kap
    stiff = None
    if pin:
        p, info = pin; xl, xh = info["xL"], info["xH"]
        shifted = np.interp(x, x + np.where(x < 0, 1.0, 0.0), p)            # displace the light-side sub-wall by +1
        p2, i2 = relax(shifted, x); stiff = dict(width_after=i2["width"], back=abs(i2["width"] - info["width"]) < 0.1)
    out["E295a_restoring"] = stiff
    out["E295a"] = bool(kap is not None and stiff and stiff["back"])
    print("E295a", out["E295a"], kap, stiff, flush=True)
    # E295e: zero-mode count vs κ
    out["E295e"] = []
    for k in (0.0, 1e-4, 1e-2):
        set_kappa(k); p, info = relax(W.guess(x, "three"), x)
        out["E295e"].append(dict(kappa=k, width=info["width"], resid=info["resid"], lowest_eigs=bound_states(x, p), mL=W.mL, mH=W.mH))
        print("E295e", out["E295e"][-1], flush=True)
    # E295b–d (registered if E295a passed; otherwise POST HOC on the most-pinned converged profile = largest κ with residual < 1e-9)
    use = kap if kap is not None else (max(ok, key=lambda s: s["kappa"])["kappa"] if ok else None)
    out["E295bcd_status"] = "registered" if kap is not None else "POST HOC (E295a failed): most-pinned converged profile, information only"
    if use is not None:
        set_kappa(use); pf, info = relax(W.guess(x, "three"), x); xf = x
        def Rstar(om): kL = math.sqrt(om * om - W.mL**2); kH = math.sqrt(om * om - W.mH**2); return (kL - kH) / (kL + kH)
        e275 = json.load(open(os.path.join(ROOT, "DATA", "E275_reflective_walls.json"))); e275om = sorted(set(round(r["omega"], 4) for r in e275["runs"]))
        excl = lambda om: any(abs(om - o) <= 0.03 + 1e-9 for o in e275om)
        grid = np.round(np.arange(1.55, 4.0 + 1e-9, 0.01), 2); Rg = {float(om): W.R_of_omega(xf, pf, float(om), "three")[0] for om in grid if om > W.mH + 1e-6}
        above = [o for o in (1.60, 2.00, 2.40) if o > W.mH]
        for om in grid:
            if om > 2.55 and not excl(om) and float(om) in Rg and Rg[float(om)] > 3 * Rstar(om): above.append(float(om)); break
        below = []
        for om in grid:
            if om >= 2.95 and not excl(om) and float(om) in Rg and Rg[float(om)] < 0.1 * Rstar(om) and all(abs(om - b) >= 0.15 - 1e-9 for b in below):
                below.append(float(om))
            if len(below) == 4: break
        out["arms"] = dict(ABOVE=above, BELOW=below, kappa=use, width=info["width"])
        xg, p0g, resg = W.profile_on_grid("three", xf, pf); out["grid_profile_residual"] = resg
        jobs = [("three", om, A, xg, p0g, W.R_of_omega(xf, pf, om, "three")[0]) for om in above + below for A in (0.03, 0.05, 0.1)]
        with Pool(4) as pl: runs = pl.map(W.run_packet, jobs)
        out["runs"] = runs
        ab = [r for r in runs if r["omega"] in above]; bl = [r for r in runs if r["omega"] in below]
        out["n_reversed_above"] = sum(r["reversed"] for r in ab); out["n_ordinary_below"] = sum(r["ordinary"] for r in bl)
        out["E295b"] = bool(out["n_reversed_above"] >= 10 and out["n_ordinary_below"] >= 10)
        sm = [r for r in runs if r["A"] <= 0.05]; out["E295c"] = bool(all(abs(r["sub_L_shift"]) < 1 and abs(r["sub_H_shift"]) < 1 for r in sm))
        d = [r for r in runs if r["A"] == 0.03]
        out["E295d_n"] = sum(abs(r["dP_over_E"] - r["pred_dP_over_E"]) < 0.3 * abs(r["pred_dP_over_E"]) for r in d); out["E295d"] = bool(out["E295d_n"] >= 6)
        print({k: out[k] for k in ("arms", "n_reversed_above", "n_ordinary_below", "E295b", "E295c", "E295d", "E295bcd_status")}, flush=True)
    out["H40_3"] = bool(out["E295a"] and out.get("E295b", False))
    out["wall_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ROOT, "DATA", "E295_pinned_wall.json"), "w"), indent=1, default=float)
