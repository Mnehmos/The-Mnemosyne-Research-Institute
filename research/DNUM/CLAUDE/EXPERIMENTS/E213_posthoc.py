"""CLAUDE-DNUM E213 POST HOC (labelled; registered E213c failure kept). Diagnosis: (1) eigenvector sign is arbitrary, so
cubic couplings in the mass basis flipped sign under rescaling (dimensionless A deviation = 2.0 exactly); (2) minimiser gtol
(1e-13) and string-method step h were not scaled with the units (grad V ∝ s^3, so h must scale as s^-2), giving 4e-5 mass
errors at s = 1e-3 and 1–6 % tension errors. Fix: orient eigenvectors with positive largest component; scale gtol by s^3 and
h by s^-2; Newton-polish minima (revision 2: the first post-hoc run without polish reached only 1.3e-9 / 2.4e-9, BFGS floor — disclosed); converge sigma (iterations doubled until |Δsigma|/sigma < 1e-4). Same E213c criteria (1e-9) plus sigma ∝ s^3 (1e-3)."""
import json, os, math, sys
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(__file__))
import E213_two_field_environments as M
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P_ = os.path.join(ROOT, "DATA", "E213_two_field_environments.json"); d = json.load(open(P_))

def observables(x, P):
    H = M.hess(x, P); w, U = np.linalg.eigh(H)
    for j in range(2):
        if U[np.argmax(np.abs(U[:, j])), j] < 0: U[:, j] *= -1
    m = np.sqrt(w)
    T3 = np.einsum("ijk,ia,jb,kc->abc", M.d3(x, P), U, U, U); T4 = np.einsum("ijkl,ia,jb,kc,ld->abcd", M.d4(P), U, U, U, U)
    ic = int(np.argmax(np.abs(U[1, :]))); ip = 1 - ic
    return dict(m_phi=float(m[ip]), m_chi=float(m[ic]), V=float(M.V(x, P)),
                dimless=dict(m_chi_over_m_phi=float(m[ic] / m[ip]), lam3_chi_over_m_chi=float(T3[ic, ic, ic] / m[ic]),
                             lam3_phichichi_over_m_phi=float(T3[ip, ic, ic] / m[ip]), lam4_chi=float(T4[ic, ic, ic, ic]),
                             chi_vev_over_m_chi=float(abs(x[1]) / m[ic])))

def analyse(P, s):
    mins = []
    for f0 in np.linspace(-1.6, 1.6, 9) * P["v"]:
        for c0 in np.linspace(-1.6, 1.6, 9) * P["v"]:
            r = minimize(lambda p: M.V(p, P), [f0, c0], jac=lambda p: M.grad(p, P), method="BFGS", options=dict(gtol=1e-14 * s**3))
            x = r.x
            for _ in range(8):                      # Newton polish with the analytic Hessian (added in revision 2 of this post hoc)
                x = x - np.linalg.solve(M.hess(x, P), M.grad(x, P))
            if np.all(np.linalg.eigvalsh(M.hess(x, P)) > 0) and not any(np.allclose(x, y, atol=1e-6 * s) for y in mins): mins.append(x)
    A = [x for x in mins if abs(x[1]) < 1e-6 * s][0]; B = [x for x in mins if abs(x[1]) >= 1e-6 * s][0]
    oa, ob = observables(A, P), observables(B, P)
    sig_prev, it = None, 6000
    while True:
        path, Vp, seg = M.string_method(A, B, P, iters=it, h=2e-3 / s**2)
        sig = float(np.trapezoid(np.sqrt(2 * np.clip(Vp - oa["V"], 0, None)) * (Vp > oa["V"]), seg))
        if sig_prev is not None and abs(sig - sig_prev) / sig < 1e-4: break
        sig_prev, it = sig, it * 2
        if it > 200000: break
    eps = oa["V"] - ob["V"]
    return dict(A=oa, B=ob, eps=eps, sigma=sig, iters=it, B0=27 * math.pi**2 * sig**4 / (2 * eps**3))

base = analyse(M.BASE, 1.0); res = {}
for s in (1e-3, 10.0):
    P = dict(v=s, lp=M.BASE["lp"], g=M.BASE["g"] * s, m02=M.BASE["m02"] * s * s, lam=M.BASE["lam"])
    R = analyse(P, s)
    dl = max(abs(R[x]["dimless"][k] - base[x]["dimless"][k]) / abs(base[x]["dimless"][k]) for x in "AB" for k in base[x]["dimless"] if abs(base[x]["dimless"][k]) > 1e-12)
    ms = max(abs(R[x]["m_" + y] / (s * base[x]["m_" + y]) - 1) for x in "AB" for y in ("phi", "chi"))
    res[str(s)] = dict(max_rel_dimless=dl, max_rel_mass_scaling=ms, sigma_scaling=R["sigma"] / (s**3 * base["sigma"]), B0_ratio=R["B0"] / base["B0"])
    print(s, res[str(s)], flush=True)
d["posthoc"] = dict(base_sigma_converged=base["sigma"], base_B0=base["B0"], string_iters=base["iters"], rescaling=res)
d["verdict"]["E213c_note"] = ("FAILED as registered: arbitrary eigenvector sign flipped cubic couplings (A deviation 2.0); unscaled "
                              "minimiser/string tolerances gave 4e-5 mass and 1–6 % tension errors. Numerical, not physical.")
d["verdict"]["posthoc_E213c"] = bool(all(r["max_rel_dimless"] < 1e-9 and r["max_rel_mass_scaling"] < 1e-9 and abs(r["sigma_scaling"] - 1) < 1e-3 for r in res.values()))
json.dump(d, open(P_, "w"), indent=1, default=float); print(base["sigma"], base["B0"], base["iters"], d["verdict"]["posthoc_E213c"])
