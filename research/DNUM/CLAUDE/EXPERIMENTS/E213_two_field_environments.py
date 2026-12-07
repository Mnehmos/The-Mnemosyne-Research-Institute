"""
CLAUDE-DNUM E213 — environmental effective physics in a two-field model (VO16 E213). Illustrative renormalisable 4-D scalar
theory (NOT a proposed theory of nature):
   V(phi, chi) = U(phi) + (1/2) m^2(phi) chi^2 + (lam/4) chi^4,  U = (lp/4)(phi^2 - v^2)^2,  m^2(phi) = m0^2 + g phi.
Near phi = +v: m^2 > 0 -> chi unbroken (vacuum A). Near phi = -v: m^2 = m0^2 - g v < 0 if g v > m0^2 -> chi condenses (vacuum B,
Z2: chi -> -chi spontaneously broken). The phi-chi^2 coupling also shifts the phi minima. Benchmark (units of v):
v = 1, lp = 0.5, g = 0.4, m0^2 = 0.1, lam = 0.5.
Quantities: minima, Hessian masses, effective couplings (3rd/4th derivatives in the mass basis), minimum-energy path (string
method), barrier height, thin-wall tension sigma = ∫ sqrt(2 (V - V_A)) dl along the path between the vacua (valid when
eps << barrier), flat-space thin-wall exponent B0 = 27 pi^2 sigma^4/(2 eps^3), one-loop Coleman–Weinberg correction
V1 = sum_i m_i^4 (ln(m_i^2/Q^2) - 3/2)/(64 pi^2) over the field-dependent scalar Hessian eigenvalues (Q = v; scalar loops only).
PRE-REGISTERED:
 E213a  exactly two vacuum classes: A (chi = 0, phi ≈ +v) and B (chi = ±chi0 ≠ 0, phi ≈ -v); V_B < V_A; Hessians positive definite.
 E213b  dimensionless observables differ between A and B: |m_chi/m_phi (A) / m_chi/m_phi (B) - 1| > 0.1; the chi^3 vertex
        vanishes in A (|.|/m < 1e-10) and not in B (Z2 broken).
 E213c  unit-change control: rescaling every dimensionful parameter (v -> s v, m0^2 -> s^2 m0^2, g -> s g) leaves all
        dimensionless observables unchanged (1e-9) while masses scale ∝ s (1e-9), for s ∈ {1e-3, 10}.
 E213d  one-loop: relative shifts of eps = V_A - V_B and of all vacuum masses < 10 %, and the vacuum ordering is preserved.
 E213e  REPORTED: barrier height, eps/barrier (thin-wall validity), sigma, B0.
Output: DATA/E213_two_field_environments.json
"""
import json, os, math
import numpy as np
from scipy.optimize import minimize

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
BASE = dict(v=1.0, lp=0.5, g=0.4, m02=0.1, lam=0.5)


def V(p, P):
    f, c = p
    return P["lp"] / 4 * (f * f - P["v"]**2)**2 + 0.5 * (P["m02"] + P["g"] * f) * c * c + P["lam"] / 4 * c**4


def grad(p, P):
    f, c = p
    return np.array([P["lp"] * f * (f * f - P["v"]**2) + 0.5 * P["g"] * c * c, (P["m02"] + P["g"] * f) * c + P["lam"] * c**3])


def hess(p, P):
    f, c = p
    return np.array([[P["lp"] * (3 * f * f - P["v"]**2), P["g"] * c], [P["g"] * c, P["m02"] + P["g"] * f + 3 * P["lam"] * c * c]])


def d3(p, P):
    """third derivatives T[i,j,k]"""
    f, c = p; T = np.zeros((2, 2, 2))
    T[0, 0, 0] = 6 * P["lp"] * f
    T[0, 1, 1] = T[1, 0, 1] = T[1, 1, 0] = P["g"]
    T[1, 1, 1] = 6 * P["lam"] * c
    return T


def d4(P):
    T = np.zeros((2, 2, 2, 2)); T[0, 0, 0, 0] = 6 * P["lp"]; T[1, 1, 1, 1] = 6 * P["lam"]; return T


def minima(P):
    found = []
    for f0 in np.linspace(-1.6, 1.6, 9) * P["v"]:
        for c0 in np.linspace(-1.6, 1.6, 9) * P["v"]:
            r = minimize(lambda p: V(p, P), [f0, c0], jac=lambda p: grad(p, P), method="BFGS", options=dict(gtol=1e-13))
            x = r.x
            if np.all(np.linalg.eigvalsh(hess(x, P)) > 0) and not any(np.allclose(x, y, atol=1e-6 * P["v"]) for y in found):
                found.append(x)
    return found


def observables(x, P):
    H = hess(x, P); w, U = np.linalg.eigh(H); m = np.sqrt(w)
    T3 = np.einsum("ijk,ia,jb,kc->abc", d3(x, P), U, U, U); T4 = np.einsum("ijkl,ia,jb,kc,ld->abcd", d4(P), U, U, U, U)
    # label eigenvectors: 'chi-like' = larger chi component
    ichi = int(np.argmax(np.abs(U[1, :]))); iphi = 1 - ichi
    return dict(phi=float(x[0]), chi=float(x[1]), V=float(V(x, P)), m_phi=float(m[iphi]), m_chi=float(m[ichi]),
                mixing_angle=float(math.atan2(abs(U[1, iphi]), abs(U[0, iphi]))),
                lam3_chi=float(T3[ichi, ichi, ichi]), lam3_phichichi=float(T3[iphi, ichi, ichi]), lam4_chi=float(T4[ichi, ichi, ichi, ichi]),
                dimless=dict(m_chi_over_m_phi=float(m[ichi] / m[iphi]), lam3_chi_over_m_chi=float(T3[ichi, ichi, ichi] / m[ichi]),
                             lam3_phichichi_over_m_phi=float(T3[iphi, ichi, ichi] / m[iphi]), lam4_chi=float(T4[ichi, ichi, ichi, ichi]),
                             chi_vev_over_m_chi=float(abs(x[1]) / m[ichi])))


def string_method(xa, xb, P, n=201, iters=6000, h=2e-3):
    path = np.linspace(xa, xb, n)
    for _ in range(iters):
        G = np.array([grad(p, P) for p in path]); path[1:-1] -= h * G[1:-1]
        seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(path, axis=0), axis=1))]
        s = np.linspace(0, seg[-1], n)
        path = np.column_stack([np.interp(s, seg, path[:, 0]), np.interp(s, seg, path[:, 1])])
    Vp = np.array([V(p, P) for p in path])
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(path, axis=0), axis=1))]
    return path, Vp, seg


def cw(x, P, Q=None):
    Q = P["v"] if Q is None else Q
    w = np.linalg.eigvalsh(hess(x, P))
    return float(sum(m2 * m2 * (math.log(abs(m2) / Q**2) - 1.5) for m2 in w if abs(m2) > 1e-300) / (64 * math.pi**2))


def analyse(P):
    mins = minima(P)
    A = [x for x in mins if abs(x[1]) < 1e-6 * P["v"]]; B = [x for x in mins if abs(x[1]) >= 1e-6 * P["v"]]
    oa = observables(A[0], P); ob = observables(B[0], P)
    path, Vp, seg = string_method(A[0], B[0], P)
    VA = oa["V"]; eps = VA - ob["V"]
    imax = int(np.argmax(Vp)); barrier = float(Vp[imax] - VA)
    sig = float(np.trapezoid(np.sqrt(2 * np.clip(Vp - min(VA, Vp.min()) - 0.0, 0, None) * (Vp > VA - 1e-15) + 0.0), seg))
    # thin-wall tension: integrate sqrt(2 (V - V_A)) over the part of the path with V > V_A (the barrier)
    above = Vp > VA
    sig = float(np.trapezoid(np.sqrt(2 * np.clip(Vp - VA, 0, None)) * above, seg))
    return dict(n_minima=len(mins), A=oa, B=ob, n_B=len(B), eps=eps, barrier=barrier, eps_over_barrier=eps / barrier, sigma=sig,
                B0=27 * math.pi**2 * sig**4 / (2 * eps**3), saddle=[float(path[imax, 0]), float(path[imax, 1])])


if __name__ == "__main__":
    out = dict(experiment="E213", params=BASE)
    R = analyse(BASE); out["base"] = R
    print({k: v for k, v in R.items() if k not in ("A", "B")}, flush=True); print("A", R["A"]); print("B", R["B"], flush=True)
    resc = {}
    for s in (1e-3, 10.0):
        P = dict(v=s, lp=BASE["lp"], g=BASE["g"] * s, m02=BASE["m02"] * s * s, lam=BASE["lam"])
        Rs = analyse(P)
        dA = max(abs(Rs["A"]["dimless"][k] - R["A"]["dimless"][k]) / max(1e-300, abs(R["A"]["dimless"][k])) for k in R["A"]["dimless"] if abs(R["A"]["dimless"][k]) > 1e-12)
        dB = max(abs(Rs["B"]["dimless"][k] - R["B"]["dimless"][k]) / abs(R["B"]["dimless"][k]) for k in R["B"]["dimless"])
        mass = max(abs(Rs[x]["m_" + y] / (s * R[x]["m_" + y]) - 1) for x in "AB" for y in ("phi", "chi"))
        resc[str(s)] = dict(max_rel_dimless_A=dA, max_rel_dimless_B=dB, max_rel_mass_scaling=mass,
                            eps_scaling=Rs["eps"] / (s**4 * R["eps"]), sigma_scaling=Rs["sigma"] / (s**3 * R["sigma"]), B0_ratio=Rs["B0"] / R["B0"])
        print(s, resc[str(s)], flush=True)
    out["E213c_rescaling"] = resc
    # one-loop
    xA = np.array([R["A"]["phi"], R["A"]["chi"]]); xB = np.array([R["B"]["phi"], R["B"]["chi"]])
    Veff = lambda p: V(p, BASE) + cw(p, BASE)
    rA = minimize(Veff, xA, method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-16, maxiter=20000)).x
    rB = minimize(Veff, xB, method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-16, maxiter=20000)).x
    eps1 = Veff(rA) - Veff(rB)
    def numhess(fn, x, h=1e-4):
        Hm = np.zeros((2, 2))
        for i in range(2):
            for j in range(2):
                e = np.eye(2)
                Hm[i, j] = (fn(x + h * e[i] + h * e[j]) - fn(x + h * e[i] - h * e[j]) - fn(x - h * e[i] + h * e[j]) + fn(x - h * e[i] - h * e[j])) / (4 * h * h)
        return np.sqrt(np.sort(np.linalg.eigvalsh(Hm)))
    mA0, mB0 = np.sqrt(np.sort(np.linalg.eigvalsh(hess(xA, BASE)))), np.sqrt(np.sort(np.linalg.eigvalsh(hess(xB, BASE))))
    mA1, mB1 = numhess(Veff, rA), numhess(Veff, rB)
    out["E213d_one_loop"] = dict(eps_tree=R["eps"], eps_1loop=float(eps1), rel_eps=float(abs(eps1 / R["eps"] - 1)),
                                 masses_tree=dict(A=mA0.tolist(), B=mB0.tolist()), masses_1loop=dict(A=mA1.tolist(), B=mB1.tolist()),
                                 rel_mass=float(max(np.max(np.abs(mA1 / mA0 - 1)), np.max(np.abs(mB1 / mB0 - 1)))),
                                 vacuum_shift=dict(A=(rA - xA).tolist(), B=(rB - xB).tolist()), ordering_preserved=bool(eps1 > 0))
    print(out["E213d_one_loop"], flush=True)
    v = dict(E213a=bool(R["n_minima"] == 3 and R["n_B"] == 2 and R["A"]["phi"] > 0 and R["B"]["phi"] < 0 and R["eps"] > 0),
             E213b=bool(abs(R["A"]["dimless"]["m_chi_over_m_phi"] / R["B"]["dimless"]["m_chi_over_m_phi"] - 1) > 0.1
                        and abs(R["A"]["lam3_chi"]) / R["A"]["m_chi"] < 1e-10 and abs(R["B"]["lam3_chi"]) / R["B"]["m_chi"] > 1e-3),
             E213c=bool(all(r["max_rel_dimless_A"] < 1e-9 and r["max_rel_dimless_B"] < 1e-9 and r["max_rel_mass_scaling"] < 1e-9 for r in resc.values())),
             E213d=bool(out["E213d_one_loop"]["rel_eps"] < 0.1 and out["E213d_one_loop"]["rel_mass"] < 0.1 and out["E213d_one_loop"]["ordering_preserved"]),
             E213e_reported=True)
    out["verdict"] = v; print(json.dumps(v))
    out["interpretation"] = ("Vacua A and B are two environments of ONE theory with different dimensionless low-energy physics "
                             "(chi mass ratio, Z2 symmetric vs broken, cubic chi vertex present only in B). The parameters of the "
                             "underlying Lagrangian are identical in both: 'different effective laws' here means different "
                             "vacuum-dependent couplings, not different fundamental laws. Unit rescaling changes no dimensionless "
                             "observable (E213c).")
    json.dump(out, open(os.path.join(ROOT, "DATA", "E213_two_field_environments.json"), "w"), indent=1, default=float)
