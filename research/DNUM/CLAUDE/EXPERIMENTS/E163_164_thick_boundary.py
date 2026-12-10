"""
CLAUDE-DNUM E163 + E164 — finite-thickness boundaries and Misner–Sharp mass monotonicity (PRS16 VO12 §5–§6).

E164 (theorem, spherical symmetry, Einstein or effective-Einstein form; G = 1). Misner–Sharp m = (R/2)(1 - g^{ab} d_aR d_bR).
  Identity:  d_a m = 4 pi R^2 (T_a^b - delta_a^b T2) d_b R,   T2 = trace of T over the (t, r) plane.            [sympy below]
  On a spacelike slice with unit normal n and outward unit tangent s, R_s = s·dR, R_n = n·dR, rho = T(n,n), j = T(n,s):
        dm/ds = 4 pi R^2 (rho R_s - j R_n),       1 - 2m/R = R_s^2 - R_n^2.
  LEMMA M (Hayward-type monotonicity; Hayward 1996 UNREAD, recalled): where the slice is UNTRAPPED (|R_n| < R_s) and the dominant
  energy condition rho >= |j| holds, dm/ds >= 4 pi R^2 rho (R_s - |R_n|) >= 0. In (anti-)trapped regions the sign is not fixed.
  COROLLARY T (thick-wall obstruction). Let the slice be asymptotically flat (m -> M), R-monotone (R_s > 0: no neck), and let S_m be
  its OUTERMOST marginal sphere (2m = R). If DEC holds outside S_m, then R(S_m) = 2 m(S_m) <= 2M. Hence on any such slice every sphere
  with R > 2M is untrapped: an anti-trapped (inflating) region of areal radius > 2M cannot sit on an R-monotone slice. Either
  (i) the slice has a neck (R_s = 0; there 2m/R = 1 + R_n^2 >= 1: a marginal/(anti-)trapped neck — the far-side branch of E158), or
  (ii) DEC fails outside S_m, with EXACT integrated deficit  ∫_{S_m}^{inf} 4 pi R^2 (R_n j - R_s rho)_+ ds >= R(S_m)/2 - M, or
  (iii) the anti-trapped region lies inside R <= 2M of the exterior (white-hole-type region of the exterior, i.e. it emerged from
        a past anti-trapped region — the Farhi–Guth initial-singularity branch when NEC holds).
  Spreading the wall (finite thickness) changes WHERE the deficit sits, not its integral: it is fixed by the endpoints (theorem).
E163 (numerical, specified matter model: canonical scalar phi with V >= 0, which satisfies DEC identically).
  Initial data on an umbilic slice K_ij = kappa(R) gamma_ij (flat-slicing of de Sitter in the core, kappa = H), areal coordinate R:
        dm/dR = 4 pi R^2 (rho - j U / R_s),  dkappa/dR = -4 pi j / R_s,  U = R_n = kappa R,  R_s = sqrt(1 - 2m/R + U^2),
        rho = Pi^2/2 + phi_s^2/2 + V, j = -Pi phi_s, p_r = Pi^2/2 + phi_s^2/2 - V, p_t = Pi^2/2 - phi_s^2/2 - V, phi_s = R_s dphi/dR.
  Core: phi = v (V = rho_V = 3H^2/(8 pi)), Pi = 0; wall: phi = v (1 - tanh((R - R_w)/w))/2; Pi = -beta dphi/dR (j > 0 lowers kappa).
  V = rho_V (3x^2 - 2x^3), x = phi/v (V >= 0 on [0, v]; data only — the core is not a stable false vacuum in this V).
  beta is shot so that kappa(R_out) = 0 (time-symmetric, asymptotically static outside). Outcomes: solution (record M, R_m) or
  neck (R_s^2 <= 0 before R_out: an R-monotone slice does not exist).
  Independent constraint check: 3-Ricci from the metric dR^2/R_s^2 + R^2 dOmega^2, ^3R = 4 mu'/R^2 with 1 - 2mu/R = R_s^2, compared
  with 16 pi rho - 6 kappa^2 (Hamiltonian constraint).
PRE-REGISTERED:
 E164a  sympy: the d_a m identity in double-null form, both components, exactly.
 E163a  every solution found has R_m <= 2M (Corollary T) and DEC satisfied (rho >= |j|) everywhere.
 E163b  for every (R_w H >= 1.5) configuration: no R-monotone solution with R_m > 2M exists; outcomes are either M >= R_m/2 or neck.
 E163c  Hamiltonian-constraint residual (independent 3-Ricci finite difference) < 1e-6 relative in every solution.
 E163d  phantom control (kinetic sign flipped in the wall, DEC violated): the integrated deficit equals R_m/2 - M to 1e-6
        whenever R_m > 2M occurs (exact-budget identity), i.e. negative energy is redistributed, not removed.
Output: DATA/E163_164_thick_boundary.json
"""
import json, os, math
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def sympy_identity():
    u, v, th, ph = sp.symbols("u v theta phi")
    f = sp.Function("f")(u, v); R = sp.Function("R")(u, v)
    X = [u, v, th, ph]
    g = sp.diag(0, 0, R**2, R**2 * sp.sin(th)**2); g[0, 1] = g[1, 0] = -sp.exp(-f)
    from E162_defocusing_budget import einstein
    _, Gt = einstein(g, X)
    T = Gt / (8 * sp.pi)
    gi = g.inv()
    m = R / 2 * (1 - sum(gi[a, b] * sp.diff(R, X[a]) * sp.diff(R, X[b]) for a in range(2) for b in range(2)))
    T2 = sum(gi[a, b] * T[a, b] for a in range(2) for b in range(2))
    ok = []
    for a in range(2):
        Tmix = [sum(T[a, cc] * gi[cc, b] for cc in range(2)) for b in range(2)]
        rhs = 4 * sp.pi * R**2 * sum((Tmix[b] - (1 if a == b else 0) * T2) * sp.diff(R, X[b]) for b in range(2))
        ok.append(sp.simplify(sp.diff(m, X[a]) - rhs) == 0)
    return dict(E164a=bool(all(ok)))


def data(H, Rw, w, vamp, beta, phantom=False, Rout=None, n_out=4000):
    rhoV = 3 * H * H / (8 * math.pi)
    Rout = Rout or (Rw + 12 * w + 6 / H)
    phi = lambda R: vamp * (1 - math.tanh((R - Rw) / w)) / 2
    dphi = lambda R: -vamp / (2 * w) / math.cosh((R - Rw) / w)**2
    V = lambda p: rhoV * (3 * (p / vamp)**2 - 2 * (p / vamp)**3)
    sgn = -1.0 if phantom else 1.0
    def matter(R, m, kap):
        U = kap * R; Rs2 = 1 - 2 * m / R + U * U
        Rs = math.sqrt(max(Rs2, 1e-300))
        Pi = -beta * dphi(R); ps = Rs * dphi(R)
        rho = sgn * (Pi * Pi / 2 + ps * ps / 2) + V(phi(R)); j = -sgn * Pi * ps
        pr = sgn * (Pi * Pi / 2 + ps * ps / 2) - V(phi(R)); pt = sgn * (Pi * Pi / 2 - ps * ps / 2) - V(phi(R))
        return U, Rs2, Rs, rho, j, pr, pt
    def rhs(R, y):
        m, kap = y
        U, Rs2, Rs, rho, j, _, _ = matter(R, m, kap)
        return [4 * math.pi * R * R * (rho - j * U / Rs), -4 * math.pi * j / Rs]
    ev = lambda R, y: 1 - 2 * y[0] / R + (y[1] * R)**2 - 1e-10; ev.terminal = True
    R0 = 1e-4 / H
    sol = solve_ivp(rhs, (R0, Rout), [H * H * R0**3 / 2, H], rtol=1e-11, atol=1e-14, events=ev, dense_output=True, max_step=min(w, 1 / H) / 20)
    return sol, matter, Rout


def analyse(sol, matter, H):
    R = np.linspace(sol.t[0], sol.t[-1], 6000)
    m, kap = sol.sol(R)
    rows = [matter(r, mm, kk) for r, mm, kk in zip(R, m, kap)]
    U, Rs2, Rs, rho, j, pr, pt = (np.array(x) for x in zip(*rows))
    C = 2 * m / R
    anti = np.where((C >= 1) & (U > 0))[0]
    Rm = float(R[anti[-1]]) if len(anti) else 0.0
    # independent Hamiltonian check: mu = R (1 - Rs^2)/2, 3R = 4 mu'/R^2 ; compare with 16 pi rho - 6 kappa^2
    mu = R * (1 - Rs2) / 2
    R3 = 4 * np.gradient(mu, R, edge_order=2) / R**2
    hres = np.abs(R3 - (16 * math.pi * rho - 6 * kap**2)) / (16 * math.pi * np.abs(rho) + 6 * kap**2 + 1e-30)
    dec = bool(np.all(rho >= np.abs(j) - 1e-12))
    # deficit integral outside R_m: ∫ 4 pi R^2 (R_n j - R_s rho)_+ ds, ds = dR / R_s
    outside = R >= Rm
    integrand = 4 * math.pi * R**2 * np.maximum(U * j - Rs * rho, 0) / Rs
    deficit = float(np.trapezoid(integrand[outside], R[outside])) if outside.sum() > 2 else 0.0
    net = 4 * math.pi * R**2 * (Rs * rho - U * j) / Rs
    return dict(M=float(m[-1]), R_m=Rm, kappa_end=float(kap[-1]), DEC=dec, max_ham_res=float(np.quantile(hres[5:-5], 0.999)),
                deficit=deficit, mass_change_outside=float(np.trapezoid(net[outside], R[outside])) if outside.sum() > 2 else 0.0,
                max_C=float(C.max()), min_Rs2=float(Rs2.min()),
                profile=dict(R=R[::300].tolist(), rho=rho[::300].tolist(), pr=pr[::300].tolist(), pt=pt[::300].tolist(),
                             j=j[::300].tolist(), m=m[::300].tolist(), theta_plus=((Rs + U) / R)[::300].tolist(),
                             theta_minus=((-Rs + U) / R)[::300].tolist(), R3=R3[::300].tolist()))


def shoot(H, Rw, w, vamp, phantom=False):
    def kap_end(beta):
        sol, matter, Rout = data(H, Rw, w, vamp, beta, phantom)
        if sol.status == 1:      # neck event
            return None, sol, matter
        return sol.y[1, -1], sol, matter
    betas = np.concatenate([[0.0], np.geomspace(1e-3, 1e3, 61)])
    prev = None; found = None; necks = 0
    for b in betas:
        k, sol, matter = kap_end(b)
        if k is None:
            necks += 1; prev = None; continue
        if prev is not None and np.sign(k) != np.sign(prev[1]):
            try:
                bb = brentq(lambda x: (kap_end(x)[0] if kap_end(x)[0] is not None else np.nan), prev[0], b, xtol=1e-12, rtol=1e-12)
                k2, sol, matter = kap_end(bb)
                if k2 is not None:
                    found = (bb, sol, matter); break
            except Exception:
                pass
        prev = (b, k)
    return found, necks


if __name__ == "__main__":
    out = dict(experiment="E163_E164")
    import sys; sys.path.insert(0, os.path.dirname(__file__))
    out["sympy"] = sympy_identity(); print(out["sympy"], flush=True)
    H = 1.0; runs = []
    for Rw in (0.5, 1.5, 3.0, 6.0):
        for w in (0.05, 0.3, 1.0):
            for vamp in (0.05, 0.3):
                found, necks = shoot(H, Rw, w, vamp)
                row = dict(Rw=Rw, w=w, v=vamp, necks_in_scan=necks)
                if found:
                    b, sol, matter = found
                    a = analyse(sol, matter, H); a.pop("profile") if len(runs) else None
                    row.update(outcome="R-monotone solution", beta=b, **a)
                else:
                    row.update(outcome="no R-monotone time-symmetric-outside solution (neck in every shot or no sign change)")
                runs.append(row); print({k: v for k, v in row.items() if k != "profile"}, flush=True)
    out["runs"] = runs
    sols = [r for r in runs if r["outcome"].startswith("R-monotone")]
    ph = []
    for Rw in (1.5, 3.0):
        for w in (0.3, 1.0):
            found, necks = shoot(H, Rw, w, 0.3, phantom=True)
            row = dict(Rw=Rw, w=w, v=0.3, phantom=True, necks_in_scan=necks)
            if found:
                b, sol, matter = found; a = analyse(sol, matter, H); a.pop("profile")
                row.update(outcome="solution", beta=b, **a)
            else:
                row.update(outcome="none")
            ph.append(row); print(row, flush=True)
    out["phantom"] = ph
    out["verdict"] = dict(
        E164a=out["sympy"]["E164a"],
        E163a=bool(all(r["R_m"] <= 2 * r["M"] * (1 + 1e-6) and r["DEC"] for r in sols)) if sols else None,
        E163b=bool(all((r["outcome"] != "R-monotone solution") or (r["R_m"] <= 2 * r["M"] * (1 + 1e-6)) for r in runs if r["Rw"] * H >= 1.5)),
        E163c=bool(all(r["max_ham_res"] < 1e-6 for r in sols)) if sols else None,
        E163d=bool(all(abs(r["deficit"] - (r["R_m"] / 2 - r["M"])) < 1e-6 * max(1, r["R_m"]) for r in ph if r.get("outcome") == "solution" and r["R_m"] > 2 * r["M"])),
        n_solutions=len(sols), n_phantom_solutions=sum(1 for r in ph if r.get("outcome") == "solution"),
        n_phantom_Rm_gt_2M=sum(1 for r in ph if r.get("outcome") == "solution" and r["R_m"] > 2 * r["M"]))
    # POST HOC 1 (E163c failed as registered: the residual was normalised by 16 pi |rho| + 6 kappa^2 + 1e-30, which -> 0 outside the
    # wall (vacuum, kappa -> 0), so round-off was divided by ~1e-30; also np.gradient on a uniform grid). Repair: 5-point stencil on the
    # dense output, residual scaled by the global maximum of 16 pi |rho| + 6 kappa^2.
    def ham_check(sol, matter):
        Rg = np.linspace(sol.t[0] + 0.01, sol.t[-1] - 0.01, 3000); h = 1e-4
        def mu(r):
            mm, kk = sol.sol(r); return r * (1 - (1 - 2 * mm / r + (kk * r)**2)) / 2
        res, scale = [], []
        for r in Rg:
            d = (-mu(r + 2 * h) + 8 * mu(r + h) - 8 * mu(r - h) + mu(r - 2 * h)) / (12 * h)
            mm, kk = sol.sol(r); _, _, _, rho, _, _, _ = matter(r, mm, kk)
            res.append(abs(4 * d / r**2 - (16 * math.pi * rho - 6 * kk**2))); scale.append(16 * math.pi * abs(rho) + 6 * kk**2)
        return float(max(res) / max(scale))
    hc = []
    for r in runs:
        if r["outcome"].startswith("R-monotone"):
            sol, matter, _ = data(H, r["Rw"], r["w"], r["v"], r["beta"]); hc.append(dict(Rw=r["Rw"], w=r["w"], v=r["v"], ham_res_global=ham_check(sol, matter)))
    out["posthoc_hamiltonian"] = hc; print(hc)
    out["verdict"]["posthoc_E163c"] = bool(all(x["ham_res_global"] < 1e-6 for x in hc))
    # POST HOC 2 (phantom control as registered only shot beta > 0, for which a phantom wall has j < 0 and RAISES kappa: no sign change
    # was possible, so E163d was vacuous). Repair: shoot beta < 0 as well (Pi -> -Pi).
    def shoot_signed(Rw, w, vamp):
        best = None
        for sgn in (+1, -1):
            def ke(b):
                sol, matter, _ = data(H, Rw, w, vamp, sgn * b, phantom=True)
                return (None, sol, matter) if sol.status == 1 else (sol.y[1, -1], sol, matter)
            prev = None
            for b in np.concatenate([[0.0], np.geomspace(1e-3, 1e3, 61)]):
                k, sol, matter = ke(b)
                if k is None: prev = None; continue
                if prev is not None and np.sign(k) != np.sign(prev[1]):
                    try:
                        bb = brentq(lambda x: ke(x)[0] if ke(x)[0] is not None else np.nan, prev[0], b, xtol=1e-12)
                        k2, sol, matter = ke(bb)
                        if k2 is not None: return sgn * bb, sol, matter
                    except Exception: pass
                prev = (b, k)
        return None
    ph2 = []
    for Rw in (0.5, 1.5, 3.0):
        for w in (0.3, 1.0):
            for vamp in (0.3, 1.0):
                f = shoot_signed(Rw, w, vamp); row = dict(Rw=Rw, w=w, v=vamp)
                if f:
                    b, sol, matter = f; a = analyse(sol, matter, H); a.pop("profile")
                    row.update(outcome="solution", beta=b, **a)
                else:
                    row.update(outcome="none")
                ph2.append(row); print(row, flush=True)
    out["posthoc_phantom_signed"] = ph2
    viol = [r for r in ph2 if r["outcome"] == "solution" and r["R_m"] > 2 * r["M"]]
    out["verdict"]["posthoc_phantom_solutions"] = sum(1 for r in ph2 if r["outcome"] == "solution")
    out["verdict"]["posthoc_phantom_Rm_gt_2M"] = len(viol)
    out["verdict"]["posthoc_E163d_budget_identity"] = bool(all(abs(r["mass_change_outside"] - (r["M"] - r["R_m"] / 2)) < 1e-4 * max(1, r["R_m"]) for r in viol)) if viol else None
    # POST HOC 3: the identity test above used tolerance 1e-4, below the 6000-point grid resolution of R_m (m(R_m) = R_m/2 only to grid
    # accuracy) -> reported false; the THEOREM statement is the inequality deficit >= R_m/2 - M (Corollary T (ii)), checked here, and the
    # identity at 1 % (grid) tolerance.
    out["verdict"]["posthoc_E163d_inequality"] = bool(all(r["deficit"] >= (r["R_m"] / 2 - r["M"]) * (1 - 1e-3) for r in viol)) if viol else None
    out["verdict"]["posthoc_E163d_identity_grid"] = bool(all(abs(r["mass_change_outside"] - (r["M"] - r["R_m"] / 2)) < 1e-2 * max(1, abs(r["M"])) for r in viol)) if viol else None
    out["verdict"]["phantom_all_negative_ADM_mass"] = bool(all(r["M"] < 0 for r in ph2 if r["outcome"] == "solution"))
    out["verdict"]["E163c_note"] = "FAILED as registered (normalisation floor 1e-30 in vacuum + coarse gradient); post-hoc global-scale 5-point check"
    out["verdict"]["E163d_note"] = "vacuous as registered (no phantom solutions: beta sign wrong); post-hoc signed shooting"
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E163_164_thick_boundary.json"), "w"), indent=1)
