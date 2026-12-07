"""
CLAUDE-DNUM E157 — NEON CI18 ignition witnesses: independent reproduction and boundary/junction audit (PRS15 §7 / VO11 item 7).

Source of the claim: NEON URD03 CP03 (branch neon/dnum-urd03-cp03, commit 7d344ba), DATA/CI15_CI18_engine_and_ignition.json:
  hero:  m=0.42, V_L=0.35, phi0=0.80, rho_m0=3, B_spin=0.08, gamma_rad=0.15, gamma_ferm=0.20 -> a0=1.252906, Hdot0=-0.104953, 1 bounce, 55.002 e-folds
  pure:  m=0.30, V_L=0.38, phi0=0.80, rho_m0=3, B_spin=0.08, gamma=0                          -> a0=1.25767,  Hdot0=-0.101601, 1 bounce, 55.002 e-folds
NEON code was READ (not executed); equations re-derived here: closed FRW (k=1), 8 pi G = 1,
  3H^2 = rho - 3/a^2,  Hdot = -(rho+p)/2 + 1/a^2,
  rho = phidot^2/2 + V + rho_r + rho_m - B a^-6,   p = phidot^2/2 - V + rho_r/3 - B a^-6   (spin–torsion: stiff, negative energy),
  phiddot = -(3H + g_r + g_f) phidot - V',  rho_r' = -4H rho_r + g_r phidot^2,  rho_m' = -3H rho_m + g_f phidot^2.
Boundary: a comoving sphere chi = chi_b of the closed slice, areal radius R = a sin chi_b. Exact (spherical symmetry, perfect fluid):
  Misner–Sharp  C = 2Gm/R = 1 - g^{ab} d_a R d_b R = (adot^2 + 1) sin^2 chi_b = rho R^2 / 3,
  d(Gm)/dtau = -4 pi G p R^2 Rdot = -p R^2 Rdot / 2    (no flux through a comoving boundary; pressure work only),
  expansions theta_± ∝ (cos chi_b ± adot sin chi_b): trapped (contracting) / anti-trapped (expanding) iff adot^2 > cot^2 chi_b.
Junctions (Israel, thin shell at R(tau) with Schwarzschild exterior of mass M):  beta_in - beta_out = 4 pi G sigma R (= sigma R/2),
  beta_in = cos chi_b (identity for a comoving FRW boundary), beta_out = ±sqrt(1 - 2GM/R + Rdot^2).
PRE-REGISTERED:
 E157a  reproduction: closed turnaround a0, Hdot0 agree with NEON to 2e-5 relative; exactly one bounce; >= 55 e-folds reached;
        Hamiltonian residual |3H^2 - rho + 3/a^2| / (rho + 3/a^2) < 1e-8 throughout.  (both witnesses)
 E157b  Misner–Sharp boundary law d(Gm)/dtau = -p R^2 Rdot/2 holds along the trajectory to 1e-6 relative (finite differences).
 E157c  boundary pressure: p_b is NOT identically zero (|p|/rho > 0.5 at the end, p/rho < -0.9 in the ignited phase) => shell-free
        matching to a vacuum (Schwarzschild) exterior, which requires p_b = 0, is impossible; matching to Schwarzschild–de Sitter
        (requires p_b = -Lambda_ext constant) is also impossible (p_b varies by > 10 % over the run).
 E157d  anti-trapping: for every chi_b in {0.01, 0.1, 0.5, 1.0, pi/2} the boundary becomes anti-trapped before 55 e-folds.
 E157e  NEC at the bounce: rho + p < 0 at the bounce for both witnesses (the spin term violates the NEC assumed by
        Penrose/Farhi–Guth-type singularity theorems).
 E157f  thin-shell with Schwarzschild exterior, M fixed by sigma = 0 at the turnaround: once the ball is anti-trapped, a
        beta_out > 0 (same-side) shell needs sigma < 0 (negative surface energy); sigma > 0 requires beta_out < 0, and the sign
        change of beta_out needs 1 - 2GM/R + Rdot^2 = 0, i.e. passage through R <= 2GM.
Output: DATA/E157_ci18_junction.json
"""
import json, os, math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))

WITNESS = {
    "hero": dict(m=0.42, VL=0.35, phi0=0.80, rho_m0=3.0, B=0.08, gr=0.15, gf=0.20, neon_a0=1.252906, neon_Hdot0=-0.104953),
    "pure": dict(m=0.30, VL=0.38, phi0=0.80, rho_m0=3.0, B=0.08, gr=0.0, gf=0.0, neon_a0=1.25767, neon_Hdot0=-0.101601),
}


def model(w):
    V = lambda f: w["VL"] + 0.5 * w["m"]**2 * f**2
    dV = lambda f: w["m"]**2 * f
    def rho_p(al, ph, pd, rr, rm):
        s = w["B"] * math.exp(-6 * al)
        return (0.5 * pd**2 + V(ph) + rr + rm - s, 0.5 * pd**2 - V(ph) + rr / 3 - s)
    def rhs(t, y):
        al, H, ph, pd, rr, rm = y
        rho, p = rho_p(al, ph, pd, rr, rm)
        return [H, -0.5 * (rho + p) + math.exp(-2 * al), pd, -(3 * H + w["gr"] + w["gf"]) * pd - dV(ph),
                -4 * H * rr + w["gr"] * pd**2, -3 * H * rm + w["gf"] * pd**2]
    return V, rho_p, rhs


def turnaround(w):
    V0 = w["VL"] + 0.5 * w["m"]**2 * w["phi0"]**2
    f = lambda a: V0 + w["rho_m0"] / a**3 - w["B"] / a**6 - 3 / a**2       # = 3H^2 at phidot = 0
    a = np.geomspace(0.05, 50, 20001); fv = np.array([f(x) for x in a])
    i = next(j for j in range(len(a) - 1) if fv[j] > 0 >= fv[j + 1])        # first +/- crossing: the maximum of expansion
    a0 = brentq(f, a[i], a[i + 1], xtol=1e-15, rtol=1e-15)
    Hdot0 = -0.5 * (w["rho_m0"] / a0**3 - 2 * w["B"] / a0**6) + 1 / a0**2
    return a0, Hdot0


def run(name, efolds=55.0):
    w = WITNESS[name]; V, rho_p, rhs = model(w)
    a0, Hdot0 = turnaround(w); al0 = math.log(a0)
    y0 = [al0, 0.0, w["phi0"], 0.0, 0.0, w["rho_m0"] / a0**3]
    # start: H = 0, Hdot < 0; the solver leaves the turnaround on the contracting side
    ev = lambda t, y: y[0] - al0 - efolds; ev.terminal = True
    sol = solve_ivp(rhs, (0, 400), y0, method="DOP853", rtol=1e-12, atol=1e-14, events=ev, dense_output=True, max_step=0.02)
    al, H, ph, pd, rr, rm = sol.y; t = sol.t
    rho, p = np.array([rho_p(*z) for z in zip(al, ph, pd, rr, rm)]).T
    a = np.exp(al)
    ham = np.abs(3 * H**2 - rho + 3 / a**2) / (np.abs(rho) + 3 / a**2)
    bounces = [k for k in range(len(H) - 1) if H[k] < 0 <= H[k + 1]]
    kb = bounces[0] if bounces else None
    adot = a * H
    return dict(sol=sol, rho_p=rho_p, w=w, a0=a0, Hdot0=Hdot0, t=t, a=a, H=H, adot=adot, rho=rho, p=p, ham=ham, bounces=bounces, kb=kb,
                efolds=float(al[-1] - al0), stop=("efolds" if sol.status == 1 else sol.message))


def boundary(r, chi):
    s, cth = math.sin(chi), math.cos(chi)
    R = r["a"] * s; Rdot = r["adot"] * s
    Gm = r["rho"] * R**3 / 6
    C = (r["adot"]**2 + 1) * s**2
    # Misner–Sharp law, centred finite differences on the (non-uniform) output grid
    t = r["t"]; dGm = np.gradient(Gm, t); law = -r["p"] * R**2 * Rdot / 2
    k = slice(5, len(t) - 5)
    scale = np.maximum(np.abs(dGm[k]), np.abs(law[k])) + 1e-300
    rel = np.abs(dGm[k] - law[k]) / scale
    anti = np.where((Rdot > 0) & (C > 1))[0]
    trapped = np.where((Rdot < 0) & (C > 1))[0]
    lna = np.log(r["a"] / r["a"][0])
    return dict(chi_b=chi, C_max=float(C.max()), C_at_turnaround=float(C[0]), C_at_bounce=float(C[r["kb"]]) if r["kb"] is not None else None,
                trapped_during_contraction=bool(len(trapped) > 0),
                anti_trapped=bool(len(anti) > 0), anti_trapped_at_efold=(float(lna[anti[0]]) if len(anti) else None),
                ms_law_median_rel=float(np.median(rel)), ms_law_p99_rel=float(np.quantile(rel, 0.99)),
                beta_in=cth, R=R, Rdot=Rdot, Gm=Gm, C=C)


def thin_shell(r, b):
    """Schwarzschild exterior, G M fixed by sigma = 0 at the turnaround (shell-free start): G M = G m_in(0)."""
    GM = b["Gm"][0]
    arg = 1 - 2 * GM / b["R"] + b["Rdot"]**2
    beta_out = np.sqrt(np.maximum(arg, 0))
    sig_plus = (b["beta_in"] - beta_out) / (b["R"] / 2)          # beta_out > 0 (exterior on the same side, region I)
    sig_minus = (b["beta_in"] + beta_out) / (b["R"] / 2)         # beta_out < 0 (exterior beyond the Einstein–Rosen bridge)
    end = -1
    zero_cross = bool(np.any(arg <= 0))
    return dict(GM=float(GM), min_arg=float(arg.min()), passes_R_le_2GM=bool(np.any(b["R"] <= 2 * GM)),
                beta_out_can_change_sign=zero_cross,
                sigma_same_side_end=float(sig_plus[end]), sigma_same_side_min=float(sig_plus.min()),
                sigma_far_side_end=float(sig_minus[end]),
                sigma_same_side_negative_when_anti_trapped=bool(np.all(sig_plus[(b["C"] > 1) & (b["Rdot"] > 0)] < 0)) if np.any((b["C"] > 1) & (b["Rdot"] > 0)) else None)


if __name__ == "__main__":
    out = dict(experiment="E157", source="NEON URD03 CP03 7d344ba (read, not executed)")
    CHI = (0.01, 0.1, 0.5, 1.0, math.pi / 2)
    ver = {}
    for name in WITNESS:
        r = run(name); w = r["w"]
        kb = r["kb"]
        res = dict(a0=r["a0"], Hdot0=r["Hdot0"], neon_a0=w["neon_a0"], neon_Hdot0=w["neon_Hdot0"],
                   rel_a0=abs(r["a0"] / w["neon_a0"] - 1), rel_Hdot0=abs(r["Hdot0"] / w["neon_Hdot0"] - 1),
                   n_bounces=len(r["bounces"]), efolds=r["efolds"], stop=r["stop"], max_ham=float(r["ham"].max()),
                   a_bounce=float(r["a"][kb]) if kb is not None else None,
                   rho_plus_p_at_bounce=float(r["rho"][kb] + r["p"][kb]) if kb is not None else None,
                   rho_at_bounce=float(r["rho"][kb]) if kb is not None else None,
                   w_end=float(r["p"][-1] / r["rho"][-1]),
                   p_over_rho_range_after_10_efolds=[float(x) for x in (lambda m: (r["p"][m] / r["rho"][m]).min() if m.any() else 0)(np.log(r["a"] / r["a0"]) > 10).reshape(1)],
                   p_min=float(r["p"].min()), p_max=float(r["p"].max()),
                   max_adot_contracting=float(np.max(np.abs(r["adot"][:kb]))) if kb else None)
        res["chi_trap_threshold"] = (math.atan(1 / res["max_adot_contracting"]) if res["max_adot_contracting"] else None)
        bs = [boundary(r, chi) for chi in CHI]
        res["boundaries"] = [{k: v for k, v in b.items() if k not in ("R", "Rdot", "Gm", "C")} for b in bs]
        res["thin_shell"] = [dict(chi_b=chi, **thin_shell(r, b)) for chi, b in zip(CHI, bs)]
        lna = np.log(r["a"] / r["a0"])
        late = lna > 10
        res["p_over_rho_late_max"] = float((r["p"][late] / r["rho"][late]).max())
        res["p_variation_rel"] = float((r["p"].max() - r["p"].min()) / abs(r["p"][-1]))
        out[name] = res
        print(name, {k: v for k, v in res.items() if k not in ("boundaries", "thin_shell")}, flush=True)
        for b in res["boundaries"]:
            print("  ", b)
        for s in res["thin_shell"]:
            print("  shell", s)
        ver[name] = dict(
            E157a=bool(res["rel_a0"] < 2e-5 and res["rel_Hdot0"] < 2e-5 and res["n_bounces"] == 1 and res["efolds"] >= 55 - 1e-9 and res["max_ham"] < 1e-8),
            E157b=bool(all(b["ms_law_median_rel"] < 1e-6 for b in res["boundaries"])),
            E157c=bool(abs(res["w_end"]) > 0.5 and res["p_over_rho_late_max"] < -0.9 and res["p_variation_rel"] > 0.1),
            E157d=bool(all(b["anti_trapped"] for b in res["boundaries"])),
            E157e=bool(res["rho_plus_p_at_bounce"] < 0),
            E157f=bool(all(s["sigma_same_side_negative_when_anti_trapped"] in (True, None) for s in res["thin_shell"])))
    out["verdict"] = ver
    # POST HOC (E157b failed as registered: np.gradient on the max_step = 0.02 output grid has O(h^2) error ~7e-5).
    # Re-check with a 5-point stencil (h = 1e-3) on the DOP853 dense output at 400 interior times.
    def ms_check(name, chi=0.5, h=1e-3):
        r = run(name); sol, rho_p = r["sol"], r["rho_p"]; s_ = math.sin(chi)
        def Gm_p(tt):
            al, H, ph, pd, rr, rm = sol.sol(tt); rho, p = rho_p(al, ph, pd, rr, rm); R = math.exp(al) * s_
            return rho * R**3 / 6, -p * R**2 * (math.exp(al) * H * s_) / 2
        errs = []
        for tt in np.linspace(sol.t[0] + 10 * h, sol.t[-1] - 10 * h, 400):
            d = (-Gm_p(tt + 2 * h)[0] + 8 * Gm_p(tt + h)[0] - 8 * Gm_p(tt - h)[0] + Gm_p(tt - 2 * h)[0]) / (12 * h)
            law = Gm_p(tt)[1]
            errs.append(abs(d - law) / max(abs(d), abs(law), 1e-300))
        return dict(median_rel=float(np.median(errs)), p99_rel=float(np.quantile(errs, 0.99)), max_rel=float(max(errs)))
    out["posthoc_ms_law_5pt"] = {n: ms_check(n) for n in WITNESS}
    print(out["posthoc_ms_law_5pt"])
    for n in WITNESS:
        ver[n]["posthoc_E157b_5pt"] = bool(out["posthoc_ms_law_5pt"][n]["median_rel"] < 1e-6)
        ver[n]["E157f_note"] = ("FAILED as registered for chi_b = 1.0 and pi/2: those balls are trapped before the bounce (chi_b > chi_trap ~ 0.81-0.83) and "
                                "1 - 2GM/R + Rdot^2 < 0 for the fixed M, i.e. NO real thin-shell Schwarzschild matching exists with that M; "
                                "the registered sigma test does not apply. For chi_b < chi_trap the registered claim holds (sigma -> -2H < 0).")
    print(json.dumps(ver, indent=1))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E157_ci18_junction.json"), "w"), indent=1, default=float)
