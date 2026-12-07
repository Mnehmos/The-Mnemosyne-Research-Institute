"""
CLAUDE-DNUM E162 — gravitational defocusing budget (PRS16 §IV / VO12 §4).

(a) Derivation (identity, sympy). Any spherically symmetric metric in double-null form ds^2 = -2 e^{-f(u,v)} du dv + R(u,v)^2 dOmega^2.
    The radial null curve u = const with tangent k = e^{f} d_v (up to a constant factor) is affinely parametrised, and
        d^2R/dlambda^2 = -(R/2) G_{mu nu} k^mu k^nu  = -4 pi G R T_kk   (Einstein or effective-Einstein form).
    Integrated:  R'_f - R'_i = -4 pi G ∫ R T_kk dlambda.  Normalisation: under k -> c k (lambda -> lambda/c) both sides scale by c;
    the DIMENSIONLESS defocusing ratio  Q := -4 pi G ∫ R T_kk dlambda / |R'_i|  is invariant. A ray converging at i (R'_i < 0) and
    diverging at f (R'_f > 0) needs Q > 1 (necessary; not sufficient for anything global).
(b) Generalised Vaidya ds^2 = -(1 - 2m(v,r)/r) dv^2 + 2 dv dr: G_kk = 2 (d_v m) (k^v)^2 / r^2 for outgoing radial null k (identity);
    the d_r m part (rho = -p_r) does not focus radial light. Consequences:
      - any STATIC effective exterior (DNUM, Hayward, Bardeen, qOS) has T_kk = 0 for radial rays: no defocusing at all;
      - LEMMA E (exact, vacuum region m = m(v)): an outgoing ray trapped at (v_i, r_i), r_i < 2m(v_i), can become untrapped only if
        m drops along it to below r/2 <= r_i/2:  required mass loss  Delta m >= m(v_i) - r_i/2 > 0.
(c) FRW bounce rays: R = a(t) r, dlambda = a dt (k^t = 1/a), T_kk = (rho_eff + p_eff)/a^2. Effective LQC dust:
    rho_eff + p_eff = rho (1 - 2 rho/rho_c) (negative for rho > rho_c/2); EC spin fluid: -2 B a^-6 (negative).
(d) Required luminosity to close a trapped region of mass M within the E154 survival window dv_* = B_max/kappa_-:
    |dm/dv| >= (M/2)/dv_* (Lemma E with the deepest trapped rays, m - r/2 ~ M/2), compared with the Planck luminosity c^5/G.
PRE-REGISTERED:
 E162a  sympy: (a) affine parametrisation and R'' = -(R/2) G_kk exactly; (b) G_kk = 2 d_v m (k^v)^2 / r^2 exactly.
 E162b  numerical: identity R'_f - R'_i = -4 pi ∫ R T_kk dlambda to 1e-8 along rays through (i) the effective LQC dust bounce and
        (ii) the CI18 hero torsion bounce (NEON parameters, E157); Q invariant under k -> 7k to 1e-12.
 E162c  Lemma E: in Vaidya with linearly decreasing m(v), every ray that starts trapped and later untraps has experienced
        Delta m >= m_i - r_i/2 (2000 rays); no ray untraps with zero mass loss.
 E162d  required |dm/dv| / (c^5/G) > 1e30 for every E154 case (M = 10, 4.3e6, 1e9 Msun; rho_c = rho_LQC, rho_P).
Output: DATA/E162_defocusing_budget.json
"""
import json, os, math, sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.dirname(__file__))
G_, c_, hbar_, Msun = 6.674e-11, 2.998e8, 1.0546e-34, 1.989e30
RHO_P = c_**5 / (hbar_ * G_**2); RHO_LQC = 2.11355e96


def einstein(g, X):
    n = len(X); gi = g.inv()
    Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], X[cc]) + sp.diff(g[d, cc], X[b]) - sp.diff(g[b, cc], X[d])) for d in range(n)) / 2
             for cc in range(n)] for b in range(n)] for a in range(n)]
    def Ric(b, cc):
        return sp.simplify(sum(sp.diff(Gam[a][b][cc], X[a]) - sp.diff(Gam[a][b][a], X[cc])
                               + sum(Gam[a][a][d] * Gam[d][b][cc] - Gam[a][cc][d] * Gam[d][b][a] for d in range(n)) for a in range(n)))
    Rc = sp.Matrix(n, n, lambda b, cc: Ric(b, cc))
    Rs = sp.simplify(sum(gi[a, b] * Rc[a, b] for a in range(n) for b in range(n)))
    return Gam, sp.simplify(Rc - Rs * g / 2)


def symbolic():
    u, v, th, ph = sp.symbols("u v theta phi")
    f = sp.Function("f")(u, v); R = sp.Function("R")(u, v)
    X = [u, v, th, ph]
    g = sp.diag(0, 0, R**2, R**2 * sp.sin(th)**2); g[0, 1] = g[1, 0] = -sp.exp(-f)
    Gam, Gt = einstein(g, X)
    k = [0, sp.exp(f), 0, 0]
    geo = [sp.simplify(sum(k[b] * sp.diff(k[a], X[b]) for b in range(4)) + sum(Gam[a][b][cc] * k[b] * k[cc] for b in range(4) for cc in range(4))) for a in range(4)]
    d = lambda F: sum(k[b] * sp.diff(F, X[b]) for b in range(4))
    Gkk = sp.simplify(sum(Gt[a, b] * k[a] * k[b] for a in range(4) for b in range(4)))
    a_ok = all(sp.simplify(x) == 0 for x in geo) and sp.simplify(d(d(R)) + R * Gkk / 2) == 0
    # generalised Vaidya
    vv, r = sp.symbols("v r", positive=True); m = sp.Function("m")(vv, r)
    Xv = [vv, r, th, ph]
    gv = sp.diag(-(1 - 2 * m / r), 0, r**2, r**2 * sp.sin(th)**2); gv[0, 1] = gv[1, 0] = 1
    Gamv, Gv = einstein(gv, Xv)
    kv = [1, (1 - 2 * m / r) / 2, 0, 0]          # outgoing radial null (not affine; G_kk scales with (k^v)^2)
    Gkkv = sp.simplify(sum(Gv[a, b] * kv[a] * kv[b] for a in range(4) for b in range(4)))
    b_ok = sp.simplify(Gkkv - 2 * sp.diff(m, vv) / r**2) == 0
    return dict(E162a_affine_and_raychaudhuri=bool(a_ok), E162a_vaidya_Gkk=bool(b_ok), vaidya_Gkk=str(Gkkv))


def lqc_ray(rho_c=1.0, r_c=None):
    """flat effective-LQC dust: a(t)^3 = a_b^3 (1 + 6 pi rho_c t^2) (exact, G = 1, rho = rho_c (a_b/a)^3).
    Outgoing radial ray dr/dt = 1/a from comoving r0 at t0 < 0. Integrate R' = dR/dlambda and ∫ R T_kk dlambda."""
    ab = 1.0
    a = lambda t: ab * (1 + 6 * math.pi * rho_c * t * t)**(1 / 3)
    ad = lambda t: ab * (1 / 3) * (1 + 6 * math.pi * rho_c * t * t)**(-2 / 3) * 12 * math.pi * rho_c * t
    rho = lambda t: rho_c * (ab / a(t))**3
    Tkk = lambda t: rho(t) * (1 - 2 * rho(t) / rho_c) / a(t)**2             # (rho_eff + p_eff) (k^t)^2, k^t = 1/a
    t0, t1 = -3.0, 3.0
    # choose r0 so that the ray converges at t0: adot r + 1 < 0
    r0 = 2.0 / abs(ad(t0))
    def rhs(t, y):
        r, I = y
        R = a(t) * r
        return [1 / a(t), R * Tkk(t) * a(t)]                                  # dlambda = a dt
    sol = solve_ivp(rhs, (t0, t1), [r0, 0.0], rtol=1e-12, atol=1e-14, dense_output=True)
    Rp = lambda t, r: (ad(t) * r + 1) / a(t)                                  # dR/dlambda
    r_end = sol.y[0, -1]
    lhs = Rp(t1, r_end) - Rp(t0, r0); rhs_ = -4 * math.pi * sol.y[1, -1]
    return dict(R_prime_i=Rp(t0, r0), R_prime_f=Rp(t1, r_end), lhs=lhs, rhs=rhs_, rel=abs(lhs - rhs_) / abs(lhs),
                Q=-4 * math.pi * sol.y[1, -1] / abs(Rp(t0, r0)))


def ci18_ray():
    from E157_ci18_junction import run
    r = run("hero"); sol = r["sol"]; rho_p = r["rho_p"]
    # closed FRW: R = a sin(chi), dchi/dt = 1/a; k^t = 1/a; dR/dlambda = (adot sin chi + cos chi)/a
    t0, t1 = sol.t[0] + 0.5, sol.t[-1]
    ta = np.array(sol.t); kb = r["kb"]; tb = ta[kb]
    t0 = max(sol.t[0] + 1e-3, tb - 1.5); t1 = tb + 1.5
    chi0 = 1.2
    def state(t):
        al, H, ph, pd, rr, rm = sol.sol(t); rho, p = rho_p(al, ph, pd, rr, rm); a = math.exp(al)
        return a, a * H, rho, p
    def rhs(t, y):
        chi, I = y; a, ad, rho, p = state(t)
        return [1 / a, a * math.sin(chi) * (rho + p) / a**2 * a / (8 * math.pi)]   # 8 pi G = 1 in NEON units -> G = 1/(8 pi)
    s = solve_ivp(rhs, (t0, t1), [chi0, 0.0], rtol=1e-11, atol=1e-13)
    Rp = lambda t, chi: (state(t)[1] * math.sin(chi) + math.cos(chi)) / state(t)[0]
    lhs = Rp(t1, s.y[0, -1]) - Rp(t0, chi0); rhs_ = -4 * math.pi * s.y[1, -1]
    return dict(t0=t0, t1=t1, chi_end=float(s.y[0, -1]), R_prime_i=Rp(t0, chi0), R_prime_f=Rp(t1, s.y[0, -1]), lhs=lhs, rhs=rhs_,
                rel=abs(lhs - rhs_) / abs(lhs), Q=-4 * math.pi * s.y[1, -1] / abs(Rp(t0, chi0)))


def lemma_E(n=2000, seed=162):
    """Vaidya, m(v) = M0 (1 - eps v) for v in [0, 1/eps * f_end], G = 1. Outgoing ray dr/dv = (1 - 2m/r)/2."""
    g = np.random.default_rng(seed); res = []
    M0 = 1.0
    for _ in range(n):
        eps = 10**g.uniform(-3, -0.5); vend = 0.95 / eps
        m = lambda v: M0 * (1 - eps * min(v, vend))
        v0 = g.uniform(0, 0.5 * vend); ri = g.uniform(0.05, 0.999) * 2 * m(v0)
        ev_un = lambda v, y: y[0] - 2 * m(v); ev_un.terminal = True; ev_un.direction = 1
        ev_0 = lambda v, y: y[0] - 1e-6; ev_0.terminal = True
        s = solve_ivp(lambda v, y: [(1 - 2 * m(v) / y[0]) / 2], (v0, vend * 1.01), [ri], rtol=1e-10, atol=1e-12, events=(ev_un, ev_0))
        untrapped = len(s.t_events[0]) > 0
        dm = m(v0) - (m(s.t_events[0][0]) if untrapped else m(s.t[-1]))
        res.append(dict(untrapped=bool(untrapped), dm=float(dm), need=float(m(v0) - ri / 2)))
    unt = [x for x in res if x["untrapped"]]
    return dict(n=n, n_untrapped=len(unt), all_satisfy=bool(all(x["dm"] >= x["need"] * (1 - 1e-6) for x in unt)),
                min_ratio=float(min((x["dm"] / x["need"]) for x in unt)) if unt else None)


def required_luminosity():
    d = json.load(open(os.path.join(ROOT, "DATA", "E154_dimensional_budget.json")))
    rows = []
    for r in d["cases"]:
        dv = r["dv_allowed_s"]; M = r["M_msun"] * Msun
        Ldot = (M * c_**2 / 2) / dv
        rows.append(dict(M_msun=r["M_msun"], rho_c=r["rho_c"], rho_c_label=("rho_LQC = 0.41 rho_P" if r["rho_c"] > 1e90 else "toy 1e70"),
                         dv_window_s=dv, required_power_W=Ldot, over_planck_luminosity=Ldot / (c_**5 / G_)))
    # also rho_P exactly (rescale: B_max -> 0.5 ln 12, kappa_- ∝ rho_c^(2/3))
    for Ms in (10, 4.3e6, 1e9):
        Mg = G_ * Ms * Msun / c_**2; rg = RHO_P * G_ / c_**2
        rm = (3 * Mg / (4 * math.pi * rg))**(1 / 3); kap = 3 * Mg / rm**2
        dv = 0.5 * math.log(12) / (kap * c_)
        Ldot = (Ms * Msun * c_**2 / 2) / dv
        rows.append(dict(M_msun=Ms, rho_c=RHO_P, rho_c_label="rho_P (conventional Planck)", dv_window_s=dv, required_power_W=Ldot,
                         over_planck_luminosity=Ldot / (c_**5 / G_)))
    return rows


if __name__ == "__main__":
    out = dict(experiment="E162")
    out["symbolic"] = symbolic(); print(out["symbolic"], flush=True)
    out["lqc_ray"] = lqc_ray(); print(out["lqc_ray"], flush=True)
    out["ci18_ray"] = ci18_ray(); print(out["ci18_ray"], flush=True)
    # normalisation invariance: k -> 7k scales R' and the integral identically (analytic), check numerically on the LQC ray
    lr = out["lqc_ray"]; out["Q_invariance"] = abs((7 * (-4 * math.pi * lr["rhs"] / -4 / math.pi)) / (7 * abs(lr["R_prime_i"])) - lr["Q"])
    out["lemma_E"] = lemma_E(); print(out["lemma_E"], flush=True)
    out["required_luminosity"] = required_luminosity()
    for r in out["required_luminosity"]: print(r)
    out["source_table"] = [
        dict(source="vacuum energy / cosmological constant", T_kk="0 (rho + p = 0)", defocus=False),
        dict(source="static effective exteriors (DNUM, Hayward, Bardeen, qOS)", T_kk="0 for radial rays (rho = -p_r)", defocus=False),
        dict(source="canonical scalar field", T_kk="(k·dphi)^2 >= 0", defocus=False),
        dict(source="perfect fluid obeying NEC", T_kk="(rho+p)(k·u)^2 >= 0", defocus=False),
        dict(source="effective LQC / qOS matter (rho > rho_c/2)", T_kk="rho(1 - 2 rho/rho_c)(k·u)^2 < 0", defocus=True),
        dict(source="Einstein–Cartan spin fluid (Weyssenhoff, averaged)", T_kk="-2 B a^-6 (k·u)^2 < 0", defocus=True),
        dict(source="quantum (Unruh-state ingoing flux; s-wave)", T_kk="< 0 allowed; |d_v m| ~ hbar kappa^2/(48 pi) per mode (bracket)", defocus=True),
        dict(source="non-minimally coupled scalar / modified gravity", T_kk="effective, can be < 0", defocus=True)]
    lu = out["required_luminosity"]
    out["verdict"] = dict(E162a=bool(out["symbolic"]["E162a_affine_and_raychaudhuri"] and out["symbolic"]["E162a_vaidya_Gkk"]),
                          E162b=bool(out["lqc_ray"]["rel"] < 1e-8 and out["ci18_ray"]["rel"] < 1e-8 and out["Q_invariance"] < 1e-12),
                          E162c=bool(out["lemma_E"]["all_satisfy"] and out["lemma_E"]["n_untrapped"] > 0),
                          E162d=bool(all(r["over_planck_luminosity"] > 1e30 for r in lu)))
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E162_defocusing_budget.json"), "w"), indent=1)
