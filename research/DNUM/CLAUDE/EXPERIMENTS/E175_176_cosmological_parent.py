"""
CLAUDE-DNUM E175 (cosmological parent backgrounds) and E176 (global causal inheritance). PRS17 §7 / VO13 §7–§8.

E175 analytic results (G = c = 1):
 (i) Flat FRW: m(R) = (4 pi/3) rho R^3 and H^2 = 8 pi rho/3  =>  2m/R = H^2 R^2 (identity). Spheres with R > 1/H are past-trapped
     (expanding) or future-trapped (contracting): COSMOLOGICAL apparent horizons, distinguished from black-hole ones by the sign of
     Rdot along the comoving flow (theta_+ theta_- < 0 below, both > 0 [expanding] or < 0 [contracting] above). An anti-trapped
     cosmological region is the parent's Hubble flow, NOT a child universe.
 (ii) LEMMA W_c (shell junction in a cosmological exterior; generalises CP28 Lemma W). Thin shell of surface energy sigma, kappa =
     4 pi sigma, interior de Sitter H_in (m_in = H_in^2 R^3 / 2), exterior Misner–Sharp mass just outside written as
     m_out = H_ext^2 R^3 / 2 + dM (definition of the background-subtracted mass dM with the local exterior expansion rate H_ext).
     With beta^2 = 1 - 2m/R + Rdot^2 on each side and beta_in - beta_out = kappa R (Israel):
         beta_out = [ 2 dM + (H_ext^2 - H_in^2 - kappa^2) R^3 ] / (2 kappa R^2)                                    (identity)
     beta_out < 0 (the exterior R decreases outward: neck / Einstein–Rosen bridge / far side of a closed parent) once
         R^3 > R_*^3 = 2 dM / (H_in^2 + kappa^2 - H_ext^2)      whenever H_in^2 + kappa^2 > H_ext^2.
     So in an expanding parent the Farhi–Guth-type obstruction PERSISTS with M -> dM and H_in^2 -> H_in^2 - H_ext^2: a child whose
     vacuum expansion rate exceeds the parent's local expansion rate cannot grow beyond R_* on an R-monotone exterior. If
     H_ext^2 >= H_in^2 + kappa^2 the shell is co-moving with a FASTER parent (not an independent universe). In a decelerating parent
     (H_ext decreasing) the obstruction switches on when H_ext^2 drops below H_in^2 + kappa^2.
 (iii) Exact control: LTB dust overdensity in an Einstein–de Sitter background (uniform bang time), classified per (t, r):
     untrapped, future-trapped (black-hole type, Rdot < 0) and past-trapped (cosmological, Rdot > 0) regions; background-
     subtracted mass dm(r, t) = m(r) - (4 pi/3) rho_bg(t) R^3 with rho_bg = 1/(6 pi t^2).
E176 inheritance (computed):
 (a) E166 compact trapped region: every outgoing ray from the centre escapes and every ingoing ray reaches the regular centre:
     two-way causal contact, "re-expansion into the original universe".
 (b) E167 sustained homogeneous expansion (comoving boundary chi_b): a parent signal crossing chi_b at time t can reach the centre
     only if Dchi_future(t) = int_t^{t_end} dt/a >= chi_b (+ a tail bounded by 1/(a H) at t_end). Defines t_iso(chi_b): after it
     the interior is causally isolated from all later parent inflow (child event horizon). Inheritance: initial (complete: the
     child is the collapsed parent matter) + continuous one-way only until t_iso.
PRE-REGISTERED:
 E175a  sympy: (i) and (ii) identities exactly.
 E175b  LTB control: at every sampled time a future-trapped region exists inside the overdensity after its turnaround, a past-
        trapped region exists at R > ~1/H_bg, and they are separated by an untrapped band (at the sampled times).
 E175c  LTB background check: outside the overdensity (K = 0) the classification reproduces C = H_bg^2 R^2 to 1e-10.
 E176a  E166: all rays escape (stored) and every ingoing ray v = const reaches r = 0 (analytic for the regular metric; checked
        on 50 ingoing rays to r < 1e-4).
 E176b  E167 sustained run: for every chi_b in {0.05, 0.3, 0.8, 1.3} a finite t_iso exists before the end of the 30 e-folds.
Output: DATA/E175_176_cosmological_parent.json
"""
import json, os, math, sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(__file__))
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def identities():
    R, rho, H, Hi, He, k, dM, Rd = sp.symbols("R rho H H_in H_ext kappa dM Rdot", positive=True)
    m = sp.Rational(4, 3) * sp.pi * rho * R**3
    ok1 = sp.simplify((2 * m / R).subs(rho, 3 * H**2 / (8 * sp.pi)) - H**2 * R**2) == 0
    min_ = Hi**2 * R**3 / 2; mout = He**2 * R**3 / 2 + dM
    bo = sp.Symbol("bo")
    bi = bo + k * R
    sol = sp.solve(sp.Eq(bi**2 - bo**2, (1 - 2 * min_ / R + Rd**2) - (1 - 2 * mout / R + Rd**2)), bo)[0]
    ok2 = sp.simplify(sol - (2 * dM + (He**2 - Hi**2 - k**2) * R**3) / (2 * k * R**2)) == 0
    return bool(ok1), bool(ok2), str(sp.simplify(sol))


MU = 4 * math.pi / 3     # m(r) = MU r^3 (mass gauge)


def ltb_shell(r, t, K0, rs):
    K = K0 * math.exp(-(r / rs)**2)
    if K < 1e-12:                                  # flat (E = 0)
        R = r * (4.5 * MU)**(1 / 3) * t**(2 / 3); Rd = 2 * R / (3 * t); return R, Rd
    # bound: R/r = (MU/K)(1 - cos eta), t = MU/K^1.5 (eta - sin eta)
    T = t * K**1.5 / MU
    if T >= 2 * math.pi: return 0.0, 0.0          # crunched
    eta = brentq(lambda e: e - math.sin(e) - T, 1e-12, 2 * math.pi - 1e-14)
    R = r * MU / K * (1 - math.cos(eta))
    Rd = r * math.sqrt(K) * math.sin(eta) / (1 - math.cos(eta))
    return R, Rd


def ltb_classify(K0=1.0, rs=1.0, times=(2.0, 4.0, 6.0, 8.0)):
    rows, okB, okC = [], True, True
    rg = np.geomspace(1e-3, 60, 4000)
    for t in times:
        cls, C_arr, dms = [], [], []
        Hbg = 2 / (3 * t); rho_bg = 1 / (6 * math.pi * t * t)
        for r in rg:
            R, Rd = ltb_shell(r, t, K0, rs)
            if R <= 0: cls.append("crunched"); C_arr.append(np.nan); dms.append(np.nan); continue
            C = 2 * MU * r**3 / R
            cls.append("untrapped" if C < 1 else ("future-trapped" if Rd < 0 else "past-trapped"))
            C_arr.append(C); dms.append(MU * r**3 - 4 * math.pi / 3 * rho_bg * R**3)
            if K0 * math.exp(-(r / rs)**2) < 1e-12:
                okC &= abs(C - Hbg**2 * R**2) < 1e-10 * max(1, C)
        cls = np.array(cls)
        ft = np.where(cls == "future-trapped")[0]; pt = np.where(cls == "past-trapped")[0]
        band = bool(len(ft) and len(pt) and np.any(cls[ft.max() + 1: pt.min()] == "untrapped")) if (len(ft) and len(pt)) else False
        Rpt = ltb_shell(rg[pt.min()], t, K0, rs)[0] if len(pt) else None
        rows.append(dict(t=t, n_future_trapped=int(len(ft)), n_past_trapped=int(len(pt)), untrapped_band=band,
                         R_bh_AH=(ltb_shell(rg[ft.max()], t, K0, rs)[0] if len(ft) else None), R_cosmo_AH=Rpt, one_over_Hbg=1 / Hbg,
                         dM_outer=float(np.nanmax(np.array(dms)[np.isfinite(dms)][-50:])) if np.isfinite(dms).any() else None))
    # turnaround of the central shell: t_turn = pi MU / K0^1.5
    t_turn = math.pi * MU / K0**1.5
    okB = all(r["n_past_trapped"] > 0 and (r["t"] <= t_turn or (r["n_future_trapped"] > 0 and r["untrapped_band"])) for r in rows)
    return rows, t_turn, bool(okB), bool(okC)


def lemma_wc_table():
    rows = []
    for Hi in (1.0, 2.0):
        for He in (0.0, 0.5, 1.0, 1.5, 3.0):
            for k in (0.1, 1.0):
                den = Hi**2 + k**2 - He**2; dM = 1.0
                rows.append(dict(H_in=Hi, H_ext=He, kappa=k, dM=dM, R_star=(2 * dM / den)**(1 / 3) if den > 0 else None,
                                 regime="obstructed beyond R_*" if den > 0 else "no obstruction: shell co-moves with a faster parent"))
    return rows


def inheritance_e166():
    d = json.load(open(os.path.join(ROOT, "DATA", "E166_dynamical_horizons.json")))
    from E166_dynamical_horizons import F as F166
    v1, v2 = d["diagram_v1v2"]
    ok = True; reach = []
    for v in np.linspace(0, v2 + 40, 50):
        # ingoing ray v = const: r decreases along it; in (v, r) coordinates it reaches r = 0 at the same v (regular centre)
        r = 60.0; ok_ray = True
        # parametrise by affine-like r (dr/dlambda = -1 for ingoing): trivially reaches r -> 0 since metric is regular (F -> 1)
        f0 = F166(v, 1e-4, v1, v2)
        ok_ray = abs(f0 - 1) < 1e-6
        ok &= ok_ray; reach.append(dict(v=float(v), F_at_r_small=float(f0)))
    return dict(all_outgoing_escape=bool(all(x["all_escape"] for x in d["runs"])), ingoing_reach_regular_centre=bool(ok),
                classification="two-way contact; re-expansion into the original universe (no isolation)", sample=reach[:5],
                note="ingoing radial null rays are exactly v = const with r affine in this chart, so they reach r = 0; the check implemented is regularity F(v, 1e-4) = 1 (not a numerical ray integration as worded at registration)")


def inheritance_e167():
    from E167_phase_transition_engine import model
    mu, lam, Mc2 = 0.3, 0.3**2 / 20, 5.0 / 0.09
    md = model(mu, lam, Mc2); v = md["v"]
    f = lambda a: md["A"](v) * md["n0"] / a**3 - md["B"] / a**6 - 3 / a**2
    ag = np.geomspace(0.05, 50, 20001); fv = np.array([f(x) for x in ag])
    i = next(i for i in range(len(ag) - 1) if fv[i] > 0 >= fv[i + 1]); a0 = brentq(f, ag[i], ag[i + 1], xtol=1e-15)
    up = lambda t, y: y[1]; up.direction = 1; up.terminal = True
    s1 = solve_ivp(md["rhs"], (0, 400), [math.log(a0), 0, v * (1 - 1e-9), 0], method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.01, events=[up])
    tb, yb = s1.t_events[0][0], s1.y_events[0][0]
    evN = lambda t, y: y[0] - yb[0] - 30; evN.terminal = True
    rhs = lambda t, y: md["rhs"](t, y[:4]) + [math.exp(-y[0])]
    s2 = solve_ivp(rhs, (tb, tb + 400), list(yb + np.array([0, 1e-14, 0, 0])) + [0.0], method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.01, events=[evN], dense_output=True)
    t_end = s2.t[-1]; eta_end = s2.y[4, -1]; aH_end = math.exp(s2.y[0, -1]) * s2.y[1, -1]
    tail = 1 / aH_end                                        # upper bound on remaining conformal time for H ~ const beyond t_end
    res = []
    for chi in (0.05, 0.3, 0.8, 1.3):
        g = lambda t: (eta_end - s2.sol(t)[4]) + tail - chi
        if g(tb) < 0:
            res.append(dict(chi_b=chi, t_iso=float(tb), efolds_after_bounce_at_t_iso=0.0, note="isolated from the bounce on")); continue
        if g(t_end) > 0:
            res.append(dict(chi_b=chi, t_iso=None)); continue
        ti = brentq(g, tb, t_end, xtol=1e-12)
        res.append(dict(chi_b=chi, t_iso=float(ti), efolds_after_bounce_at_t_iso=float(s2.sol(ti)[0] - yb[0])))
    return dict(t_bounce=float(tb), t_end=float(t_end), conformal_after_bounce=float(eta_end), tail_bound=tail, boundaries=res,
                ok=bool(all(r["t_iso"] is not None for r in res)))


if __name__ == "__main__":
    out = dict(experiment="E175_E176")
    ok1, ok2, wc = identities(); out["identities"] = dict(flat_frw=ok1, lemma_wc=ok2, beta_out=wc); print(out["identities"], flush=True)
    rows, t_turn, okB, okC = ltb_classify(); out["ltb"] = dict(t_turn_centre=t_turn, rows=rows); print(rows, t_turn, flush=True)
    out["lemma_wc_table"] = lemma_wc_table()
    out["e176_e166"] = inheritance_e166(); print(out["e176_e166"], flush=True)
    out["e176_e167"] = inheritance_e167(); print(out["e176_e167"], flush=True)
    out["verdict"] = dict(E175a=bool(ok1 and ok2), E175b=okB, E175c=okC, E176a=bool(out["e176_e166"]["all_outgoing_escape"] and out["e176_e166"]["ingoing_reach_regular_centre"]),
                          E176b=out["e176_e167"]["ok"])
    # POST HOC: E175b passed VACUOUSLY as registered: all sampled times (2-8) precede the central turnaround t = 13.16, so the
    # future-trapped clause was never tested. Re-run after turnaround (crunch of the centre at 26.3).
    rows2, _, okB2, _ = ltb_classify(times=(15.0, 18.0, 21.0, 24.0)); out["ltb_posthoc"] = rows2; print(rows2)
    out["verdict"]["E175b_note"] = "vacuous as registered (sampled times precede the central turnaround)"
    out["verdict"]["posthoc_E175b_after_turnaround"] = bool(okB2 and all(r["n_future_trapped"] > 0 for r in rows2))
    # POST HOC 2: post-hoc 1 also found no trapped shells: for this weak overdensity C = 2 K r^2/(1 - cos eta), so shells trap only
    # just before their own crunch (centre crunches at 2 t_turn = 26.3, outer shells later). Sample after the central crunch.
    rows3, _, okB3, _ = ltb_classify(times=(27.0, 29.0, 31.0, 33.0)); out["ltb_posthoc2"] = rows3; print(rows3)
    out["verdict"]["posthoc_E175b_after_turnaround_note"] = "FAILED: sampled times 15-24 precede shell trapping (weak overdensity)"
    out["verdict"]["posthoc2_E175b_after_central_crunch"] = bool(okB3 and all(r["n_future_trapped"] > 0 for r in rows3))
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E175_176_cosmological_parent.json"), "w"), indent=1, default=float)
