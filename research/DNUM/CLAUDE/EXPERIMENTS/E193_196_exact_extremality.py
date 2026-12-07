"""
CLAUDE-DNUM E193–E196 — E187 audit, exact extremality, exact semiclassical survival atlas, near-extremal evaporation
(PRS19 §5–6 / VO15 priority 0).

GEOMETRY (recovered from CLAUDE/EXPERIMENTS/E154_dimensional_budget.py, function case): G = c = 1,
   F(r) = 1 - 2M/r + beta/r^4,   beta = 3 M^2 / (2 pi rho_c)          (rho_c in geometric units, 1/m^2).
Observation (derived here, checked in E194e): F is the O(l^2) large-r truncation of the Hayward metric
F_H = 1 - 2 M r^2/(r^3 + 2 M l^2) with l^2 = 3/(8 pi rho_c) (Hayward core density = rho_c). The quartic is NOT regular:
its Kretschmann scalar diverges at r = 0. Regular-black-hole literature therefore applies only qualitatively.
Scale invariance: with mu = M/M_ext and x = r/M, F = 1 - 2/x + b/x^4 with b = 27/(16 mu^2): the dimensionless geometry
depends on mu alone.

PRE-REGISTERED (written before running):
 E193a  sympy: with L = f M c^2/dt and Q = f M c^2 dt/hbar, (L/L_P) Q = f^2 (M/m_P)^2 identically (any dt, any geometry).
 E193b  on every E186 atlas point the identity holds to 1e-10 (relative); every point with L <= L_P and Q <= 1 has M <= m_P/f.
 E193c  for f = 0.5 the E187 floor M >= 10 m_P is incompatible with the identity (max allowed 2 m_P) => the 23,700-point
        negative result is a consequence of the criteria, not of the geometry. (Reclassification, not a pass/fail on physics.)
 E193d  heuristic threshold scaling (approximate E154 geometry, B = B_max(rho_c)): M_QI ∝ rho_c B^{-3/2}, i.e.
        d ln M_QI / d ln rho_c = 1 + 3/(4 B); the E186 windows reproduce this to 1e-3.
 E194a  sympy: F = F' = 0  =>  r_ext = 3 M/2 and M_ext^2 = 8/(9 pi rho_c); ratio to the CP31 M_ext = sqrt(3/(32 pi rho_c))
        is sqrt(256/27) = 3.0792 (to 1e-12).
 E194b  exact surface gravities: kappa_± = |2 r_± - 3M|/r_±^2 (equal to |F'|/2 at the roots to 1e-12 over mu in [1+1e-10, 1e12]).
 E194c  near extremality kappa_± M ∝ (mu - 1)^{1/2}: fitted exponent 0.5 ± 0.01 over mu - 1 in [1e-10, 1e-4].
 E194d  large mu: exact r_- and kappa_- approach the CP31 forms r_-^3 = 3M/(4 pi rho_c), kappa_- = 3M/r_-^2 with relative
        error -> 0 (< 1e-3 at mu = 1e6).
 E194e  sympy: series of F_H in l at fixed r reproduces F through O(l^2); Hayward M_ext^H = (3 sqrt3/4) l, r_ext^H = sqrt3 l
        (reported as a model-dependence bracket, not a correction).
 E195a  exact s-wave budget B(mu, rho_c) = (1/2) ln(192 pi^2 rho_c r_-^2/(l_p^2 kappa_-^2)) tends to the E154 closed form
        (1/2) ln(12 rho_P/rho_c) at large mu (to 1e-3 at mu = 1e6).
 E195b  Hartle–Hawking sign: T_vv^HH(r_-)/T_vv^U(r_-) = 1 - kappa_+^2/kappa_-^2 in (0, 1) for every mu > 1, so the budget shift
        B_HH - B_U = -(1/2) ln(1 - kappa_+^2/kappa_-^2) is POSITIVE (HH lengthens the window) and diverges as mu -> 1.
 E195c  with exact geometry, the conditional mass window M_ext <= M <= M_* (L_req <= L_P only) is reported per rho_c;
        prediction: it closes at rho_c = rho_P (M_* < M_ext) and is open at rho_c <= 1e-5 rho_P.
 E196a  outer temperature T = kappa_+/2pi -> 0 as (mu - 1)^{1/2}; with P ∝ T^4 x (area or geometric-optics cross-section),
        mu - 1 decays as a power law in t and extremality is not reached in finite time (fitted late-time slope -1 ± 0.05).
 E196b  along the evaporation track the inner-horizon e-fold count N(t) = ∫ kappa_- dt grows without bound (∝ t^{1/2}).
 E196c  the instantaneous evaporation timescale (M - M_ext)/|dM/dt| exceeds the survival window dv_* = B/kappa_- for every
        mu in [1 + 1e-8, 1e12] at rho_c = rho_P and 1e-20 rho_P (bracket: area-law luminosity).
REJECTION RULES: any '<' / '>' above failing => F, kept. Literature: Carballo-Rubio et al. 2018 (JHEP07(2018)023),
Fewster–Roman 2003 (PRD 67, 044003), Carballo-Rubio et al. 2022 (arXiv:2205.13556), Aretakis (extremal RN) — abstract-level
search snippets only or recalled; NOT read.
Output: DATA/E193_196_exact_extremality.json
"""
import json, os, math
import numpy as np
import sympy as sp
import mpmath as mp

mp.mp.dps = 60
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, hbar, Msun = 6.674e-11, 2.998e8, 1.0546e-34, 1.989e30
lp = math.sqrt(hbar * G / c**3); mP = math.sqrt(hbar * c / G); rhoP = c**5 / (hbar * G**2); LP = c**5 / G


# ------------------------------------------------------------------ E193
def e193_symbolic():
    f, M, c_, dt, hb, G_ = sp.symbols("f M c dt hbar G", positive=True)
    L = f * M * c_**2 / dt; Q = f * M * c_**2 * dt / hb
    mP_ = sp.sqrt(hb * c_ / G_); LP_ = c_**5 / G_
    return bool(sp.simplify(L / LP_ * Q - f**2 * (M / mP_)**2) == 0)


def e193_numeric():
    d = json.load(open(os.path.join(ROOT, "DATA", "E186_187_mass_atlas.json")))
    errs, viol = [], 0
    for p in d["atlas"]:
        lhs = p["L_req_over_LP"] * p["Q_QI"]; rhs = 0.25 * p["M_over_mP"]**2
        errs.append(abs(lhs / rhs - 1))
        if p["L_req_over_LP"] <= 1 and p["Q_QI"] <= 1 and p["M_over_mP"] > 2 * (1 + 1e-12):
            viol += 1
    W = d["windows"]
    x = np.log([w["rho_over_rhoP"] for w in W]); y = np.log([w["M_QI_kg"] for w in W])
    slopes = np.diff(y) / np.diff(x)
    Bmid = [0.5 * math.log(12 / math.sqrt(W[i]["rho_over_rhoP"] * W[i + 1]["rho_over_rhoP"])) for i in range(len(W) - 1)]
    pred = [1 + 3 / (4 * B) for B in Bmid]
    return dict(max_rel_err=float(max(errs)), n_points=len(errs), violations=viol,
                MQI_slopes=[float(s) for s in slopes], MQI_slope_pred=pred,
                max_slope_dev=float(max(abs(s - p) for s, p in zip(slopes, pred))))


# ------------------------------------------------------------------ E194 geometry in units of M (mu = M/M_ext)
def roots(mu):
    b = mp.mpf(27) / (16 * mp.mpf(mu)**2)
    rs = mp.polyroots([1, -2, 0, 0, b], maxsteps=400, extraprec=200)
    pos = sorted([mp.re(r) for r in rs if abs(mp.im(r)) < mp.mpf(10)**-25 and mp.re(r) > 0])
    return b, pos


def geom(mu):
    b, pos = roots(mu)
    xm, xp = pos[0], pos[-1]
    F = lambda x: 1 - 2 / x + b / x**4
    Fp = lambda x: 2 / x**2 - 4 * b / x**5
    Fpp = lambda x: -4 / x**3 + 20 * b / x**6
    K = lambda x: Fpp(x)**2 + 4 * Fp(x)**2 / x**2 + 4 * (1 - F(x))**2 / x**4
    km, kp = abs(Fp(xm)) / 2, abs(Fp(xp)) / 2
    km_p, kp_p = abs(2 * xm - 3) / xm**2, abs(2 * xp - 3) / xp**2
    # photon sphere (outside x_+): minimise x^2/F
    # photon sphere: d(x^2/F)/dx = 0  <=>  x^4 - 3 x^3 + 3 b = 0 (largest root, outside x_+)
    ps = sorted([mp.re(r) for r in mp.polyroots([1, -3, 0, 0, 3 * b], maxsteps=400, extraprec=200) if abs(mp.im(r)) < mp.mpf(10)**-25])
    xs = ps[-1]
    bc2 = float(xs**2 / F(xs)) if xs > xp else float("nan")
    return dict(mu=float(mu), b=float(b), x_minus=xm, x_plus=xp, kM_minus=km, kM_plus=kp,
                kappa_formula_err=float(max(abs(km - km_p) / km, abs(kp - kp_p) / kp)) if km > 0 else 0.0,
                K_M4_minus=float(K(xm)), K_M4_plus=float(K(xp)), rho_eff_minus_over_rhoc=None, bc2_over_M2=bc2)


def e194_symbolic():
    r, M, rho, l = sp.symbols("r M rho l", positive=True)
    F = 1 - 2 * M / r + 3 * M**2 / (2 * sp.pi * rho * r**4)
    sol = sp.solve([sp.numer(sp.together(F)), sp.numer(sp.together(sp.diff(F, r)))], [r, M], dict=True)
    good = [s for s in sol if s[r].is_positive is not False and s[M].is_positive is not False]
    ok_r = any(sp.simplify(s[r] - sp.Rational(3, 2) * s[M]) == 0 for s in good)
    ok_M = any(sp.simplify(s[M]**2 - 8 / (9 * sp.pi * rho)) == 0 for s in good)
    ratio = sp.sqrt(sp.Rational(8, 9) / sp.Rational(3, 32))
    FH = 1 - 2 * M * r**2 / (r**3 + 2 * M * l**2)
    ser = sp.series(FH, l, 0, 3).removeO()
    ok_trunc = sp.simplify(ser - F.subs(rho, 3 / (8 * sp.pi * l**2))) == 0
    solH = sp.solve([sp.numer(sp.together(FH)), sp.numer(sp.together(sp.diff(FH, r)))], [r, M], dict=True)
    solH = [s for s in solH if s[r].is_positive and s[M].is_positive]
    return dict(ok_r=bool(ok_r), ok_M=bool(ok_M), ratio=float(ratio), ratio_exact=str(sp.nsimplify(ratio**2)),
                hayward_truncation=bool(ok_trunc), hayward_ext=[{k.name: str(sp.simplify(v)) for k, v in s.items()} for s in solH])


def M_ext_kg(rho_c):
    rg = rho_c * G / c**2
    return math.sqrt(8 / (9 * math.pi * rg)) * c**2 / G


def M_ext_cp31_kg(rho_c):
    rg = rho_c * G / c**2
    return math.sqrt(3 / (32 * math.pi * rg)) * c**2 / G


# ------------------------------------------------------------------ E195 budget
def budget(mu, rho_c):
    g = geom(mu)
    rg = rho_c * G / c**2
    Mg = mu * math.sqrt(8 / (9 * math.pi * rg))           # metres
    rm = float(g["x_minus"]) * Mg; km = float(g["kM_minus"]) / Mg; kp = float(g["kM_plus"]) / Mg
    B = 0.5 * math.log(192 * math.pi**2 * rg * rm**2 / (lp**2 * km**2))
    ratio_HH = 1 - (kp / km)**2
    dv = B / (km * c)
    # effective density at r_-: rho(r) = 3 beta/(8 pi r^6) (from m(r) = M - beta/(2 r^3))
    beta = 3 * Mg**2 / (2 * math.pi * rg)
    rho_eff = 3 * beta / (8 * math.pi * rm**6) / rg
    return dict(mu=mu, rho_over_rhoP=rho_c / rhoP, M_kg=Mg * c**2 / G, B_exact=B, B_closed=0.5 * math.log(12 * rhoP / rho_c),
                kappa_minus=km, kappa_plus=kp, HH_over_Unruh=ratio_HH, dB_HH=-0.5 * math.log(ratio_HH),
                dv_star_s=dv, rho_eff_at_rminus_over_rhoc=rho_eff, x_minus=float(g["x_minus"]), x_plus=float(g["x_plus"]))


def lum(mu, M_geom, law="area"):
    """Hawking power in W for a 2-dof photon-like species. area: sigma_SB A_+ T^4 (E189 convention generalised);
    geo: u(T) * pi b_c^2 (geometric-optics cross-section; over-estimate at T M << 1)."""
    g = geom(mu)
    kp = float(g["kM_plus"]) / M_geom; T = kp / (2 * math.pi)            # 1/m  (hbar = c = 1 geometric -> convert)
    Tn = hbar * c * T                                                      # J
    sigma_area = 4 * math.pi * (float(g["x_plus"]) * M_geom)**2
    if law == "area":
        return (math.pi**2 / 60) * Tn**4 / (hbar**3 * c**2) * sigma_area
    bc2 = g["bc2_over_M2"] * M_geom**2
    return (math.pi**2 / 15) * Tn**4 / (hbar**3 * c**2) * math.pi * bc2


def evaporate(rho_c, mu0=2.0, law="area", t_end_factor=1e8):
    """dM/dt = -P(M); track eps = mu - 1 on a log grid of eps and integrate t(eps) = ∫ dM/P (adiabatic)."""
    Me = M_ext_kg(rho_c); Meg = Me * G / c**2
    eps = np.geomspace(mu0 - 1, 1e-9, 160)
    P = np.array([lum(1 + e, (1 + e) * Meg, law) for e in eps])
    km = np.array([float(geom(1 + e)["kM_minus"]) / ((1 + e) * Meg) * c for e in eps])   # 1/s
    dM = -np.diff(eps) * Me
    dt = dM / (0.5 * (P[1:] + P[:-1])) * c**2
    t = np.concatenate([[0], np.cumsum(dt)])
    N = np.concatenate([[0], np.cumsum(0.5 * (km[1:] + km[:-1]) * dt)])
    late = slice(100, 160)
    slope = np.polyfit(np.log(t[late]), np.log(eps[late]), 1)[0]
    slopeN = np.polyfit(np.log(t[late]), np.log(N[late]), 1)[0]
    return dict(rho_over_rhoP=rho_c / rhoP, law=law, M_ext_kg=Me, eps=eps.tolist(), t_s=t.tolist(), N_efolds=N.tolist(),
                late_slope_eps_vs_t=float(slope), late_slope_N_vs_t=float(slopeN), P_W=P.tolist())


def timescale_check(rho_c):
    Me = M_ext_kg(rho_c); Meg = Me * G / c**2
    bad = []
    rows = []
    for e in np.geomspace(1e-8, 1e12, 81):
        mu = 1 + e
        bd = budget(mu, rho_c)
        P = lum(mu, mu * Meg, "area")
        tau = (e * Me) * c**2 / P
        rows.append(dict(mu_minus_1=float(e), dv_star_s=bd["dv_star_s"], tau_evap_s=tau, ratio=bd["dv_star_s"] / tau))
        if bd["dv_star_s"] >= tau:
            bad.append(float(e))
    return rows, bad


def window_exact(rho_c, f=0.5):
    """L_req = f M c^2/dv_*, Q = f M c^2 dv_*/hbar with exact geometry; scan mu."""
    out = []
    for mu in np.geomspace(1 + 1e-9, 1e30, 400):
        bd = budget(mu, rho_c)
        L = f * bd["M_kg"] * c**2 / bd["dv_star_s"]; Q = f * bd["M_kg"] * c**2 * bd["dv_star_s"] / hbar
        out.append((mu, bd["M_kg"], L / LP, Q))
    Ls = [o for o in out if o[2] <= 1]; Qs = [o for o in out if o[3] <= 1]; both = [o for o in out if o[2] <= 1 and o[3] <= 1]
    ident = max(abs(o[2] * o[3] / (f**2 * (o[1] / mP)**2) - 1) for o in out)
    return dict(rho_over_rhoP=rho_c / rhoP, M_ext_kg=M_ext_kg(rho_c), M_ext_over_mP=M_ext_kg(rho_c) / mP,
                L_ok_mu_range=[Ls[0][0], Ls[-1][0]] if Ls else None, L_ok_M_max_kg=Ls[-1][1] if Ls else None,
                Q_ok_mu_range=[Qs[0][0], Qs[-1][0]] if Qs else None, both_ok_M_max_over_mP=both[-1][1] / mP if both else None,
                identity_max_rel_err=ident)


if __name__ == "__main__":
    out = dict(experiment="E193_E196")
    # E193
    out["E193_symbolic"] = e193_symbolic()
    out["E193_numeric"] = e193_numeric(); print("E193", out["E193_symbolic"], out["E193_numeric"], flush=True)
    out["E193_reclassification"] = (
        "E187a (0 of 23,700) is a verification that the criteria {L_req <= L_P, Q <= 1, M >= 10 m_P, f = 0.5} are mutually "
        "incompatible (identity (L/L_P) Q = f^2 (M/m_P)^2 => M <= 2 m_P), not a physical exclusion. Neither criterion is "
        "established for this application: L <= L_P is a conjecture (Dyson/Gibbons-type); Fewster–Roman 2003 (search "
        "snippet) find NO quantum inequality for null-averaged energy in 4-D Minkowski space (unbounded below on Hadamard "
        "states), while timelike-averaged bounds exist — so a 'Q <= 1' heuristic has no derivation for the null-focusing "
        "budget used here.")
    # E194
    out["E194_symbolic"] = e194_symbolic(); print("E194 sym", out["E194_symbolic"], flush=True)
    mus = [1 + 1e-10, 1 + 1e-8, 1 + 1e-6, 1 + 1e-4, 1.01, 1.1, 1.5, 2, 3, 10, 100, 1e3, 1e6, 1e9, 1e12]
    G_rows = []
    for mu in mus:
        g = geom(mu)
        G_rows.append({k: (float(v) if isinstance(v, mp.mpf) else v) for k, v in g.items() if k != "rho_eff_minus_over_rhoc"})
    out["E194_geometry"] = G_rows
    e = np.array([r["mu"] - 1 for r in G_rows[:4]]); kmv = np.array([r["kM_minus"] for r in G_rows[:4]]); kpv = np.array([r["kM_plus"] for r in G_rows[:4]])
    slope_m = float(np.polyfit(np.log(e), np.log(kmv), 1)[0]); slope_p = float(np.polyfit(np.log(e), np.log(kpv), 1)[0])
    # large mu vs CP31 approximation (in units of M: r_-^3 = 3M/(4 pi rho) -> x^3 = (3/(4pi)) * 9 pi mu^-2 /8 = 27/(32 mu^2))
    big = geom(1e6); x_app = (27 / (32 * 1e12))**(1 / 3); k_app = 3 / x_app**2
    out["E194_near_ext_slopes"] = dict(kappa_minus=slope_m, kappa_plus=slope_p)
    out["E194_large_mu"] = dict(x_minus_rel_err=float(abs(big["x_minus"] / x_app - 1)), kappa_minus_rel_err=float(abs(big["kM_minus"] / k_app - 1)))
    out["E194_M_ext_table"] = [dict(rho_over_rhoP=r, M_ext_CP31_kg=M_ext_cp31_kg(r * rhoP), M_ext_exact_kg=M_ext_kg(r * rhoP),
                                    M_ext_exact_over_mP=M_ext_kg(r * rhoP) / mP,
                                    M_ext_Hayward_kg=(3 * math.sqrt(3) / 4) * math.sqrt(3 / (8 * math.pi * r * rhoP * G / c**2)) * c**2 / G)
                               for r in (1.0, 1e-5, 1e-10, 1e-20, 1e-40)]
    print("E194 slopes", out["E194_near_ext_slopes"], out["E194_large_mu"], flush=True)
    for r in out["E194_M_ext_table"]:
        print({k: f"{v:.4g}" for k, v in r.items()})
    # E195
    atlas = [budget(mu, rc * rhoP) for rc in (1.0, 1e-20) for mu in (1 + 1e-8, 1 + 1e-4, 1.01, 1.5, 2, 10, 1e3, 1e6, 1e12)]
    out["E195_atlas"] = atlas
    for a in atlas:
        print({k: f"{v:.4g}" for k, v in a.items()}, flush=True)
    big6 = [a for a in atlas if a["mu"] == 1e6]
    out["E195_windows_exact"] = [window_exact(r * rhoP) for r in (1.0, 1e-5, 1e-10, 1e-20, 1e-40)]
    for w in out["E195_windows_exact"]:
        print("window", w, flush=True)
    out["E195_regimes"] = {
        "ordinary (mu >> 1)": "kappa_- M ~ 3/x_-^2 large; exponential blueshift e^{kappa_- v}; window dv_* = B/kappa_- << M",
        "near-extremal (0 < mu - 1 << 1)": "kappa_± M ∝ (mu - 1)^{1/2}; still EXPONENTIAL blueshift but with a long e-folding time; "
                                           "Unruh flux at r_- ∝ kappa_-^2 small; HH flux suppressed further by (1 - kappa_+^2/kappa_-^2)",
        "exactly degenerate (mu = 1)": "kappa = 0: no exponential blueshift; the 2-D Unruh/Boulware formula gives T_vv = 0 at leading "
                                       "order. NO stability claim: for extremal horizons polynomial (Aretakis-type, recalled) "
                                       "horizon instabilities are known for test fields; the 4-D RSET at a degenerate horizon is "
                                       "not computed here; and evaporation never reaches mu = 1 (E196a), so mu = 1 requires "
                                       "fine-tuned preparation"}
    # E196
    out["E196_evaporation"] = [evaporate(r * rhoP, law=lw) for r in (1.0, 1e-20) for lw in ("area", "geo")]
    for ev in out["E196_evaporation"]:
        print("evap", ev["rho_over_rhoP"], ev["law"], ev["late_slope_eps_vs_t"], ev["late_slope_N_vs_t"], ev["t_s"][-1], flush=True)
    tc = {}
    for r in (1.0, 1e-20):
        rows, bad = timescale_check(r * rhoP); tc[str(r)] = dict(rows=rows, violations=bad)
    out["E196_timescales"] = tc
    out["E196_remnant"] = ("Semiclassically the hole approaches the extremal configuration M_ext asymptotically (never reached). "
                           "In this quartic model the extremal object retains a curvature singularity at r = 0 (not a regular remnant). "
                           "M_ext = 0.532 m_P at rho_P (quantum-gravity regime) and 115.8 kg at 1e-20 rho_P.")
    # verdicts
    v = {}
    v["E193a"] = out["E193_symbolic"]
    v["E193b"] = bool(out["E193_numeric"]["max_rel_err"] < 1e-10 and out["E193_numeric"]["violations"] == 0)
    v["E193c_reclassified"] = True
    v["E193d"] = bool(out["E193_numeric"]["max_slope_dev"] < 1e-3)
    # POST HOC (E193d FAILED as registered: the registered test compared finite-difference slopes over 5-decade steps with the
    # local derivative 1 + 3/(4B), evaluated at the geometric midpoint; the mismatch (4e-2) is largest near rho_P where B is
    # small). Exact discrete form of the same law M_QI ∝ rho_c B^{-3/2}: slope = 1 - 1.5 Δ ln B / Δ ln rho.
    d = json.load(open(os.path.join(ROOT, "DATA", "E186_187_mass_atlas.json")))["windows"]
    Bf = lambda r: 0.5 * math.log(12 / r)
    ph = [1 - 1.5 * (math.log(Bf(d[i + 1]["rho_over_rhoP"])) - math.log(Bf(d[i]["rho_over_rhoP"]))) /
          (math.log(d[i + 1]["rho_over_rhoP"]) - math.log(d[i]["rho_over_rhoP"])) for i in range(len(d) - 1)]
    out["posthoc_E193d"] = dict(pred=ph, dev=float(max(abs(a - b) for a, b in zip(ph, out["E193_numeric"]["MQI_slopes"]))))
    v["E193d_note"] = "FAILED as registered (midpoint-derivative test; dev 4.3e-2)"
    v["posthoc_E193d_discrete"] = bool(out["posthoc_E193d"]["dev"] < 1e-6)
    s = out["E194_symbolic"]
    v["E194a"] = bool(s["ok_r"] and s["ok_M"] and abs(s["ratio"] - math.sqrt(256 / 27)) < 1e-12)
    v["E194b"] = bool(max(r["kappa_formula_err"] for r in G_rows) < 1e-12)
    v["E194c"] = bool(abs(slope_m - 0.5) < 0.01 and abs(slope_p - 0.5) < 0.01)
    v["E194d"] = bool(out["E194_large_mu"]["x_minus_rel_err"] < 1e-3 and out["E194_large_mu"]["kappa_minus_rel_err"] < 1e-3)
    v["E194e"] = bool(s["hayward_truncation"])
    v["E195a"] = bool(all(abs(a["B_exact"] / a["B_closed"] - 1) < 1e-3 for a in big6))
    v["E195b"] = bool(all(0 < a["HH_over_Unruh"] < 1 and a["dB_HH"] > 0 for a in atlas))
    W = out["E195_windows_exact"]
    v["E195c"] = bool(W[0]["L_ok_M_max_kg"] is None or W[0]["L_ok_M_max_kg"] < W[0]["M_ext_kg"]) and all(w["L_ok_M_max_kg"] is not None for w in W[1:])
    v["E196a"] = bool(all(abs(ev["late_slope_eps_vs_t"] + 1) < 0.05 for ev in out["E196_evaporation"]))
    v["E196b"] = bool(all(ev["N_efolds"][-1] > ev["N_efolds"][100] * 1.5 and ev["late_slope_N_vs_t"] > 0.3 for ev in out["E196_evaporation"]))
    v["E196c"] = bool(all(len(t["violations"]) == 0 for t in tc.values()))
    # POST HOC E195b (FAILED as registered: for mu >= 1e3, 1 - kappa_+^2/kappa_-^2 rounds to exactly 1.0 in double precision,
    # so the strict '< 1' test fails; the HH ratio is evaluated here in 60-digit arithmetic in units of M).
    hh = []
    for mu in (1 + 1e-8, 1 + 1e-4, 1.01, 1.5, 2, 10, 1e3, 1e6, 1e12):
        g = geom(mu); r_ = 1 - (g["kM_plus"] / g["kM_minus"])**2
        hh.append(dict(mu=float(mu), one_minus_ratio=float(1 - r_), dB_HH=float(-mp.log(r_) / 2)))
    out["posthoc_E195b_mp"] = hh
    v["E195b_note"] = "FAILED as registered (double-precision rounding of 1 - kappa_+^2/kappa_-^2 to 1.0 for mu >= 1e3)"
    v["posthoc_E195b_mp"] = bool(all(0 < h["one_minus_ratio"] < 1 and h["dB_HH"] > 0 for h in hh))
    v["E195c_note"] = ("FAILED: prediction 'window closes at rho_P' wrong with exact geometry: near extremality kappa_- -> 0 "
                       "lengthens dv_*, so L_req <= L_P holds for M_ext <= M <= 2.0 M_ext (0.53–1.06 m_P), Planckian")
    out["verdict"] = v
    print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E193_196_exact_extremality.json"), "w"), indent=1, default=float)
