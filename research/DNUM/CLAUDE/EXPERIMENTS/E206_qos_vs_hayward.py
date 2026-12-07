"""
CLAUDE-DNUM E206 — the E154 quartic exterior: truncated-Hayward vs quantum-Oppenheimer–Snyder (qOS) interpretations
(VO16 E206). G = c = 1 unless stated.

Metric: F(r) = 1 - 2M/r + alpha M^2/r^4, alpha = 3/(2 pi rho_c).
 (H) Hayward: F_H = 1 - 2 M r^2/(r^3 + 2 M l^2), l^2 = 3/(8 pi rho_c) (de Sitter core density rho_c); the quartic is its
     O(l^2) large-r truncation (E194e). Domain of validity of the truncation: delta(r) := 3M/(4 pi rho_c r^3) << 1.
 (Q) qOS (Lewandowski–Ma–Pawlowski–Wang–Zhang 2023, PRL 130 101501 — principal summary + recalled; NOT read): a homogeneous
     marginally bound dust ball obeying effective-LQC dynamics; the exterior metric determined by matching is EXACTLY the
     quartic with alpha = 16 sqrt3 pi gamma^3 l_P^2, i.e. rho_c = sqrt3/(32 pi^2 gamma^3) (LQC critical density). The
     exterior is used only OUTSIDE the star surface R(tau) >= R_b, so r = 0 is never part of the exterior.
PRE-REGISTERED:
 E206a  sympy: interior effective Friedmann (R'/R)^2 = (8 pi/3) rho (1 - rho/rho_c), rho = 3M/(4 pi R^3) gives
        R'^2 = 1 - F(R) (the surface is a radial timelike geodesic with E = 1 of the quartic exterior) and
        16 sqrt3 pi gamma^3 = 3/(2 pi rho_c) for rho_c = sqrt3/(32 pi^2 gamma^3); rho_c(gamma = 0.2375) = 0.41 rho_P (2 %).
 E206b  sympy junction audit (Israel conditions, used as an ASSUMPTION of the qOS construction since the interior is not GR):
        [K_theta theta] = 0 (interior flat-FLRW K = R; exterior R sqrt(F + R'^2) = R) and [K_tau tau] = 0
        (exterior (R'' + F'/2)/sqrt(F + R'^2) vanishes on the geodesic; interior comoving dust boundary has K_tau tau = 0).
 E206c  bounce radius: R_b^3 = 3M/(4 pi rho_c), F(R_b) = 1; in units of M, x_b^3 = 27/(32 mu^2) and x_b < x_- for every
        mu >= 1 (the star passes the inner horizon before bouncing; r <= R_b is interior matter, not exterior vacuum).
 E206d  exterior curvature bounded on r >= R_b: Kretschmann K(R_b)/rho_c^2 is a mu-independent constant (computed); hence no
        curvature singularity in the matched spacetime (qOS reading), whereas the quartic extrapolated to r -> 0 diverges.
 E206e  effective exterior stress tensor (sympy): rho_eff = 9 M^2/(16 pi^2 rho_c r^6), p_r = -rho_eff, p_t = 2 rho_eff:
        NEC holds (radial saturated), DEC violated (|p_t| > rho).
 E206f  truncation error: (F_H - F)/(2M/r) = O(delta^2) at large r (sympy series), and |F_H - F| at the near-extremal
        horizons (delta(r) = 0.25 at r = 3M/2, mu = 1) is reported.
Output: DATA/E206_qos_vs_hayward.json
"""
import json, os, math
import numpy as np
import sympy as sp
import mpmath as mp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
r, M, rho, R, tau, l, gam = sp.symbols("r M rho_c R tau l gamma", positive=True)
F = 1 - 2 * M / r + 3 * M**2 / (2 * sp.pi * rho * r**4)


def e206a():
    rhoR = 3 * M / (4 * sp.pi * R**3)
    Rdot2 = R**2 * sp.Rational(8, 3) * sp.pi * rhoR * (1 - rhoR / rho)
    ok1 = sp.simplify(Rdot2 - (1 - F.subs(r, R))) == 0
    rc_g = sp.sqrt(3) / (32 * sp.pi**2 * gam**3)
    ok2 = sp.simplify(16 * sp.sqrt(3) * sp.pi * gam**3 - 3 / (2 * sp.pi * rc_g)) == 0
    rc_num = float(rc_g.subs(gam, 0.2375))
    return dict(geodesic_E1=bool(ok1), alpha_qOS_equals_quartic=bool(ok2), rho_c_gamma_0p2375=rc_num)


def e206b():
    Rf = sp.Function("R")(tau)
    Fr = F.subs(r, Rf)
    Rdot2 = 1 - Fr                                     # geodesic E = 1
    Kth_ext = Rf * sp.sqrt(Fr + Rdot2)
    ok_th = sp.simplify(Kth_ext - Rf) == 0
    # R'' from differentiating R'^2 = 1 - F(R): 2 R' R'' = -F'(R) R'  => R'' = -F'(R)/2
    Rdd = -sp.diff(F, r).subs(r, Rf) / 2
    Ktt_ext = (Rdd + sp.diff(F, r).subs(r, Rf) / 2) / sp.sqrt(Fr + Rdot2)
    ok_tt = sp.simplify(Ktt_ext) == 0
    return dict(K_thth_continuous=bool(ok_th), K_tautau_continuous=bool(ok_tt),
                caveat="Israel conditions are imposed, not derived: the interior obeys effective LQC, not GR; marginally bound "
                       "(E = 1) dust only — other E give different exteriors")


def e206c():
    Rb = (3 * M / (4 * sp.pi * rho))**sp.Rational(1, 3)
    ok_F1 = sp.simplify(F.subs(r, Rb) - 1) == 0
    rows = []
    for mu in (1.0, 1 + 1e-6, 1.01, 1.5, 2.0, 2.37, 10, 1e3, 1e6):
        b = mp.mpf(27) / (16 * mp.mpf(mu)**2)
        rs = sorted([mp.re(z) for z in mp.polyroots([1, -2, 0, 0, b], maxsteps=400, extraprec=200) if abs(mp.im(z)) < 1e-25 and mp.re(z) > 0])
        xb = (mp.mpf(27) / (32 * mp.mpf(mu)**2))**(mp.mpf(1) / 3)
        rows.append(dict(mu=mu, x_b=float(xb), x_minus=float(rs[0]), x_plus=float(rs[-1]), x_b_below_x_minus=bool(xb < rs[0]),
                         delta_at_x_minus=float(xb**3 / rs[0]**3), delta_at_x_plus=float(xb**3 / rs[-1]**3)))
    return dict(F_at_Rb_equals_1=bool(ok_F1), rows=rows)


def kretschmann(Fexpr):
    Fp, Fpp = sp.diff(Fexpr, r), sp.diff(Fexpr, r, 2)
    return sp.simplify(Fpp**2 + 4 * Fp**2 / r**2 + 4 * (1 - Fexpr)**2 / r**4)


def e206d():
    K = kretschmann(F)
    Rb = (3 * M / (4 * sp.pi * rho))**sp.Rational(1, 3)
    KRb = sp.simplify(K.subs(r, Rb) / rho**2)
    # maximum of K on r >= R_b: K is decreasing in r beyond R_b? check numerically for several mu
    Kf = sp.lambdify((r, M, rho), K)
    mono = []
    for Mv in (0.5, 1.0, 3.0):
        rv = np.geomspace(float(Rb.subs({M: Mv, rho: 0.41})), 1e3, 4000)
        kv = Kf(rv, Mv, 0.41)
        mono.append(bool(np.argmax(kv) == 0))
    lim0 = sp.limit(K * r**8, r, 0)
    return dict(K_at_Rb_over_rho_c2=str(KRb), K_at_Rb_over_rho_c2_num=float(KRb), K_max_at_Rb=all(mono),
                quartic_extrapolated_K_r8_limit=str(lim0))


def e206e():
    m_of_r = M - 3 * M**2 / (4 * sp.pi * rho * r**3)
    ok_m = sp.simplify(1 - 2 * m_of_r / r - F) == 0
    rho_eff = sp.simplify(sp.diff(m_of_r, r) / (4 * sp.pi * r**2))
    pr = -rho_eff
    pt = sp.simplify(pr + r * sp.diff(pr, r) / 2)       # static, g_tt g_rr = -1: p_t = p_r + (r/2) p_r'
    return dict(m_of_r_ok=bool(ok_m), rho_eff=str(rho_eff), p_t_over_rho=str(sp.simplify(pt / rho_eff)),
                NEC_radial=str(sp.simplify(rho_eff + pr)), NEC_tangential_over_rho=str(sp.simplify((rho_eff + pt) / rho_eff)),
                DEC_violated=bool(sp.simplify(pt / rho_eff) == 2))


def e206f():
    FH = (1 - 2 * M * r**2 / (r**3 + 2 * M * l**2)).subs(l, sp.sqrt(3 / (8 * sp.pi * rho)))
    d = sp.symbols("delta", positive=True)
    # rho_c in terms of delta at fixed r: delta = 3M/(4 pi rho r^3) => rho = 3M/(4 pi delta r^3)
    rel = sp.simplify(((FH - F) / (2 * M / r)).subs(rho, 3 * M / (4 * sp.pi * d * r**3)))
    ser = sp.series(rel, d, 0, 4).removeO()
    at_ext = float(rel.subs(d, sp.Rational(1, 4)))
    return dict(relative_difference_in_delta=str(sp.simplify(rel)), series=str(ser), leading_order=str(sp.Poly(ser, d).terms()[-1]),
                rel_diff_at_delta_0p25=at_ext)


if __name__ == "__main__":
    out = dict(experiment="E206")
    out["E206a"] = e206a(); print(out["E206a"], flush=True)
    out["E206b"] = e206b(); print(out["E206b"], flush=True)
    out["E206c"] = e206c(); print(out["E206c"]["F_at_Rb_equals_1"], [(x["mu"], round(x["x_b"], 4), round(x["x_minus"], 4)) for x in out["E206c"]["rows"]], flush=True)
    out["E206d"] = e206d(); print(out["E206d"], flush=True)
    out["E206e"] = e206e(); print(out["E206e"], flush=True)
    out["E206f"] = e206f(); print(out["E206f"], flush=True)
    out["domains"] = {
        "Hayward-truncation reading": "quartic = O(l^2) truncation of a regular metric with a de Sitter core; trustworthy only where "
                                      "delta(r) = rho_avg(r)/rho_c << 1; near-extremal horizons have delta = O(0.25) (truncation error "
                                      "O(delta^2) relative; M_ext differs by 0.84); r -> 0 lies outside its domain.",
        "qOS reading": "quartic is the EXACT exterior of an effective-LQC dust ball (marginally bound), valid for r >= R(tau) >= R_b with "
                       "F(R_b) = 1; the interior (r < R) is the homogeneous dust region with rho <= rho_c: no curvature singularity "
                       "in the matched spacetime. The ball crosses r_+ and r_- before bouncing (x_b < x_-), so the inner horizon and "
                       "its Cauchy-horizon instability (E154/E195) remain part of the qOS spacetime; post-bounce white-hole/re-expansion "
                       "phase and its stability (recalled: shell-crossing / shock-formation debates) NOT computed here.",
        "same expression, different physics": "the two readings agree on r >> R_b but assign different spacetimes to r <~ R_b; any "
                       "statement about r = 0 is reading-dependent. CP32's 'singular at r = 0' holds only for the vacuum quartic "
                       "extrapolated to r = 0 (principal's qualification accepted)."}
    c = out["E206c"]["rows"]
    v = dict(E206a=bool(out["E206a"]["geodesic_E1"] and out["E206a"]["alpha_qOS_equals_quartic"] and abs(out["E206a"]["rho_c_gamma_0p2375"] / 0.41 - 1) < 0.02),
             E206b=bool(out["E206b"]["K_thth_continuous"] and out["E206b"]["K_tautau_continuous"]),
             E206c=bool(out["E206c"]["F_at_Rb_equals_1"] and all(x["x_b_below_x_minus"] for x in c)),
             E206d=bool(out["E206d"]["K_max_at_Rb"]),
             E206e=bool(out["E206e"]["m_of_r_ok"] and out["E206e"]["DEC_violated"]),
             E206f_reported=True)
    out["verdict"] = v; print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E206_qos_vs_hayward.json"), "w"), indent=1, default=float)
