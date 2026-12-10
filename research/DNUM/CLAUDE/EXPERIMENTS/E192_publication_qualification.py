"""
CLAUDE-DNUM E192 — publication qualification (PRS18 §7 / VO14 §14).

(1) P02 independent re-verification (fresh code, not importing E86/E93/E111):
 E192a  sympy: with v = u, the coefficient of u in G-dot equals exactly 1 (Step 2); with u = |z| = t, v = t, G-dot equals
        A t^2 + B_± t + C with the stated A, B_±, C (Step 3); 4AC - B_+^2 = (1 - s^2)(sqrt2 s - 1)^2/(2 s^4) and
        4AC - B_-^2 = (1 - 7 s^2 - 2 s^4)/(2 s^4)  (s = sqrt(1 - x)).
 E192b  min over [0,1] of h(s) = -8 s^3 + 11 sqrt2 s^2 - 8 s + sqrt2 equals sqrt2/8 (attained at s = sqrt2/4), and s1 < s2.
 E192c  Lemma 3 identity J = dx + (sqrt2/2)(s_hat - P_hat) holds symbolically.
 E192d  2e6 random admissible points (0 <= x < 1, u >= 0, |z| <= u, |v| <= u) give G-dot >= -1e-12 (relative).
(2) Proposition H+ literature placement (E181): RECALLED, UNREAD. Closest known statements: (i) single k-essence field cannot
    cross w = -1 smoothly without instability (Vikman 2005); (ii) for a barotropic dark-energy fluid the adiabatic sound speed
    c_a^2 = w - w_dot/(3H(1+w)) diverges at w = -1 (Kunz–Sapone 2006, Fang–Hu–Lewis 2008, Caldwell–Doran 2005-type);
    (iii) NEC violation and stability / superluminality (Dubovsky et al. 2006; Buniy–Hsu–Murray 2006).  H+ is the same
    mechanism written in the number-density variable (eps' = eps'(n0) exp ∫ c_s^2 dln n). Classified as category 2
    (independent reproduction of a known result) pending reading; NOT added to the publication inventory.
(3) Matrix update: E180 rows carried forward unchanged; CP31 rows appended with the same counting rule (one row per listed
    claim, no percentages).
Output: DATA/E192_publication_qualification.json
"""
import json, os, math
import numpy as np
import sympy as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
rng = np.random.default_rng(192)
r2 = sp.sqrt(2)


def p02_symbolic():
    x, z, u, v, t = sp.symbols("x z u v t", real=True)
    s = sp.symbols("s", positive=True)
    k = r2 / 4
    b = x - sp.log(1 - x) + 3 * r2 * sp.sqrt(1 - x) - r2 * (2 - x) / (4 * sp.sqrt(1 - x)) - 5 * r2 / 2
    Phi = -k * z / sp.sqrt(1 - x) + b
    zdot = 2 * v - (u + z) * (x + z) / (2 * (1 - x))
    L = (u + z) / (1 - x) - 2 * r2 * u / sp.sqrt(1 - x)
    Gd = sp.diff(Phi, x) * (u - x) + sp.diff(Phi, z) * zdot - L
    Gv = Gd.subs(v, u)
    slope = sp.simplify(sp.diff(Gv, u))
    ok_slope = sp.simplify(slope - 1) == 0
    sub = {x: 1 - s**2}
    A = r2 / (8 * s**3)
    Bp = (1 - s**2) * (r2 - 4 * s) / (4 * s**3)
    Bm = (4 * s**3 + r2 * s**2 + 4 * s - r2) / (4 * s**3)
    C = (1 - s**2) * (-8 * s**3 + 11 * r2 * s**2 - 8 * s + r2) / (8 * s**3)
    quad_p = sp.simplify((Gd.subs({v: t, u: t, z: t}).subs(sub)) - (A * t**2 + Bp * t + C))
    quad_m = sp.simplify((Gd.subs({v: t, u: t, z: -t}).subs(sub)) - (A * t**2 + Bm * t + C))
    dp = sp.simplify(4 * A * C - Bp**2 - (1 - s**2) * (r2 * s - 1)**2 / (2 * s**4))
    dm = sp.simplify(4 * A * C - Bm**2 - (1 - 7 * s**2 - 2 * s**4) / (2 * s**4))
    ok = bool(ok_slope and quad_p == 0 and quad_m == 0 and dp == 0 and dm == 0)
    Gf = sp.lambdify((x, z, u, v), Gd, "numpy")
    return ok, Gf, dict(slope=str(slope), quad_p=str(quad_p), quad_m=str(quad_m), disc_p=str(dp), disc_m=str(dm))


def p02_h():
    s = sp.symbols("s", real=True)
    h = -8 * s**3 + 11 * r2 * s**2 - 8 * s + r2
    crit = sp.solve(sp.diff(h, s), s)
    cand = [sp.nsimplify(c) for c in crit if 0 <= float(c) <= 1] + [0, 1]
    vals = {str(c): sp.nsimplify(sp.simplify(h.subs(s, c))) for c in cand}
    hmin = min(float(v_) for v_ in vals.values())
    p = s**3 + r2 / 4 * s**2 + s - r2 / 4
    s1 = float(sp.nsolve(p, s, 0.3)); s2 = math.sqrt((math.sqrt(57) - 7) / 4)
    return bool(abs(hmin - math.sqrt(2) / 8) < 1e-15 and s1 < s2), dict(values=vals, s1=s1, s2=s2)


def p02_lemma3():
    qm, qp, zm, zp = sp.symbols("q_m q_p z_m z_p", positive=True)
    k = r2 / 4
    b = lambda q: (1 - q**2) - 2 * sp.log(q) + 3 * r2 * q - r2 * (1 + q**2) / (4 * q) - 5 * r2 / 2
    Phi = lambda q, z: -k * z / q + b(q)
    shat = 2 * (qm - qp)
    Phat = (1 + qp**2 + zp) / (2 * qp) - (1 + qm**2 + zm) / (2 * qm)
    J = (Phi(qp, zp) - Phi(qm, zm)) - (2 * sp.log(qm / qp) - 4 * r2 * (qm - qp))
    target = (qm**2 - qp**2) + (r2 / 2) * (shat - Phat)
    return bool(sp.simplify(sp.expand_log(J - target, force=True)) == 0)


def p02_random(Gf, N=2_000_000):
    x = rng.uniform(0, 1 - 1e-6, N); u = rng.exponential(1.0, N) * rng.choice([1e-3, 1, 30], N)
    z = rng.uniform(-1, 1, N) * u; v = rng.uniform(-1, 1, N) * u
    g = Gf(x, z, u, v)
    scale = 1 + u + np.abs(z) + np.abs(v)
    return float(np.min(g / scale))


def matrix():
    prev = json.load(open(os.path.join(ROOT, "DATA", "E178_180_audits.json")))["E180"]
    names = {1: "established prior art", 2: "independent reproduction", 3: "new application of established physics",
             4: "potentially original extension", 5: "potentially original theorem", 6: "unverified or speculative",
             7: "falsified or withdrawn"}
    new = [
        ("Proposition H+ (principal): enthalpy sign fixed for a single isentropic barotropic fluid with integrable c_s^2", 2,
         "phantom-divide crossing results: Vikman 2005; Kunz–Sapone 2006; Caldwell–Doran 2005; Fang–Hu–Lewis 2008", "UNREAD (recalled)",
         "same mechanism in the number-density variable; E181 adds: only a lower bound on c_s^2 (integrability) is needed; "
         "k-essence crosses where n -> 0, outside the hypothesis"),
        ("E182: averaged tied-spin fluid = k -> 0 limit of a self-interacting spinor; field is well posed but the bounce sign has a "
         "finite-rate Compton-scale instability (1+1 toy)", 3, "modulational / Jeans-type instabilities of self-interacting "
         "fields; Soler / Gross–Neveu models", "UNREAD (recalled)", "applies the comparison to the DNUM spin-fluid question; toy only"),
        ("E184: permanence of child isolation depends on the full post-inflation history (re-contact unless late acceleration "
         "begins early)", 3, "cosmological event-horizon theory (Rindler 1956; standard texts)", "recalled",
         "application to the E167 child; corrects CL-208"),
        ("E185: faster-parent branch of Lemma W_c is a vacuum-decay-type bubble (beta_o > 0, H_sh > H_o), not a co-moving child", 2,
         "Blau–Guendelman–Guth 1987; Berezin–Kuzmin–Tkachev; Coleman–De Luccia 1980", "UNREAD (recalled)",
         "reproduction of known thin-shell dynamics in the CP30 parametrisation"),
        ("E186: L_req ∝ M^(4/3) rho_c^(2/3)/B; M_*/M_ext = 2.5–38", 3, "E154/E174 budget (internal)", "internal",
         "conditional extrapolation; depends on the s-wave budget"),
        ("E187: no controlled mass window once a heuristic quantum-inequality criterion is imposed; with only L <= L_P a window "
         "exists at sub-Planckian rho_c", 3, "Ford–Roman quantum inequalities (recalled)", "UNREAD (recalled)",
         "conditional negative result; the QI criterion is applied outside its derived domain"),
        ("E188: subluminal distributed quench suppresses domain walls (1+1)", 2,
         "Kibble–Zurek; inhomogeneous quench (Kibble–Volovik, Dziarmaga, Zurek)", "UNREAD (recalled)", "reproduction in the DNUM field"),
        ("E191: E154 budget is the Unruh/in-vacuum value; Hartle–Hawking shift negligible; Hawking lifetime never limits the window "
         "where an inner horizon exists", 3, "Hiscock 1980s; Ori; Hollands–Wald–Zahn 2020; Zilberman et al. 2022", "UNREAD (recalled)",
         "application to the E154 core model"),
        ("CL-208 'permanent isolation' (CP30)", 7, "—", "—", "withdrawn by E184"),
        ("C30 'shell co-moves with a faster parent'", 7, "—", "—", "withdrawn by E185 (E-CP31-2)"),
        ("C30 'Unruh-type, regular on the past horizon'", 7, "—", "—", "withdrawn by E191 (E-CP31-1)"),
    ]
    rows = list(prev["rows"]) + [dict(claim=a, category=b, category_name=names[b], closest=c, access=d, difference=e, added="CP31")
                                 for a, b, c, d, e in new]
    counts = {names[i]: sum(1 for r in rows if r["category"] == i) for i in range(1, 8)}
    return dict(counting_rule=prev["counting_rule"] + " CP31 rows appended; earlier rows unchanged.", rows=rows, counts=counts)


if __name__ == "__main__":
    out = dict(experiment="E192")
    ok, Gf, det = p02_symbolic(); out["p02_symbolic"] = dict(ok=ok, **det); print(out["p02_symbolic"], flush=True)
    okh, hd = p02_h(); out["p02_h"] = dict(ok=okh, **{k: (str(v) if not isinstance(v, float) else v) for k, v in hd.items()})
    out["p02_lemma3"] = p02_lemma3(); print("lemma3", out["p02_lemma3"], flush=True)
    out["p02_random_min_scaled"] = p02_random(Gf); print("random", out["p02_random_min_scaled"], flush=True)
    out["H_plus_placement"] = dict(category=2, status="not added to the publication inventory; literature unread")
    out["matrix"] = matrix()
    out["readiness"] = [
        "P02: statement + proof extracted for external review (MATH/P02_standalone_statement.md); independently re-verified "
        "(E192a–d); no open proof correction found in the ledgers; prior art (Buchdahl, Ivanov, Andréasson, Karageorgis–Stalker, "
        "Visser, Bondi 1964) UNREAD",
        "P03: Mellin–Barnes proof + endpoint correction complete (CP26/CP27); qOS / LQG literature UNREAD",
        "P01: verified citations; Class I downgraded to category 3; a_* = 0.95098 transition remains category 4"]
    out["verdict"] = dict(E192a=ok, E192b=okh, E192c=out["p02_lemma3"], E192d=bool(out["p02_random_min_scaled"] >= -1e-12))
    print(json.dumps(out["verdict"]), out["matrix"]["counts"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E192_publication_qualification.json"), "w"), indent=1, default=str)
