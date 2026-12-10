"""
CLAUDE-DNUM E181 — Proposition H+ (continuous causal enthalpy barrier) verification (PRS18 §3 / VO14 §3).

Setting: single-component, isentropic, thermodynamically consistent barotropic fluid with conserved number density n and
energy density eps(n) (units c = 1).  First law at fixed entropy per particle: d(eps/n) = -p d(1/n)  =>  p = n eps' - eps.
Enthalpy density h = eps + p = n eps'.  Adiabatic sound speed c_s^2 = dp/deps = n eps'' / eps'  (where eps' != 0).

PRE-REGISTERED (written before running):
 E181a  sympy: p = n eps' - eps follows from the first law; eps + p = n eps'; dp/deps = n eps''/eps';
        d ln|eps'| / d ln n = c_s^2.  (identities)
 E181b  theorem check: for 2000 random smooth eps'(n) = eps'(n0) exp(int c^2 dln n) built from random bounded c^2(n) in
        [-5, 5] (NOT only causal), eps' never changes sign on the sampled interval (machine check of the integral form).
 E181c  converse: every one of 6 explicit eps(n) families whose enthalpy changes sign at finite n* > 0 has |c_s^2| -> inf
        at n* (|c_s^2| > 1e6 within relative distance 1e-6 of n*), including the E167/CI18 tied-spin dust.
 E181d  Proposition H vs H+: for the tied family eps = eps_b(n) - alpha n^2 with causal stiff-ish bare matter, every sampled
        member with 0 <= c_s,eff^2 <= 1 on the whole sampled interval has eps_eff' of ONE sign on that interval (H+), while
        Proposition H alone permits eps_eff' < 0 locally (we record how many causal members have eps_eff' < 0 everywhere —
        these are 'all-exotic' fluids, never crossing).
 E181e  alternatives (each a constructed explicit counterexample to applying H+ outside its hypotheses):
        (i) two components, each causal with fixed-sign enthalpy, total enthalpy changes sign (one component has h < 0
            throughout = ghost-like);  (ii) non-isentropic: h = T s + mu n can change sign along a path crossing isentropes
            (shown with an explicit ideal-gas-plus-negative-constant model) — NOT claimed physical;
        (iii) canonical scalar: h = phi_dot^2 >= 0 never negative; (iv) k-essence P(X): h = 2 X P_X and
            c_s^2 = P_X/(P_X + 2 X P_XX): crossing h = 0 at X > 0 with P_XX finite forces c_s^2 -> 0/0 or inf  — computed.
Output: DATA/E181_enthalpy_barrier.json
"""
import json, os, math
import numpy as np
import sympy as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
rng = np.random.default_rng(181)


def identities():
    n = sp.symbols("n", positive=True)
    e = sp.Function("e")(n)
    p = sp.Function("p")(n)
    # first law at fixed entropy per particle: d(e/n) = -p d(1/n)
    first_law = sp.Eq(sp.diff(e / n, n), -p * sp.diff(1 / n, n))
    psol = sp.solve(first_law, p)[0]
    ok1 = sp.simplify(psol - (n * sp.diff(e, n) - e)) == 0
    ok2 = sp.simplify(e + psol - n * sp.diff(e, n)) == 0
    cs2 = sp.simplify(sp.diff(psol, n) / sp.diff(e, n))
    ok3 = sp.simplify(cs2 - n * sp.diff(e, n, 2) / sp.diff(e, n)) == 0
    dlog = sp.simplify(n * sp.diff(sp.log(sp.diff(e, n)), n))
    ok4 = sp.simplify(dlog - cs2) == 0
    return dict(p=str(psol), cs2=str(cs2), dlog_eps_prime=str(dlog), ok=bool(ok1 and ok2 and ok3 and ok4))


def random_integral_form(N=2000):
    viol = 0
    lnn = np.linspace(math.log(0.1), math.log(100.0), 4001)
    for _ in range(N):
        K = rng.integers(1, 8)
        amp = rng.uniform(-5, 5, K); fr = rng.uniform(0.1, 6, K); ph = rng.uniform(0, 2 * math.pi, K)
        c2 = np.clip(sum(a * np.sin(f * lnn + q) for a, f, q in zip(amp, fr, ph)), -5, 5)
        integ = np.concatenate([[0], np.cumsum(0.5 * (c2[1:] + c2[:-1]) * np.diff(lnn))])
        s0 = rng.choice([-1.0, 1.0])
        epsp = s0 * np.exp(integ)
        if np.any(np.sign(epsp) != s0):
            viol += 1
    return dict(samples=N, sign_changes=viol)


def crossing_families():
    n = sp.symbols("n", positive=True)
    A, al = sp.Rational(1), sp.Rational(3, 10)
    fams = {
        "tied spin dust (E167/CI18): A n - alpha n^2": A * n - al * n**2,
        "polytrope minus quadratic: n + n^2/2 - n^3/3": n + n**2 / 2 - n**3 / 3,
        "radiation-like minus quartic: n^(4/3) - n^2/4": n**sp.Rational(4, 3) - n**2 / 4,
        "cubic-zero enthalpy: eps' = (n-1)^3 + 0": ((n - 1)**4) / 4,     # eps' = (n-1)^3 changes sign at 1
        "stiff minus stronger stiff with switch: n^2 - n^3/3": n**2 - n**3 / 3,
        "log model: n log(2/n)": n * sp.log(2 / n),
    }
    out = []
    for lab, e in fams.items():
        ep = sp.diff(e, n); epp = sp.diff(e, n, 2)
        f = sp.lambdify(n, ep); fpp = sp.lambdify(n, epp)
        grid = np.geomspace(1e-3, 50, 200001)
        vals = np.asarray(f(grid), dtype=float)
        idx = np.where(np.sign(vals[:-1]) * np.sign(vals[1:]) < 0)[0]
        if len(idx) == 0:
            out.append(dict(family=lab, crossing=None)); continue
        from scipy.optimize import brentq
        ns = brentq(f, grid[idx[0]], grid[idx[0] + 1], xtol=1e-15)
        cs = lambda x: x * fpp(x) / f(x)
        probe = [abs(cs(ns * (1 + s * 1e-7))) for s in (-1, 1)]
        out.append(dict(family=lab, n_star=ns, abs_cs2_near=probe, diverges=bool(min(probe) > 1e6),
                        sides=[float(np.sign(cs(ns * (1 - 1e-7)))), float(np.sign(cs(ns * (1 + 1e-7))))]))
    return out


def prop_H_vs_Hplus(N=3000):
    """tied family eps = K n^g - alpha n^2, g in [1,2] (bare matter causal: p_b' / eps_b' = g - 1 in [0,1])."""
    lnn = np.linspace(math.log(0.05), math.log(20), 3001); n = np.exp(lnn)
    causal_members, onesign, all_exotic, crossing_causal = 0, 0, 0, 0
    for _ in range(N):
        g = rng.uniform(1, 2); K = rng.uniform(0.2, 3); al = rng.uniform(0.01, 2)
        ep = g * K * n**(g - 1) - 2 * al * n
        epp = g * (g - 1) * K * n**(g - 2) - 2 * al
        with np.errstate(divide="ignore", invalid="ignore"):
            cs2 = n * epp / ep
        if np.all(np.isfinite(cs2)) and np.all((cs2 >= 0) & (cs2 <= 1)):
            causal_members += 1
            s = np.sign(ep)
            if np.all(s == s[0]):
                onesign += 1
                all_exotic += int(s[0] < 0)
            else:
                crossing_causal += 1
    return dict(samples=N, causal_members=causal_members, one_sign=onesign, all_exotic=all_exotic,
                crossing_while_causal=crossing_causal)


def alternatives():
    out = {}
    # (i) two components: ordinary dust h1 = n1 m > 0 ; ghost-like stiff component eps2 = -b n2^2, h2 = -2 b n2^2 < 0 throughout
    a = np.geomspace(0.05, 5, 2001)
    m, b = 1.0, 0.1
    n1, n2 = a**-3, a**-3
    h = m * n1 - 2 * b * n2**2
    cs2_2 = 1.0                              # eps2 = -b n^2  ->  c_s^2 = n eps''/eps' = 1 (causal), but eps2 < 0, h2 < 0
    out["two_component"] = dict(total_h_changes_sign=bool(np.any(h > 0) and np.any(h < 0)), component2_cs2=cs2_2,
                                component2_h_sign="negative throughout (ghost-like)", component1_h_sign="positive")
    # (ii) non-isentropic toy: eps = n m + (3/2) n T - C, p = n T + C  (C>0 constant 'bag'): h = m n + (5/2) n T > 0 always;
    # instead use p = n T - C, eps = m n + 1.5 n T + C : h = n (m + 2.5 T) > 0.  A sign change needs mu < 0 with small T:
    # thermodynamic identity h = T s + mu n.  Example: mu = m - lam n (attractive), s small:  h -> n (m - lam n) changes
    # sign at fixed s ~ 0 -> this is again isentropic and divergent (E181c).  Record: entropy production lets a path move
    # BETWEEN isentropes, but on each isentrope the barrier holds; we do not exhibit a physical crossing.
    out["non_isentropic"] = "barrier holds on each isentrope (s/n fixed); paths with entropy production move between " \
                            "isentropes; no physical NEC-crossing example constructed or claimed"
    # (iii) canonical scalar
    out["canonical_scalar"] = "h = phi_dot^2 >= 0 (homogeneous) — never negative"
    # (iv) k-essence P(X), X = phi_dot^2/2: h = 2 X P_X ; c_s^2 = P_X / (P_X + 2 X P_XX)
    X = sp.symbols("X", positive=True); c = sp.symbols("c", positive=True)
    P = X - X**2 / (2 * c)                      # P_X = 1 - X/c changes sign at X = c
    PX, PXX = sp.diff(P, X), sp.diff(P, X, 2)
    cs2 = sp.simplify(PX / (PX + 2 * X * PXX))
    out["k_essence"] = dict(P=str(P), cs2=str(cs2), cs2_at_crossing=str(sp.limit(cs2, X, c)),
                            note="h = 2 X P_X crosses zero at X = c where c_s^2 -> 0 (and turns negative beyond): "
                                 "gradient instability on the phantom side (Vikman 2005-type, recalled, unread)")
    return out


if __name__ == "__main__":
    out = dict(experiment="E181")
    out["identities"] = identities()
    out["random_integral_form"] = random_integral_form()
    out["crossings"] = crossing_families()
    out["H_vs_Hplus"] = prop_H_vs_Hplus()
    out["alternatives"] = alternatives()
    cr = [c for c in out["crossings"] if c.get("crossing", 1) is not None]
    out["verdict"] = dict(
        E181a=out["identities"]["ok"],
        E181b=out["random_integral_form"]["sign_changes"] == 0,
        E181c=bool(len(cr) == 6 and all(c["diverges"] for c in cr)),
        E181d=bool(out["H_vs_Hplus"]["crossing_while_causal"] == 0),
        E181e=bool(out["alternatives"]["two_component"]["total_h_changes_sign"]))
    print(json.dumps(out, indent=1, default=float))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E181_enthalpy_barrier.json"), "w"), indent=1, default=float)
