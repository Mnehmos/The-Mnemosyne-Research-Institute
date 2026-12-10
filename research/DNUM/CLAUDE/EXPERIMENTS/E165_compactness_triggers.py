"""
CLAUDE-DNUM E165 — can a physically sourced, local, covariant trigger respond to compactness? (PRS16 §VI.2 / VO12 §7, H49)

Facts tested
 (1) Density / curvature-scalar triggers: at the horizon of a Schwarzschild hole, every curvature polynomial without derivatives
     scales as a power of 1/M (Kretschmann K = 48 M^2 / r^6 = 3/(4 M^4) at r = 2M). A fixed threshold fires only for small M.
 (2) Horizon-DETECTING local invariants exist in vacuum: the Karlhede invariant I = nabla_e R_abcd nabla^e R^abcd is proportional
     to (1 - 2M/r) in Schwarzschild (Karlhede–Lindström–Åman 1982; recalled, unread), so X = I / K^(3/2) is dimensionless and
     vanishes at r = 2M for EVERY M. Local covariant compactness detection is therefore POSSIBLE in vacuum (sympy check).
 (3) No local trigger inside homogeneous matter (theorem): in an FRW region the isometry group acts transitively on each
     homogeneous slice, so every local scalar built from the metric, curvature, matter fields and finitely many derivatives is
     constant on that slice. Compactness C = 2m/R = (8 pi/3) rho R^2 (flat) varies from 0 to arbitrarily large on the same slice.
     Hence no local scalar can distinguish trapped from untrapped spheres inside an Oppenheimer–Snyder-type interior.
 (4) A field equation coupling to X involves nabla Riemann: field equations with derivatives of curvature are generically
     higher than second order (Ostrogradsky-type instabilities; well-posedness not established). A dynamical scalar psi obeying a
     second-order hyperbolic equation propagates causally, but its source must be X-like (vanishes inside matter by (3)).
PRE-REGISTERED:
 E165a  sympy: K = 48 M^2/r^6 and I = -720 M^2 (r - 2M)/r^9 for Schwarzschild; X = I/K^(3/2) = -(720/48^1.5)(r/M - 2) exactly.
 E165b  sympy: flat FRW dust: K, I depend on t only (no r dependence), while C = (8 pi/3) rho a^2 r^2 depends on r.
 E165c  K(2M) in Planck units < 1e-70 for M >= 1 Msun (a Planck-threshold curvature trigger cannot fire at the horizon).
Output: DATA/E165_compactness_triggers.json
"""
import json, os, math, itertools
import sympy as sp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def riemann_invariants(g, X):
    n = 4; gi = sp.simplify(g.inv())
    Gam = [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(n)) / 2)
             for c in range(n)] for b in range(n)] for a in range(n)]
    # R^a_{bcd}
    Rup = {}
    for a, b, c, d in itertools.product(range(n), repeat=4):
        if c < d:
            val = sp.diff(Gam[a][b][d], X[c]) - sp.diff(Gam[a][b][c], X[d]) + sum(Gam[a][c][e] * Gam[e][b][d] - Gam[a][d][e] * Gam[e][b][c] for e in range(n))
            val = sp.simplify(val); Rup[(a, b, c, d)] = val; Rup[(a, b, d, c)] = -val
        elif c == d:
            Rup[(a, b, c, d)] = 0
    # lower: R_abcd
    Rdn = {k: sp.simplify(sum(g[k[0], e] * Rup[(e, k[1], k[2], k[3])] for e in range(n))) for k in itertools.product(range(n), repeat=4)}
    K = sp.simplify(sum(Rdn[(a, b, c, d)] * sum(gi[a, a2] * gi[b, b2] * gi[c, c2] * gi[d, d2] * Rdn[(a2, b2, c2, d2)]
                                                for a2 in range(n) for b2 in range(n) for c2 in range(n) for d2 in range(n) if gi[a, a2] != 0 and gi[b, b2] != 0 and gi[c, c2] != 0 and gi[d, d2] != 0)
                        for a, b, c, d in itertools.product(range(n), repeat=4) if Rdn[(a, b, c, d)] != 0))
    # covariant derivative nabla_e R_abcd
    nz = [k for k in Rdn if Rdn[k] != 0]
    def nabla(e, a, b, c, d):
        val = sp.diff(Rdn[(a, b, c, d)], X[e])
        for f in range(n):
            val -= Gam[f][e][a] * Rdn[(f, b, c, d)] + Gam[f][e][b] * Rdn[(a, f, c, d)] + Gam[f][e][c] * Rdn[(a, b, f, d)] + Gam[f][e][d] * Rdn[(a, b, c, f)]
        return val
    D = {}
    for e, a, b, c, d in itertools.product(range(n), repeat=5):
        v = sp.simplify(nabla(e, a, b, c, d))
        if v != 0: D[(e, a, b, c, d)] = v
    # metric is diagonal in both uses here
    diag = all(g[i, j] == 0 for i in range(n) for j in range(n) if i != j)
    assert diag
    I = sp.simplify(sum(v * v * gi[k[0], k[0]] * gi[k[1], k[1]] * gi[k[2], k[2]] * gi[k[3], k[3]] * gi[k[4], k[4]] for k, v in D.items()))
    return K, I


if __name__ == "__main__":
    out = dict(experiment="E165")
    t, r, th, ph, M = sp.symbols("t r theta phi M", positive=True)
    X = [t, r, th, ph]
    f = 1 - 2 * M / r
    gS = sp.diag(-f, 1 / f, r**2, r**2 * sp.sin(th)**2)
    K, I = riemann_invariants(gS, X)
    Xinv = sp.simplify(I / K**sp.Rational(3, 2))
    out["schwarzschild"] = dict(K=str(K), I=str(sp.factor(I)), X=str(sp.simplify(Xinv)))
    okK = sp.simplify(K - 48 * M**2 / r**6) == 0
    okI = sp.simplify(I + 720 * M**2 * (r - 2 * M) / r**9) == 0
    okX = sp.simplify(Xinv + sp.Rational(720) / 48**sp.Rational(3, 2) * (r / M - 2)) == 0
    print(out["schwarzschild"], okK, okI, okX, flush=True)
    a = sp.Function("a")(t)
    gF = sp.diag(-1, a**2, a**2 * r**2, a**2 * r**2 * sp.sin(th)**2)
    KF, IF = riemann_invariants(gF, X)
    out["frw"] = dict(K=str(sp.simplify(KF)), I=str(sp.simplify(IF)))
    okF = (sp.diff(sp.simplify(KF), r) == 0) and (sp.diff(sp.simplify(IF), r) == 0)
    print(out["frw"], okF, flush=True)
    # Planck-unit Kretschmann at the horizon
    G, c, hbar, Msun = 6.674e-11, 2.998e8, 1.0546e-34, 1.989e30
    lp = math.sqrt(hbar * G / c**3)
    rows = []
    for Ms in (1e-38 * 1.0, 1.0, 10.0, 4.3e6, 1e9):
        Mg = G * Ms * Msun / c**2
        rows.append(dict(M_msun=Ms, K_horizon_planck=3 / (4 * Mg**4) * lp**4))
    out["K_horizon"] = rows; print(rows)
    out["verdict"] = dict(E165a=bool(okK and okI and okX), E165b=bool(okF),
                          E165c=bool(all(x["K_horizon_planck"] < 1e-70 for x in rows if x["M_msun"] >= 1)))
    # POST HOC: E165a FAILED as registered on the SIGN of I (registered recalled form -720...; sympy gives +720 M^2 (r - 2M)/r^9 with
    # signature (-+++) and this contraction). Magnitude and the zero at r = 2M are as stated; X = (5 sqrt3/4)(r/M - 2).
    okI2 = sp.simplify(I - 720 * M**2 * (r - 2 * M) / r**9) == 0
    okX2 = sp.simplify(Xinv - 5 * sp.sqrt(3) / 4 * (r / M - 2)) == 0
    out["verdict"].update(posthoc_E165a_sign_corrected=bool(okK and okI2 and okX2), E165a_note="sign convention of I mis-registered")
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E165_compactness_triggers.json"), "w"), indent=1)
