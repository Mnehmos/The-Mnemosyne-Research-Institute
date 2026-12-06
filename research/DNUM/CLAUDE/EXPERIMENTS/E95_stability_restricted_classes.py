"""
CLAUDE-DNUM E95 — stability-restricted configuration classes (Verification Order 05 item 2; OQ-91, OQ-92).

A  Stiff isotropic family p = rho - rho_s (rho_s = 1, G = c = 1). Resolve the E88 node at rho_c = 2.70 with the Harrison-Thorne-
   Wakano-Wheeler zero-frequency mode: xi(a) = dr(a)/d rho_c at fixed enclosed baryon number a, n ∝ (2 rho - 1)^(1/2) (first law).
   Nodes of xi count unstable radial modes; the turning-point theorem (Friedman-Ipser-Sorkin 1988, snippet-level) gives the same
   change of stability at extrema of M(rho_c) and A(rho_c) for barotropic perfect fluids.
B  Static thin shell around a flat cavity, Schwarzschild exterior (mass M), surface equation of state with
   beta^2 = dP/dsigma (causal: beta^2 <= 1). Equation of motion (Israel): Rdot^2 + V(R) = 0, V = 1 - (M/m_s + m_s/(2R))^2,
   m_s = 4 pi R^2 sigma, dm_s/dR = -8 pi R P. Stability: V''(R0) > 0. Finds beta^2_crit(x); the causal-stable shells give
   kappa and the weighted-radius ratio inside C_stable for shells.
C  Collisionless (Einstein-cluster) envelopes: zero radial pressure, constant compactness C, lapse N ∝ r^alpha with
   alpha = C/(2(1-C)). Single-particle circular orbits exist and are stable iff alpha < 1, i.e. C < 2/3 (exact).
Output: DATA/E95_stability_restricted_classes.json
"""
import json, os, platform
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E95", python=platform.python_version())

# ---------------- A: stiff family zero mode
def star(rc, npts=20000):
    def f(r, y):
        m, p, a = y; rho = p + 1.0
        if p <= 0: return [0, 0, 0]
        dm = 4 * np.pi * r**2 * rho
        dp = -(rho + p) * (m + 4 * np.pi * r**3 * p) / (r * (r - 2 * m))
        n = np.sqrt(max(2 * rho - 1, 0))
        da = 4 * np.pi * r**2 * n / np.sqrt(1 - 2 * m / r)
        return [dm, dp, da]
    r0 = 1e-6; pc = rc - 1
    y0 = [4 / 3 * np.pi * r0**3 * rc, pc, 4 / 3 * np.pi * r0**3 * np.sqrt(2 * rc - 1)]
    ev = lambda r, y: y[1] - 1e-13 * pc; ev.terminal = True; ev.direction = -1
    s = solve_ivp(f, [r0, 50], y0, events=ev, rtol=1e-12, atol=1e-16, dense_output=True, max_step=0.002)
    R = s.t_events[0][0]
    rr = np.linspace(r0, R, npts); Y = s.sol(rr)
    return dict(R=R, M=Y[0, -1], A=Y[2, -1], r=rr, a=Y[2])
def zero_mode(rc, d=1e-5):
    s1, s2 = star(rc * (1 - d)), star(rc * (1 + d))
    A = min(s1["A"], s2["A"])
    ag = np.linspace(0, A, 40001)[1:-1]
    r1 = np.interp(ag, s1["a"], s1["r"]); r2 = np.interp(ag, s2["a"], s2["r"])
    xi = (r2 - r1) / (2 * d * rc)
    sgn = np.sign(xi); nodes = int(np.sum(sgn[1:] != sgn[:-1]))
    last = None
    if nodes: last = float(ag[np.where(sgn[1:] != sgn[:-1])[0][-1]] / A)
    return dict(rho_c=rc, nodes=nodes, outermost_node_a_over_A=last, dM=(s2["M"] - s1["M"]) / (2 * d * rc),
                dA=(s2["A"] - s1["A"]) / (2 * d * rc), M=0.5 * (s1["M"] + s2["M"]))
rowsA = []
for rc in [2.0, 2.9, 3.0, 3.05, 3.1, 3.7, 5.0, 20.0]:
    z = zero_mode(rc); rowsA.append(z); print("A", {k: (round(v, 6) if isinstance(v, float) else v) for k, v in z.items()})
out["A_stiff_zero_mode"] = dict(rows=rowsA, note="dM and dA change sign together at rho_c/rho_s = 3.02 (= p_c/rho_s 2.02 in E88; E88/C19 labelled p_c as rho_c). "
    "xi(a) = dr/drho_c at fixed a has 0 nodes at the turning point (fundamental mode) and is not itself a node counter away from it.")
# A2: zero-frequency Sturm-Liouville solution with the surface treated as a regular singular point.
from scipy.interpolate import interp1d
def sl_count(rc):
    pc = rc - 1
    def f(r, y):
        m, P, nu = y
        if P <= 0: return [0, 0, 0]
        rh = P + 1.0; dn = (m + 4 * np.pi * r**3 * P) / (r * (r - 2 * m))
        return [4 * np.pi * r**2 * rh, -(rh + P) * dn, dn]
    ev = lambda r, y: y[1] - 1e-13 * pc; ev.terminal = True; ev.direction = -1
    r0 = 1e-6 / np.sqrt(rc)
    sol = solve_ivp(f, (r0, 1e3), [4 / 3 * np.pi * r0**3 * rc, pc, 0.0], events=ev, rtol=1e-12, atol=1e-16, dense_output=True, method="LSODA")
    R = sol.t[-1]
    rr = np.concatenate([np.linspace(sol.t[0] * 10, R * 0.985, 8000), R * (1 - np.logspace(-2, -7, 3000))])
    m, P, nu = sol.sol(rr); rho = P + 1.0; e2l = 1 / (1 - 2 * m / rr)
    nu = nu - nu[-1] + 0.5 * np.log(1 - 2 * m[-1] / R)
    dP = -(rho + P) * (m + 4 * np.pi * rr**3 * P) / (rr * (rr - 2 * m))
    e3n = np.exp(3 * nu); el = np.sqrt(e2l)
    Pi = el * e3n * (rho + P) / rr**2                     # Gamma P = (rho+p) dp/drho = rho + p
    Q = el * e3n * (dP**2 / ((rho + P) * rr**2) - 4 * dP / rr**3 - 8 * np.pi * e2l * P * (rho + P) / rr**2)
    fPi = interp1d(rr, Pi, fill_value="extrapolate"); fQ = interp1d(rr, Q, fill_value="extrapolate")
    g = lambda r, y: [y[1] / fPi(r), -fQ(r) * y[0]]
    s2 = solve_ivp(g, (rr[0], rr[-1]), [rr[0]**3, 3 * rr[0]**2 * fPi(rr[0])], rtol=1e-8, atol=1e-30, max_step=(rr[-1] - rr[0]) / 3000)
    assert s2.status == 0
    u, flux = s2.y
    interior = int(np.sum(np.sign(u[1:]) != np.sign(u[:-1])))
    extra = int(np.sign(u[-1]) != np.sign(flux[-1]))
    return dict(rho_c=rc, interior_nodes=interior, near_surface_node=extra, unstable_modes=interior + extra)
rowsA2 = []
for rc in [2.0, 2.9, 3.0, 3.05, 3.1, 3.7, 5.0, 20.0, 65.5, 137.6, 1e3, 1e6 + 1]:
    try: rowsA2.append(sl_count(rc))
    except Exception as e_: rowsA2.append(dict(rho_c=rc, error=str(e_)))
    print("A2", rowsA2[-1])
out["A2_sturm_count"] = dict(rows=rowsA2, method="Chandrasekhar zero-frequency equation (Pi u')' + Q u = 0; near the surface Pi ∝ (R - r), "
    "so u ≈ A + B ln(R - r) and the flux Pi u' -> -cB: a final zero exists iff sign(u) != sign(Pi u') near R (it can lie exponentially close to R).")

# ---------------- B: thin shell stability
R_, M_, ms, ms1, ms2 = sp.symbols("R M m_s m_s1 m_s2", positive=True)
mfun = sp.Function("m")(R_)
V = 1 - (M_ / mfun + mfun / (2 * R_))**2
V2 = sp.diff(V, R_, 2).subs({sp.Derivative(mfun, (R_, 2)): ms2}).subs({sp.Derivative(mfun, R_): ms1}).subs(mfun, ms)
V1 = sp.diff(V, R_).subs({sp.Derivative(mfun, R_): ms1}).subs(mfun, ms)
fV2 = sp.lambdify((R_, M_, ms, ms1, ms2), V2); fV1 = sp.lambdify((R_, M_, ms, ms1), V1)
def shell_V2(xp, beta2):
    R = 1.0; q = np.sqrt(1 - xp); m_s = R * (1 - q); M = R * xp / 2
    Ph = (1 + q**2) / (2 * q) - 1                 # 8 pi R P (z = 0 both sides)
    Psurf = Ph / (8 * np.pi * R); sig = m_s / (4 * np.pi * R**2)
    m1 = -8 * np.pi * R * Psurf
    dsig = (m1 - 2 * m_s / R) / (4 * np.pi * R**2)
    dP = beta2 * dsig
    m2 = -8 * np.pi * (Psurf + R * dP)
    return fV2(R, M, m_s, m1, m2), fV1(R, M, m_s, m1)
rowsB = []
for xp in [0.05, 0.2, 0.4, 0.6, 0.7, 0.8, 0.85, 0.9, 0.92, 0.94, 0.96]:
    v0, v1 = shell_V2(xp, 0.0); vb, _ = shell_V2(xp, 1.0)
    # V2 is affine in beta2: V2(b) = v0 + (vb - v0) b
    bcrit = -v0 / (vb - v0) if vb != v0 else np.nan
    stable_dir = "beta2 > crit" if vb > v0 else "beta2 < crit"
    q = np.sqrt(1 - xp); D = 1 / q
    Ph = (1 + q**2) / (2 * q) - 1; sh = 2 * (1 - q)
    rowsB.append(dict(x=xp, D=D, lnD=float(np.log(D)), P_over_sigma=Ph / sh, V1_check=v1, beta2_crit=bcrit, stable_if=stable_dir,
                      causal_stable_exists=bool((stable_dir == "beta2 > crit" and bcrit <= 1) or (stable_dir == "beta2 < crit" and bcrit >= 0)),
                      kappa=(1 - q) / np.log(D), weighted_ratio=np.log(D) / (2 * np.sqrt(2) * (1 - q))))
    print("B", rowsB[-1])
cs = [r for r in rowsB if r["causal_stable_exists"] and r["P_over_sigma"] <= 1]
out["B_thin_shell"] = dict(rows=rowsB,
    best_causal_stable_DEC=dict(x=cs[-1]["x"], kappa=cs[-1]["kappa"], weighted_ratio=cs[-1]["weighted_ratio"]) if cs else None,
    note="V'(R0) = 0 confirms the junction pressure; V'' affine in beta^2")
# refine the boundary of causal stability
if cs:
    lo, hi = cs[-1]["x"], [r["x"] for r in rowsB if r["x"] > cs[-1]["x"]][0] if any(r["x"] > cs[-1]["x"] for r in rowsB) else 0.96
    for _ in range(60):
        mid = 0.5 * (lo + hi); v0, _ = shell_V2(mid, 0.0); vb, _ = shell_V2(mid, 1.0)
        ok = (vb > v0 and -v0 / (vb - v0) <= 1) or (vb < v0 and -v0 / (vb - v0) >= 0)
        q = np.sqrt(1 - mid); okdec = ((1 + q**2) / (2 * q) - 1) <= 2 * (1 - q)
        if ok and okdec: lo = mid
        else: hi = mid
    q = np.sqrt(1 - lo); D = 1 / q
    out["B_thin_shell"]["causal_stable_DEC_limit"] = dict(x=lo, D=D, kappa=(1 - q) / np.log(D), weighted_ratio=np.log(D) / (2 * np.sqrt(2) * (1 - q)))
    print(out["B_thin_shell"]["causal_stable_DEC_limit"])

# ---------------- C: Einstein-cluster orbits
C_, r = sp.symbols("C r", positive=True)
alpha = C_ / (2 * (1 - C_))
L2, E2 = sp.symbols("L2 E2", positive=True)
Veff = -E2 / r**(2 * alpha) + L2 / r**2 + 1
circ = sp.solve(sp.diff(Veff, r), E2)[0]
V2c = sp.simplify(sp.diff(Veff, r, 2).subs(E2, circ))
out["C_einstein_cluster"] = dict(alpha=str(alpha), V2_at_circular=str(sp.factor(V2c)), stable_iff="alpha < 1  <=>  C < 2/3",
    pt_over_rho="C/(4(1-C)) = 1/2 at C = 2/3", lnD_per_efold="C/(2(1-C)) < 1",
    note="test-particle orbit stability in the self-consistent envelope; collective modes of the cluster not computed")
json.dump(out, open(os.path.join(ROOT, "DATA", "E95_stability_restricted_classes.json"), "w"), indent=1, default=float)
print(out["C_einstein_cluster"])
