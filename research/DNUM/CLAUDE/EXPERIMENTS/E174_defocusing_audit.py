"""
CLAUDE-DNUM E174 — audit of the E162 defocusing budget (PRS17 §5 / VO13 §6).

(1) Window reconciliation. E154 defines B by "energy density amplified by e^{2B}" with blueshift q = e^{kappa_- dv}, so the survival
    window is dv_* = B_max/kappa_- (E154 code: dv_allowed_s = B_sw/(kappa c); E162 code uses it unchanged; E166 measures ln q = B).
    The C29 memo text "dv = 2 B_max/kappa_-" (three places) is a TEXT ERROR; no number used it (erratum E-CP30-2).
(2) Where M/2 enters: E162 required_luminosity(): Ldot = (M c^2 / 2) / dv, i.e. Lemma E for a ray with m_i - R_i/2 = M/2, which in a
    vacuum (Vaidya) exterior means R_i = M, compactness C_i = 2m_i/R_i = 2. It is NOT the deepest ray (R_i -> 0 needs Delta m -> M)
    and NOT a bound for rays near the horizon (C_i -> 1 needs Delta m -> 0). The power table is conditional on C_i = 2 and the window.
(3) LEMMA E' (kinematic; NO field equations, NO vacuum assumption). Any spherically symmetric spacetime, Misner–Sharp mass
        1 - 2m/R = g^{ab} d_aR d_bR.
    Let gamma be an outgoing radial null geodesic with theta_+ < 0 at i, theta_+ = 0 first at f, and theta_- < 0 at f. Then
    d_+R < 0 on [i, f) so R_f < R_i; at f, g^{ab}d_aR d_bR = -2 e^{f} d_+R d_-R = 0, so 2 m_f = R_f; hence
        Delta m := m_i - m_f  >=  m_i - R_i/2,      Delta m / m_i  >=  1 - 1/C_i.                                    (theorem)
    Field equations add (Raychaudhuri, E162): R'_f - R'_i = -4 pi int R T_kk dlambda > 0, so T_kk < 0 somewhere on [i, f] (NEC fails).
    The hypothesis theta_- < 0 at f is essential: a sphere can also become untrapped because theta_- turns positive (antipodal
    region of a closed universe, a neck), with NEC satisfied and the outgoing ray itself still converging (counterexample below).
(4) General mass-flux identity (sympy): metric ds^2 = -2 e^{-f} du dv + R^2 dOmega^2,
        d_v m = 4 pi R^2 e^{f} ( T_uv d_vR - T_vv d_uR )   [8 pi G T = G]                                       (identity)
    so along a trapped outgoing ray (d_vR < 0, d_uR < 0) the mass falls iff T_uv |d_vR| > T_vv |d_uR|... i.e. Delta m > 0 does NOT by
    itself require NEC violation inside matter; it is the ray's own re-expansion (Raychaudhuri) that does.
(5) Four distinct quantities (definitions; reported):
    (i) enclosed mass loss along the ray  Delta m (geometric, Lemma E');
    (ii) local observer-frame energy density of ingoing null flux  rho_obs = (d_v m)/(4 pi R^2) (u.dv)^2 (Vaidya; observer dependent);
    (iii) flux at infinity: in a Vaidya exterior m(v) is the mass seen at advanced time v; negative energy created locally (pair
         creation) need not arrive from past null infinity, so no ingoing flux at infinity is required;
    (iv) total parent mass loss = Bondi mass decrease = outgoing energy at future null infinity; in a pure Vaidya exterior it equals
         the m(v) decrease; in general no inequality links (iv) to (i) without further assumptions.
PRE-REGISTERED:
 E174a  sympy identity (4) exactly, for the generic double-null metric.
 E174b  Lemma E' checked on the E162 effective-LQC dust ray (outgoing ray re-expands through the bounce): Delta m >= m_i - R_i/2
        with m from the Misner–Sharp definition, and 2m_f/R_f = 1 at the located theta_+ = 0 event to 1e-8.
 E174c  counterexample: in contracting closed dust FRW, an outgoing ray (increasing chi) from a trapped sphere reaches an untrapped
        sphere (C < 1, beyond the equator) with rho + p >= 0 everywhere and theta_+ < 0 throughout (shows (3) needs theta_- < 0).
 E174d  E162 stored power values are reproduced exactly from (M c^2/2)/(B_max/(kappa c)) (identifies the M/2 assumption).
Output: DATA/E174_defocusing_audit.json
"""
import json, os, math
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def identity():
    u, v, th, ph = sp.symbols("u v theta phi")
    f = sp.Function("f")(u, v); R = sp.Function("R")(u, v)
    X = [u, v, th, ph]
    g = sp.zeros(4); g[0, 1] = g[1, 0] = -sp.exp(-f); g[2, 2] = R**2; g[3, 3] = R**2 * sp.sin(th)**2
    gi = g.inv()
    Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(4)) / 2 for c in range(4)] for b in range(4)] for a in range(4)]
    def Ric(b, c):
        return sp.simplify(sum(sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c]) + sum(Gam[a][a][e] * Gam[e][b][c] - Gam[a][c][e] * Gam[e][b][a] for e in range(4)) for a in range(4)))
    Ruv, Rvv = Ric(0, 1), Ric(1, 1)
    Rs = sp.simplify(sum(gi[a, b] * Ric(a, b) for a in range(4) for b in range(4)))
    Guv = sp.simplify(Ruv - g[0, 1] * Rs / 2); Gvv = sp.simplify(Rvv)
    m = R / 2 * (1 + 2 * sp.exp(f) * sp.diff(R, u) * sp.diff(R, v))
    lhs = sp.diff(m, v)
    rhs = 4 * sp.pi * R**2 * sp.exp(f) * (Guv / (8 * sp.pi) * sp.diff(R, v) - Gvv / (8 * sp.pi) * sp.diff(R, u))
    return bool(sp.simplify(lhs - rhs) == 0)


def lqc_ray(rho_c=1.0):
    """Flat effective-LQC dust: a^3 = 1 + 6 pi rho_c t^2 (8 pi G = ... G = 1), H = 4 pi rho_c t / (1 + 6 pi rho_c t^2).
    Outgoing ray dr/dt = 1/a (comoving r), R = a r. Misner–Sharp: 1 - 2m/R = 1 - (H R)^2 (flat)  =>  m = H^2 R^3 / 2.
    theta_+ ∝ d_t R + 1 along the ray = H R + 1 (outgoing); trapped (future) when H R < -1."""
    a = lambda t: (1 + 6 * math.pi * rho_c * t * t)**(1 / 3)
    H = lambda t: 4 * math.pi * rho_c * t / (1 + 6 * math.pi * rho_c * t * t)
    t0 = -3.0; r0 = 1.2 / (a(t0) * abs(H(t0)))         # start trapped: |H R| = 1.2
    ev = lambda t, y: H(t) * a(t) * y[0] + 1; ev.direction = 1; ev.terminal = True
    s = solve_ivp(lambda t, y: [1 / a(t)], (t0, 3.0), [r0], rtol=1e-12, atol=1e-14, events=ev)
    tf = s.t_events[0][0]; rf = s.y_events[0][0][0]
    Ri, Rf = a(t0) * r0, a(tf) * rf
    mi, mf = H(t0)**2 * Ri**3 / 2, H(tf)**2 * Rf**3 / 2
    return dict(R_i=Ri, m_i=mi, C_i=2 * mi / Ri, R_f=Rf, m_f=mf, C_f=2 * mf / Rf, dm=mi - mf, bound=mi - Ri / 2,
                ok=bool(mi - mf >= mi - Ri / 2 - 1e-12 and abs(2 * mf / Rf - 1) < 1e-8))


def closed_frw_counterexample(eta0=1.25 * math.pi, chi0=0.6):
    """Closed dust FRW (G = 1): a = A (1 - cos eta), t = A (eta - sin eta); contracting for eta in (pi, 2 pi).
    C = 2m/R = (a'^2 + 1) sin^2 chi with a' = da/dt = sin eta / (1 - cos eta). Outgoing radial null ray d chi / d eta = 1."""
    Cfun = lambda eta, chi: ((math.sin(eta) / (1 - math.cos(eta)))**2 + 1) * math.sin(chi)**2
    adot = lambda eta: math.sin(eta) / (1 - math.cos(eta))
    # theta_+ ∝ adot sin chi + cos chi (outgoing, along increasing chi)
    thp = lambda eta, chi: adot(eta) * math.sin(chi) + math.cos(chi)
    thm = lambda eta, chi: adot(eta) * math.sin(chi) - math.cos(chi)
    path = []
    for k in range(4001):
        eta = eta0 + k * (0.7 * math.pi) / 4000; chi = chi0 + (eta - eta0)
        if chi >= math.pi - 1e-3: break
        path.append((eta, chi, Cfun(eta, chi), thp(eta, chi), thm(eta, chi)))
    P = np.array(path)
    start_trapped = P[0, 2] > 1 and P[0, 3] < 0 and P[0, 4] < 0
    k_un = next((i for i in range(len(P)) if P[i, 2] < 1), None)
    return dict(start=dict(eta=P[0, 0], chi=P[0, 1], C=P[0, 2]), start_trapped=bool(start_trapped),
                untrapped_at=(dict(eta=P[k_un, 0], chi=P[k_un, 1], C=P[k_un, 2], theta_plus=P[k_un, 3], theta_minus=P[k_un, 4]) if k_un is not None else None),
                theta_plus_negative_throughout=bool(np.all(P[: (k_un or len(P)) + 1, 3] < 0)), NEC="dust: rho + p = rho >= 0 everywhere",
                ok=bool(start_trapped and k_un is not None and np.all(P[: k_un + 1, 3] < 0) and P[k_un, 4] > 0))


def power_audit():
    e162 = json.load(open(os.path.join(ROOT, "DATA", "E162_defocusing_budget.json")))
    G, c = 6.674e-11, 2.998e8; Msun = 1.989e30
    rows, ok = [], True
    for r in e162["required_luminosity"]:
        L = (r["M_msun"] * Msun * c**2 / 2) / r["dv_window_s"]
        ok &= abs(L / r["required_power_W"] - 1) < 1e-12
        LP = c**5 / G
        rows.append(dict(M_msun=r["M_msun"], rho_c_label=r["rho_c_label"], window_s=r["dv_window_s"],
                         by_Ci={str(Ci): (1 - 1 / Ci) * r["M_msun"] * Msun * c**2 / r["dv_window_s"] / LP for Ci in (1.01, 1.1, 2.0, 10.0, 1e3)}))
    return ok, rows


if __name__ == "__main__":
    out = dict(experiment="E174")
    out["identity"] = identity(); print("identity", out["identity"], flush=True)
    out["lqc_ray"] = lqc_ray(); print(out["lqc_ray"], flush=True)
    out["closed_frw"] = closed_frw_counterexample(); print(out["closed_frw"], flush=True)
    okp, out["power_by_compactness"] = power_audit()
    for r in out["power_by_compactness"]: print(r)
    out["fraction_table"] = [dict(C_i=C, min_fractional_loss=1 - 1 / C) for C in (1.0, 1.01, 1.1, 1.5, 2.0, 5.0, 10.0, 100.0)]
    out["window"] = dict(E154="dv = B_max / kappa_- (energy density ~ e^{2 kappa dv})", E162_code="same", C29_memo="2 B_max / kappa_- (text error)")
    out["verdict"] = dict(E174a=out["identity"], E174b=out["lqc_ray"]["ok"], E174c=out["closed_frw"]["ok"], E174d=bool(okp))
    # POST HOC: E174c FAILED as registered: the registered start (eta = 1.25 pi, chi = 0.6) is NOT trapped (C = 0.37) — set-up error.
    # Re-run with a trapped start chosen analytically: eta = 1.1 pi (early contraction), chi = 1.5 (C = 1.02).
    out["closed_frw_posthoc"] = closed_frw_counterexample(1.1 * math.pi, 1.5); print(out["closed_frw_posthoc"])
    out["verdict"]["posthoc_E174c_trapped_start"] = out["closed_frw_posthoc"]["ok"]
    out["verdict"]["E174c_note"] = "FAILED as registered: registered start sphere untrapped (C = 0.37); post-hoc trapped start"
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E174_defocusing_audit.json"), "w"), indent=1, default=float)
