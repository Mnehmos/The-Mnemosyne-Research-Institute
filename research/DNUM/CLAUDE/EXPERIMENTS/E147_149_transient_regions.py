"""
CLAUDE-DNUM E147 / E148 / E149 — compact (temporary) trapped regions: classical ray focusing, the amplification budget
B = int kappa_- dv, and a 2-D Polyakov estimate of the observer-frame stress-energy (PRS13 / VO10 items 5–7).

LITERATURE STATUS: Carballo-Rubio, Di Filippo, Liberati, Visser, PRD 114, 104008 (2026), doi 10.1103/6jvv-wyyy and McMaken,
PRD 107, 125023 (2023), doi 10.1103/PhysRevD.107.125023 are NOT accessible from this session (network policy 403). Only the
principal's abstract-level summary is available. Everything below is an INDEPENDENT toy reproduction of the qualitative
claims; it is labelled INCOMPLETE as a literature reproduction (their specific metrics, states and numbers are not reproduced).

Toy geometries (ingoing coordinates ds^2 = -f dv^2 + 2 dv dr, units of the horizon-scale length, L = 1, c = 1):
  x = r - c,  s(v) = s_max sin(pi v / V) on 0 < v < V and 0 outside   (trapped region compact: it exists only for 0 < v < V)
  ORDINARY      f_o  = (x^2 - s^2)(r^2 + L^2) / (r^4 + L^4)        inner horizon r_- = c - s, simple root, kappa_- = s(r_-^2+L^2)/(r_-^4+L^4)
  INNER-EXTREMAL f_ie = (x + s)^3 (x - s) / (r^4 + L^4)            inner horizon r_- = c - s, triple root, kappa_- = 0
  Both: f -> 1 at infinity, f(0) > 0 (regular-core type), horizons merge (s -> 0) at v = V.
Diagnostics along each outgoing ray dr/dv = f/2:
  q(v) = exp(-1/2 int d_r f dv)  — the blueshift factor of the ingoing flux crossing the ray (inverse ray-separation factor;
          identical to the DTR factor of E145: f2 = q f1).
  B(V) = int_0^V kappa_-(v) dv  (principal's budget).
  Polyakov (2-D, conformal scalar, quasi-static Unruh-type in-state with t_v = 0):  T_vv = (2 f f'' - f'^2)/(192 pi)  [hbar = 1],
          observer-frame estimate E = |T_vv| q^2  (frame factor (dv/dV)^2 ∝ q^2). Labelled ESTIMATE (quasi-static state, 2-D).
PRE-REGISTERED:
 H147a (finite)   every ray has finite q after the region disappears, for both geometries.
 H147b (ordinary vs extremal) ordinary: max ln q grows linearly in V; inner-extremal: max ln q grows like a power of ln V
                  (slope d ln q_max / d ln V <= 2 for V in [10, 160]) — 'polynomial, not exponential'.
 H148a (budget)   ordinary: |max_rays ln q - B| <= 0.25 B + 3 for V in {5,...,160}  (B is the right exponent to O(1)·B).
 H149a (RSET)     ordinary: ln max E grows like 2B (slope in V within 25 % of 2 dB/dV); inner-extremal: max E grows at most
                  polynomially in V (log-log slope < 6).
Output: DATA/E147_149_transient_regions.json
"""
import json, os, math
import numpy as np
from scipy.integrate import solve_ivp, quad
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
C, L, SMAX = 1.0, 1.0, 0.8


SCHED = "sine"


def s_of(v, V):
    if not 0 < v < V:
        return 0.0
    if SCHED == "sine":
        return SMAX * math.sin(math.pi * v / V)
    return SMAX * min(1.0, v, V - v)              # "plateau": unit-width linear ramps, static horizons in between (post hoc)


def geom(kind):
    if kind == "ordinary":
        def f(r, s):
            x = r - C; return (x * x - s * s) * (r * r + L * L) / (r**4 + L**4)
    else:
        def f(r, s):
            x = r - C; return (x + s)**3 * (x - s) / (r**4 + L**4)
    def fr(r, s, h=1e-6):
        return (f(r + h, s) - f(r - h, s)) / (2 * h)
    def frr(r, s, h=1e-4):
        return (f(r + h, s) - 2 * f(r, s) + f(r - h, s)) / h**2
    return f, fr, frr


def kappa_minus(kind, s):
    if kind != "ordinary" or s <= 0:
        return 0.0
    rm = C - s
    return s * (rm * rm + L * L) / (rm**4 + L**4)


def budget(kind, V):
    return quad(lambda v: kappa_minus(kind, s_of(v, V)), 0, V, limit=200)[0]


def ray(kind, V, r0, v_end_factor=1.5):
    f, fr, frr = geom(kind)
    def rhs(v, y):
        s = s_of(v, V); return [f(y[0], s) / 2, -fr(y[0], s) / 2]
    sol = solve_ivp(rhs, (0, V * v_end_factor), [r0, 0.0], rtol=1e-10, atol=1e-13, dense_output=True, max_step=V / 400)
    vs = np.linspace(0, V * v_end_factor, 1200)
    Y = sol.sol(vs)
    lnq = Y[1]
    Tvv = np.array([abs(2 * f(r, s_of(v, V)) * frr(r, s_of(v, V)) - fr(r, s_of(v, V))**2) / (192 * math.pi) for v, r in zip(vs, Y[0])])
    lnE = np.log(np.maximum(Tvv, 1e-300)) + 2 * lnq
    return dict(r0=r0, final_r=float(Y[0][-1]), final_lnq=float(lnq[-1]), max_lnq=float(lnq.max()), max_lnE=float(lnE.max()))


def scan(kind, V, n=60):
    # rays launched at v = 0 (no trapped region yet); the ones that end up hugging r_- start just inside r = c
    r0s = list(np.linspace(0.05, 2.5, n)) + list(C - np.logspace(-6, -0.3, n))
    rows = [ray(kind, V, r0) for r0 in r0s]
    best = max(rows, key=lambda x: x["max_lnq"])
    # refine around the best starting radius
    lo, hi = best["r0"] * (1 - 0.05), best["r0"] * (1 + 0.05)
    for _ in range(2):
        rr = [ray(kind, V, r0) for r0 in np.linspace(lo, hi, 25)]
        b2 = max(rr, key=lambda x: x["max_lnq"])
        if b2["max_lnq"] > best["max_lnq"]:
            best = b2
        w = (hi - lo) / 10; lo, hi = best["r0"] - w, best["r0"] + w
        rows += rr
    return dict(kind=kind, V=V, B=budget(kind, V), max_lnq=best["max_lnq"], best_r0=best["r0"],
                max_lnE=max(x["max_lnE"] for x in rows), all_final_finite=bool(all(math.isfinite(x["final_lnq"]) for x in rows)))


if __name__ == "__main__":
    out = dict(experiment="E147_149", literature="Carballo-Rubio et al. 2026 and McMaken 2023 not accessed (403); INCOMPLETE reproduction")
    Vs = [5, 10, 20, 40, 80, 160]
    res = {k: [] for k in ("ordinary", "inner_extremal")}
    for kind in res:
        for V in Vs:
            r = scan(kind, V); res[kind].append(r)
            print(kind, V, "B %.3f" % r["B"], "max ln q %.3f" % r["max_lnq"], "max ln E %.3f" % r["max_lnE"], "r0 %.6f" % r["best_r0"], flush=True)
    out["runs"] = res
    o, e = res["ordinary"], res["inner_extremal"]
    sl = lambda xs, ys: float(np.polyfit(xs, ys, 1)[0])
    slope_o = sl([x["V"] for x in o[2:]], [x["max_lnq"] for x in o[2:]])
    slope_B = sl([x["V"] for x in o[2:]], [x["B"] for x in o[2:]])
    slope_e_loglog = sl([math.log(x["V"]) for x in e[1:]], [x["max_lnq"] for x in e[1:]])   # ln q vs ln V: q ~ V^slope
    slope_Eo = sl([x["V"] for x in o[2:]], [x["max_lnE"] for x in o[2:]])
    slope_Ee = sl([math.log(x["V"]) for x in e[1:]], [x["max_lnE"] for x in e[1:]])
    out["fits"] = dict(ordinary_dlnq_dV=slope_o, dB_dV=slope_B, extremal_dlnq_dlnV=slope_e_loglog,
                       ordinary_dlnE_dV=slope_Eo, extremal_dlnE_dlnV=slope_Ee)
    out["verdict"] = dict(
        H147a=bool(all(x["all_final_finite"] for x in o + e)),
        H147b=bool(slope_o > 0 and 0 <= slope_e_loglog <= 2),
        H148a=bool(all(abs(x["max_lnq"] - x["B"]) <= 0.25 * x["B"] + 3 for x in o)),
        H149a=bool(abs(slope_Eo / (2 * slope_B) - 1) < 0.25 and slope_Ee < 6))
    # POST HOC (added after H147b failed): the sine schedule moves r_- = c - s(v) at every v. For a triple root with
    # f ≈ -a d^3 near r_- (a = 2 s/(r_-^4+L^4)), a moving horizon is tracked at d ~ (|rdot_-|/a)^{1/3}, giving an effective
    # focusing rate kappa_eff = (3/2) a^{1/3} |rdot_-|^{2/3} > 0 even though kappa_- = 0. Test: (i) fit of ln q_max(V);
    # (ii) plateau schedule (static horizons except unit ramps) should give polynomial growth, ln q ≈ (3/4) ln V + const.
    Vv = np.array([x["V"] for x in e], float); qq = np.array([x["max_lnq"] for x in e])
    fitp = {}
    for p in (0.25, 1 / 3, 0.5, 0.6):
        A = np.vstack([np.ones_like(Vv), Vv**p]).T; c_, res_, _, _ = np.linalg.lstsq(A, qq, rcond=None); fitp[str(round(p, 3))] = float(res_[0])
    def keff_budget(V):
        def g(v):
            s = s_of(v, V); rm = C - s; a = 2 * s / (rm**4 + L**4); h = 1e-6
            rdot = abs(s_of(v + h, V) - s_of(v - h, V)) / (2 * h)
            return 1.5 * a**(1 / 3) * rdot**(2 / 3) if s > 0 else 0.0
        return quad(g, 0, V, limit=400)[0]
    out["posthoc_sine_extremal"] = dict(residual_by_power=fitp, kappa_eff_budget=[dict(V=x["V"], B_eff=keff_budget(x["V"]), max_lnq=x["max_lnq"]) for x in e])

    SCHED = "plateau"
    pl = {k: [scan(k, V, n=40) for V in (10, 20, 40, 80, 160)] for k in ("ordinary", "inner_extremal")}
    SCHED = "sine"
    out["posthoc_plateau"] = pl
    pe = pl["inner_extremal"]; po = pl["ordinary"]
    out["fits"]["plateau_extremal_dlnq_dlnV"] = sl([math.log(x["V"]) for x in pe[1:]], [x["max_lnq"] for x in pe[1:]])
    out["fits"]["plateau_ordinary_dlnq_dV"] = sl([x["V"] for x in po[1:]], [x["max_lnq"] for x in po[1:]])
    out["fits"]["plateau_dB_dV"] = sl([x["V"] for x in po[1:]], [x["B"] for x in po[1:]])
    out["verdict"]["posthoc_plateau_extremal_polynomial"] = bool(out["fits"]["plateau_extremal_dlnq_dlnV"] < 2)
    print([(x["V"], round(x["max_lnq"], 3)) for x in pe], [(x["V"], round(x["B"], 2), round(x["max_lnq"], 2)) for x in po])
    print(out["posthoc_sine_extremal"])
    print(json.dumps(out["fits"], indent=1)); print(json.dumps(out["verdict"], indent=1))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E147_149_transient_regions.json"), "w"), indent=1)
