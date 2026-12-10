"""
CLAUDE-DNUM E155 — generalised degenerate-horizon focusing (PRS15 §5 / VO11 item 5).

Toy family (ingoing coordinates, L = 1, c = 1, x = r - c):
   f_p = (x + s)^p (x - s) / (r^{p+1} + L^{p+1}),  p odd,   inner horizon r_- = c - s of order p,   s = s(v).
Near r_-: f ≈ -A d^p with d = r - r_- and A = 2 s / (r_-^{p+1} + L^{p+1}).
Tracking (derived): d' = -(A/2) d^p - rdot_-; steady tracking d* = (2|rdot_-|/A)^{1/p} on the side r_- moves AWAY from
(rays trail the moving horizon; CP27 C27-1 wording 'towards which r_- moves' was wrong, erratum E-CP28-4);
focusing rate -1/2 d_r f = (p/2) A d^{p-1}  =>  kappa_eff = (p/2) A^{1/p} (2 |rdot_-|)^{(p-1)/p}   (principal's formula).
CP27 C27-4 used d* = (|rdot|/a)^{1/3}, i.e. dropped the 1/2 in d' = f/2: coefficient low by 2^{2/3} for p = 3 (erratum E-CP28-3).
Slow schedule rdot ~ s_max/V  =>  int kappa_eff dv ~ V^{1/p}.
Structural stability (derived): a p-fold root of f = 1 - 2m(r)/r needs m(r_-) = r_-/2, m'(r_-) = 1/2, m^(k)(r_-) = 0 for
k = 2..p-1 (codimension p-1). A perturbation eps g(r) leaves one simple real root with d^p = eps g/A and
kappa = (p/2) A^{1/p} |eps g|^{(p-1)/p}: degeneracy is lost generically, but kappa is parametrically small.
The DNUM exterior m = M - beta/(2 r^3) has m'' = -6 beta/r^5 != 0, so p <= 2 there (p = 2 only at the merger M = M_crit).
PRE-REGISTERED:
 E155a  constant-velocity tracking test (s linear in v, slow): measured d ln q/dv / kappa_eff in [0.95, 1.05] for p = 1, 3, 5, 7;
        and the CP27 coefficient (without 2^{(p-1)/p}) fails this for p >= 3.
 E155b  sine schedule, V in [10, 1e4]: int kappa_eff dv fits V^{1/p} (log-log slope within 0.05 of 1/p) for p = 3, 5, 7.
 E155c  max-over-rays ln q (sine schedule) has log-log slope within 0.1 of 1/p at the largest V for p = 3 (i.e. the CP27
        sqrt(V) behaviour was a pre-asymptotic window).
 E155d  perturbed p-fold root: kappa(eps)/[(p/2)A^{1/p}|eps g|^{(p-1)/p}] in [0.95, 1.05] for eps -> 0 (p = 3, 5, 7).
 E155e  CP27 static-plateau exponent V^{3.1–3.4}: phase decomposition of ln q (ramp-up, plateau, ramp-down, after) attributes
        it; prediction: plateau part grows like (p/(p-1)) ln V for the approach phase, the ramps contribute the excess.
Output: DATA/E155_degenerate_focusing.json
"""
import json, os, math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
C, L = 1.0, 1.0


def fp(p):
    def f(r, s):
        x = r - C; return (x + s)**p * (x - s) / (r**(p + 1) + L**(p + 1))
    def fr(r, s, h=1e-7):
        return (f(r + h, s) - f(r - h, s)) / (2 * h)
    return f, fr


def Acoef(p, s):
    rm = C - s
    return 2 * s / (rm**(p + 1) + L**(p + 1))


def keff(p, s, rdot):
    return 0.5 * p * Acoef(p, s)**(1 / p) * (2 * abs(rdot))**((p - 1) / p)


def integrate_ray(p, sfun, r0, v0, v1, n=4000):
    f, fr = fp(p)
    rhs = lambda v, y: [f(y[0], sfun(v)) / 2, -fr(y[0], sfun(v)) / 2]
    sol = solve_ivp(rhs, (v0, v1), [r0, 0.0], rtol=1e-11, atol=1e-14, dense_output=True, max_step=(v1 - v0) / 500)
    vs = np.linspace(v0, v1, n); Y = sol.sol(vs)
    return vs, Y[0], Y[1]


SDOT = {1: 1e-4, 3: 1e-6, 5: 1e-9, 7: 1e-12}   # (first run used sdot = 1e-4 for all p: for p = 5, 7 the span 60/kappa_eff moved
                                               #  s by O(1), leaving the near-horizon regime; failed run kept in the log, C28-3)


def tracking_test(p, s0=0.5, sdot=None, span=None):
    """s = s0 + sdot (v - v0): r_- moves inward at |rdot| = sdot; ray starts on the trapped side (r > r_-) near r_-"""
    sdot = sdot or SDOT[p]
    sfun = lambda v: s0 + sdot * v
    A = Acoef(p, s0); dstar = (2 * sdot / A)**(1 / p)
    span = span or 20 / keff(p, s0, sdot)
    vs, r, lnq = integrate_ray(p, sfun, C - s0 + 3 * dstar, 0, span)
    i0 = int(len(vs) * 0.6)
    rate = (lnq[-1] - lnq[i0]) / (vs[-1] - vs[i0])
    sm = sfun(0.8 * span)
    k_new = keff(p, sm, sdot); k_old = 0.5 * p * Acoef(p, sm)**(1 / p) * sdot**((p - 1) / p)
    dist = (r[-1] - (C - sfun(vs[-1]))) / ((2 * sdot / Acoef(p, sfun(vs[-1])))**(1 / p))
    return dict(p=p, sdot=sdot, delta_s=sdot * span, measured_rate=rate, kappa_eff=k_new, ratio_new=rate / k_new, ratio_CP27_form=rate / k_old,
                final_d_over_dstar=dist)


def sine_budget(p, V, smax=0.8):
    s = lambda v: smax * math.sin(math.pi * v / V)
    sd = lambda v: smax * math.pi / V * math.cos(math.pi * v / V)
    vs = np.linspace(1e-9, V - 1e-9, 20001)
    return float(np.trapezoid([keff(p, s(v), sd(v)) for v in vs], vs))


def sine_max_lnq(p, V, smax=0.8, n_r=40):
    s = lambda v: smax * math.sin(math.pi * v / V) if 0 < v < V else 0.0
    best = -1e9
    r0s = list(np.linspace(0.05, 0.95, n_r // 2)) + list(C - np.logspace(-5, -0.5, n_r // 2))
    for r0 in r0s:
        vs, r, lnq = integrate_ray(p, s, r0, 0.0, 1.5 * V, n=3000)
        best = max(best, float(lnq.max()))
    return best


def perturbed(p, eps, s=0.5):
    """toy f_p(r, s) + eps g(r), g = 1/(r^{p+1}+L^{p+1}): simple real root near r_-, kappa = |f'|/2 there (numerical root, fd slope)"""
    f0, _ = fp(p)
    g = lambda r: 1 / (r**(p + 1) + L**(p + 1))
    f = lambda r: f0(r, s) + eps * g(r)
    rm = C - s; w = min(0.4, 3 * (eps / Acoef(p, s))**(1 / p))
    rt = brentq(f, rm - w, rm + w, xtol=1e-15)
    h = 1e-3 * (rt - rm) if rt != rm else 1e-9
    kap = abs((f(rt + h) - f(rt - h)) / (2 * h)) / 2
    return kap / (0.5 * p * Acoef(p, s)**(1 / p) * abs(eps * g(rm))**((p - 1) / p))


def plateau_phases(p=3, V=80, smax=0.8, r0=0.047):
    s = lambda v: smax * min(1.0, v, V - v) if 0 < v < V else 0.0
    vs, r, lnq = integrate_ray(p, s, r0, 0.0, 1.5 * V, n=6000)
    at = lambda v: float(np.interp(v, vs, lnq))
    return dict(V=V, after_rampup=at(1.0), end_plateau=at(V - 1), end_rampdown=at(V), max=float(lnq.max()), final=float(lnq[-1]))


def plateau_noremnant(p=3, V=80, smax=0.8, n_r=40):
    """E155e (registered after the phase decomposition showed most of ln q accrues AFTER the merger): in the toy, s = 0 after V
    leaves f = x^{p+1}/(...) with an ETERNAL order-(p+1) touching root at r = c, which keeps focusing rays forever (artefact).
    Here the post-merger geometry is f = (x^2 + u^2)^{(p+1)/2}/(...), u = smax min(1, v - V): no root after the merger.
    Prediction: max ln q over rays grows like (p/2)(1/(p-1))... i.e. q ~ V^{p/(p-1)} from the static approach phase
    (p = 3: V^{3/2}); registered: log-log slope of max q in [1.2, 1.8] for p = 3."""
    def f_of(r, v):
        x = r - C
        if v <= V:
            sv = smax * min(1.0, v, V - v) if v > 0 else 0.0
            return (x + sv)**p * (x - sv) / (r**(p + 1) + L**(p + 1))
        u = smax * min(1.0, v - V)
        return (x * x + u * u)**((p + 1) / 2) / (r**(p + 1) + L**(p + 1))
    def rhs(v, y):
        h = 1e-7
        return [f_of(y[0], v) / 2, -(f_of(y[0] + h, v) - f_of(y[0] - h, v)) / (4 * h)]
    best = -1e9
    for r0 in list(np.linspace(0.05, 0.95, n_r // 2)) + list(C - np.logspace(-5, -0.5, n_r // 2)):
        sol = solve_ivp(rhs, (0, V + 3), [r0, 0.0], rtol=1e-11, atol=1e-14, max_step=0.05)
        best = max(best, float(sol.y[1].max()))
    return best


if __name__ == "__main__":
    out = dict(experiment="E155")
    tt = [tracking_test(p) for p in (1, 3, 5, 7)]
    for x in tt:
        print("track", {k: round(v, 4) if isinstance(v, float) else v for k, v in x.items()}, flush=True)
    out["tracking"] = tt
    Vs = [10, 30, 100, 300, 1000, 3000, 10000]
    sb = {p: [sine_budget(p, V) for V in Vs] for p in (1, 3, 5, 7)}
    slopes = {p: float(np.polyfit(np.log(Vs[2:]), np.log(sb[p][2:]), 1)[0]) for p in sb}
    out["sine_budget"] = dict(V=Vs, B_eff={str(p): v for p, v in sb.items()}, loglog_slope={str(p): v for p, v in slopes.items()})
    print("budget slopes", slopes, flush=True)
    Vq = [10, 40, 160, 640, 2560]
    mq = [sine_max_lnq(3, V) for V in Vq]
    sl_q = [math.log(mq[i + 1] / mq[i]) / math.log(Vq[i + 1] / Vq[i]) for i in range(len(Vq) - 1)]
    out["sine_max_lnq_p3"] = dict(V=Vq, max_lnq=mq, local_loglog_slopes=sl_q,
                                  B_eff_corrected=[sine_budget(3, V) for V in Vq])
    print("p=3 max ln q", mq, "local slopes", sl_q, flush=True)
    pert = {p: [perturbed(p, e) for e in (1e-6, 1e-9, 1e-12)] for p in (3, 5, 7)}
    out["perturbed_ratio"] = {str(p): v for p, v in pert.items()}; print("perturbed", pert, flush=True)
    ph = [plateau_phases(3, V) for V in (10, 20, 40, 80, 160)]
    out["plateau_phases_p3"] = ph; print("phases", ph, flush=True)
    Vn = [10, 20, 40, 80, 160, 320]
    pn = [plateau_noremnant(3, V) for V in Vn]
    sl_n = float(np.polyfit(np.log(Vn[2:]), pn[2:], 1)[0])
    out["plateau_noremnant_p3"] = dict(V=Vn, max_lnq=pn, dlnq_dlnV=sl_n); print("no-remnant plateau", pn, sl_n, flush=True)
    out["verdict"] = dict(
        E155e=bool(1.2 <= sl_n <= 1.8),
        E155a=bool(all(0.95 <= x["ratio_new"] <= 1.05 for x in tt) and all(not 0.95 <= x["ratio_CP27_form"] <= 1.05 for x in tt if x["p"] >= 3)),
        E155b=bool(all(abs(slopes[p] - 1 / p) < 0.05 for p in (3, 5, 7))),
        E155c=bool(abs(sl_q[-1] - 1 / 3) < 0.1),
        E155d=bool(all(0.95 <= v[-1] <= 1.05 for v in pert.values())))
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E155_degenerate_focusing.json"), "w"), indent=1)
