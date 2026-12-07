"""
CLAUDE-DNUM E166 — dynamical horizon classification in a compact trapped region (PRS16 §VI.1 / VO12 §8).

Model (Hayward 2006 type; paper UNREAD, construction recalled): ds^2 = -F dv^2 + 2 dv dr + r^2 dOmega^2,
   F(v,r) = 1 - 2 m(v) r^2 / (r^3 + 2 m(v) l^2),  m(v) = M S((v - v1)/D) (1 - S((v - v2)/D)),  S = smooth step.
Formation (m rises: positive ingoing energy), quasi-stationary phase of duration ~ v2 - v1, evaporation (m falls: negative
ingoing energy, d_v m < 0, which E162 shows is NECESSARY for outgoing rays to leave the trapped region).
Classification computed here:
  marginally trapped spheres / trapping horizons: F(v,r) = 0 (outer r_+, inner r_-); exist iff m > m_* = (3 sqrt3/4) l (static);
  event horizon: boundary of the past of future null infinity — present iff some outgoing ray never reaches r_far;
  Cauchy horizon: none if every outgoing ray from the regular centre reaches r_far (the trapped region is compact);
  inner-horizon blueshift: the DTR identity d ln q / dv = -(1/2) d_r F along outgoing rays (CP27 E145) gives
  B_ray = max ln q; compared with kappa_- (v2 - v1), kappa_- = |d_r F(r_-)|/2.
Causal diagram: outgoing rays launched from r = 0+ at v = u (label u), ingoing rays v = const; compactified
  U = arctan(u/s), V = arctan(v/s), T = V + U, Xc = V - U; trapped points (F < 0) shaded. This is a CALCULATED diagram (from
  integrated null geodesics), not a drawn one.
PRE-REGISTERED (toy units l = 1, M = 6, D = 1):
 E166a  static root count: two positive roots of F for m = 1.01 m_*, none for 0.99 m_*.
 E166b  durations v2 - v1 in {20, 40, 80, 160}: every outgoing ray launched at u in [0, v2 + 40] reaches r_far = 60 before v_end
        (no event horizon, no Cauchy horizon in the computed domain).
 E166c  max over rays of ln q grows linearly with duration with slope kappa_- (static value at m = M) within 10 %.
Output: DATA/E166_dynamical_horizons.json
"""
import json, os, math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
L = 1.0; M = 6.0; Dv = 1.0
mstar = 3 * math.sqrt(3) / 4 * L
S = lambda x: 0.5 * (1 + math.tanh(x))


def mfun(v, v1, v2):
    return M * S((v - v1) / Dv) * (1 - S((v - v2) / Dv))


def F(v, r, v1, v2):
    m = mfun(v, v1, v2)
    return 1 - 2 * m * r * r / (r**3 + 2 * m * L * L)


def dFdr(v, r, v1, v2):
    m = mfun(v, v1, v2); den = r**3 + 2 * m * L * L
    return -(4 * m * r * den - 2 * m * r * r * 3 * r * r) / den**2


def roots_static(m):
    f = lambda r: 1 - 2 * m * r * r / (r**3 + 2 * m * L * L)
    rs = np.geomspace(1e-3, 50, 200001); fv = np.array([f(x) for x in rs])
    return [brentq(f, rs[i], rs[i + 1]) for i in range(len(rs) - 1) if fv[i] * fv[i + 1] < 0]


def kappa_minus(m):
    rr = roots_static(m); rm = min(rr)
    h = 1e-6; f = lambda r: 1 - 2 * m * r * r / (r**3 + 2 * m * L * L)
    return abs(f(rm + h) - f(rm - h)) / (2 * h) / 2, rr


def rays(v1, v2, n=240, rfar=60.0):
    vend = v2 + 200.0
    us = np.linspace(0.0, v2 + 40.0, n)
    out = []
    for u in us:
        def rhs(v, y):
            r, lnq = y
            return [F(v, r, v1, v2) / 2, -0.5 * dFdr(v, r, v1, v2)]
        ev = lambda v, y: y[0] - rfar; ev.terminal = True
        s = solve_ivp(rhs, (u, vend), [1e-6, 0.0], rtol=1e-10, atol=1e-12, events=ev, max_step=0.25, dense_output=True)
        out.append(dict(u=float(u), escaped=bool(len(s.t_events[0]) > 0), v_escape=(float(s.t_events[0][0]) if len(s.t_events[0]) else None),
                        max_lnq=float(s.y[1].max()), v=s.t[::8].tolist(), r=s.y[0][::8].tolist()))
    return out


if __name__ == "__main__":
    out = dict(experiment="E166", m_star=mstar)
    out["static"] = dict(above=len(roots_static(1.01 * mstar)), below=len(roots_static(0.99 * mstar)))
    k, rr = kappa_minus(M); out["kappa_minus"] = k; out["static_roots_M"] = rr
    print(out["static"], k, rr, flush=True)
    res = []
    for dur in (20, 40, 80, 160):
        v1, v2 = 10.0, 10.0 + dur
        R = rays(v1, v2)
        # trapping horizon locus
        vs = np.linspace(0, v2 + 30, 400); th = []
        for v in vs:
            m = mfun(v, v1, v2)
            if m > mstar:
                rts = [x for x in roots_static(m)]
                th.append(dict(v=float(v), r_minus=min(rts), r_plus=max(rts)))
        trapped_v = [x["v"] for x in th]
        row = dict(duration=dur, all_escape=bool(all(x["escaped"] for x in R)), max_lnq=max(x["max_lnq"] for x in R),
                   trapped_interval=[min(trapped_v), max(trapped_v)] if trapped_v else None, n_rays=len(R))
        res.append(row); print(row, flush=True)
        if dur == 40:
            out["diagram_rays"] = [dict(u=x["u"], v=x["v"], r=x["r"]) for x in R[::4]]
            out["diagram_horizons"] = th
            out["diagram_v1v2"] = [v1, v2]
    out["runs"] = res
    d = np.array([x["duration"] for x in res]); B = np.array([x["max_lnq"] for x in res])
    slope = float(np.polyfit(d, B, 1)[0]); out["slope"] = slope
    out["verdict"] = dict(E166a=bool(out["static"]["above"] == 2 and out["static"]["below"] == 0),
                          E166b=bool(all(x["all_escape"] for x in res)),
                          E166c=bool(abs(slope / k - 1) < 0.10))
    print(slope, json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E166_dynamical_horizons.json"), "w"), indent=1)
