"""
CLAUDE-DNUM E112b — independent admissibility re-check of every E104 run-2 candidate (Verification Order 07, E112 part 2).

Rejection criteria fixed BEFORE the E104 result was read (C22-3). A candidate is a counterexample to kappa_DEC = 4/(5 ln 5)
only if ALL hold:
  (i)   every parameter strictly inside the E104 bounds;
  (ii)  independent re-integration (LSODA, stiff-capable; E104 used RK45; rtol 1e-10, own RHS and own decoding, not E104's evaluate) reproduces kappa;
  (iii) pointwise DEC on the envelope, u >= |z|, u >= |v|, u >= 0, and no horizon (x < 1), on a grid 4x finer than the
        optimiser's max_step;
  (iv)  surface DEC |P| <= sigma, sigma > 0 on both shells, computed from the Israel formulas with the re-integrated state;
  (v)   kappa < 4/(5 ln 5) - 1e-6.
Anything else is classified as a numerical artefact or as "no counterexample".
Output: DATA/E112b_verify_E104_candidates.json
Wording erratum (2026-12-06, PRS08): a configuration that exceeds the step budget or reaches x >= 0.9995 is UNRESOLVED, not
inadmissible. The x >= 0.9995 event is a SEARCH RESTRICTION of E104/E112b (the band 0.9995 <= x < 1 was never explored).
No row of the published output carries this verdict, so no result changes.
"""
import json, os, platform
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
K = 6
K0 = 4 / (5 * np.log(5))
BOUNDS = [(0.0, 0.999), (0.0, 1.0), (0.0, 3.0)] + [(-12, 3)] * K + [(-4, 4)] * K + [(0.0, 1.0)]


def israel(qm, zm, qp, zp):
    sig = 2 * (qm - qp)                                           # 8 pi R sigma
    P = (1 + qp**2 + zp) / (2 * qp) - (1 + qm**2 + zm) / (2 * qm)  # 8 pi R P
    return sig, P


def check(p, family, k_e104, x_plus_claimed=None):
    r = dict(family=family, kappa_E104=k_e104)
    r["strictly_in_bounds"] = bool(all(lo < v < hi or (lo == v == 0.0 and i in (2,)) for i, (v, (lo, hi)) in enumerate(zip(p, BOUNDS))))
    r["in_closed_bounds"] = bool(all(lo <= v <= hi for v, (lo, hi) in zip(p, BOUNDS)))
    x1, zf, S = p[0], p[1], p[2]
    lw, th, t_out = np.array(p[3:3 + K]), np.array(p[3 + K:3 + 2 * K]), p[3 + 2 * K]
    q1 = np.sqrt(1 - x1)
    zlo, zhi = (3 * q1 + 1) * (q1 - 1), 6 * q1 - 5 * q1**2 - 1
    if family == "tension": zhi = min(zhi, 0.0)
    if family == "pressure": zlo = max(zlo, 0.0)
    z1 = zlo + zf * (zhi - zlo)
    sig1, P1 = israel(1.0, 0.0, q1, z1)
    r["inner_shell"] = dict(sigma=float(sig1), P=float(P1), dec_margin=float(sig1 - abs(P1)))
    grid_min = dict(u_minus_absz=np.inf, u_minus_absv=np.inf, one_minus_x=np.inf)
    if S > 1e-6:
        ss = np.linspace(0, S, K); Wf = CubicSpline(ss, lw); Vf = CubicSpline(ss, th)

        def mats(s, x, z):        # NOTE: dz/ds at the sliding value is 0; |v| <= u is re-checked on the grid below
            w = 1e-9 if family == "stiff" else np.exp(np.clip(Wf(s), -30, 5))
            u = abs(z) + w; v = u * np.tanh(Vf(s))
            if family == "tension" and z >= 0: v = min(v, (u + z) * (x + z) / (4 * (1 - x)))   # E104 run-3 Filippov rule
            if family == "pressure" and z < 0: v = max(v, 0.0)
            return u, v

        def rhs(s, y):
            x, z, lnN, M = y; u, v = mats(s, x, z); one = 1 - x
            return [u - x, 2 * v - (u + z) * (x + z) / (2 * one), (x + z) / (2 * one), 0.5 * u * np.exp(s) / np.sqrt(one)]
        hz = lambda s, y: 0.9995 - y[0]; hz.terminal = True
        bz = lambda s, y: 1e4 - abs(y[1]); bz.terminal = True       # runaway z (E104's RK45 fails fast on these)
        cnt = [0]
        rhs0 = rhs

        def rhs(s, y):
            cnt[0] += 1
            if cnt[0] > 400000:
                raise RuntimeError("rhs budget")
            return rhs0(s, y)
        sol = None
        for meth in ("LSODA", "DOP853"):      # LSODA chatters at the tension/pressure v-clamp switch; DOP853 as fallback
            cnt[0] = 0
            try:
                sol = solve_ivp(rhs, (0, S), [x1, z1, 0.0, 0.0], method=meth, rtol=1e-10, atol=1e-13, dense_output=True,
                                max_step=S / 800, events=[hz, bz])
                r["integrator"] = meth
                break
            except RuntimeError:
                continue
        if sol is None:
            r["verdict"] = "re-integration exceeded rhs budget (both integrators): unresolved"; return r
        if sol.status != 0:
            r["verdict"] = "re-integration failed or near-horizon (x >= 0.9995): UNRESOLVED (not shown inadmissible; PRS08)"; return r
        for s in np.linspace(0, S, 3201):
            x, z = sol.sol(s)[:2]; u, v = mats(s, x, z)
            grid_min["u_minus_absz"] = min(grid_min["u_minus_absz"], u - abs(z))
            grid_min["u_minus_absv"] = min(grid_min["u_minus_absv"], u - abs(v))
            grid_min["one_minus_x"] = min(grid_min["one_minus_x"], 1 - x)
        xe, ze, lnNenv, Menv = sol.y[:, -1]
    else:
        xe, ze, lnNenv, Menv = x1, z1, 0.0, 0.0
    r["envelope_pointwise"] = {k: float(v) for k, v in grid_min.items()}
    qe = np.sqrt(1 - xe)
    qs = np.linspace(qe, 1e-4, 4000)
    sigs, Ps = israel(qe, ze, qs, 0.0)
    idx = np.flatnonzero(np.abs(Ps) <= sigs + 1e-13)
    if len(idx) == 0:
        r["verdict"] = "outer shell infeasible"; return r
    qp_grid = qs[idx[min(int(t_out * len(idx)), len(idx) - 1)]]
    # AMENDMENT (2026-12-06, after the first run-3 candidates; documented in C22-6): E104 encodes q+ as an INDEX into a
    # 4000-point grid of the DEC-feasible range, which is discontinuous in the integrated end state; a re-integration that
    # differs at 1e-8 can land one cell away and re-encode a NEIGHBOURING configuration. The claimed configuration is the
    # one with E104's reported x_plus, so verify that q+ directly (its DEC is re-checked below); the grid-derived value is
    # reported alongside. The criteria themselves are unchanged.
    qp = np.sqrt(1 - x_plus_claimed) if x_plus_claimed is not None else qp_grid
    r["q_plus_grid_vs_claimed"] = [float(qp_grid), float(qp)]
    sig2, P2 = israel(qe, ze, qp, 0.0)
    r["outer_shell"] = dict(sigma=float(sig2), P=float(P2), dec_margin=float(sig2 - abs(P2)), q_plus=float(qp))
    R = np.exp(S)
    Mp = (1 - q1) + Menv + R * (qe - qp); lnD = -np.log(qp) + lnNenv
    k = Mp / lnD
    r.update(kappa_independent=float(k), rel_diff=float(abs(k - k_e104) / k_e104), D=float(np.exp(lnD)),
             Mp_split=[float(1 - q1), float(Menv), float(R * (qe - qp))], S=float(S))
    ok_env = (grid_min["u_minus_absz"] >= -1e-12 and grid_min["u_minus_absv"] >= -1e-12 and grid_min["one_minus_x"] > 0) if S > 1e-6 else True
    ok_sh = sig1 >= -1e-14 and r["inner_shell"]["dec_margin"] >= -1e-12 and sig2 >= -1e-14 and r["outer_shell"]["dec_margin"] >= -1e-12
    r["admissible"] = bool(r["in_closed_bounds"] and ok_env and ok_sh)
    r["reproduced"] = bool(r["rel_diff"] < 1e-6)
    r["counterexample"] = bool(r["admissible"] and r["strictly_in_bounds"] and r["reproduced"] and k < K0 - 1e-6)
    r["verdict"] = "COUNTEREXAMPLE" if r["counterexample"] else ("admissible, kappa >= kappa0 - 1e-6" if r["admissible"] and k >= K0 - 1e-6
                                                                   else "not a counterexample")
    return r


if __name__ == "__main__":
    d = json.load(open(os.path.join(ROOT, "DATA", "E104_kappa_conjecture_hybrid.json")))
    rows = [dict(seed=c["seed"], **check(c["params"], c["family"], c["kappa_fine"], (c["detail"] or {}).get("x_plus")))
            for c in d["C_search"]]
    for r in rows:
        print(r["family"], r["seed"], r.get("kappa_E104"), r.get("kappa_independent"), r.get("verdict"), flush=True)
    out = dict(experiment="E112b", python=platform.python_version(), kappa0=K0, rows=rows,
               any_counterexample=any(r.get("counterexample") for r in rows),
               min_kappa_admissible=min((r["kappa_independent"] for r in rows if r.get("admissible")), default=None))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E112b_verify_E104_candidates.json"), "w"), indent=1, default=float)
