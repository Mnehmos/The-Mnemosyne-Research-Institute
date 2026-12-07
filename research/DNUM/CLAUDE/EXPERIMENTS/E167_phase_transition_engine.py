"""
CLAUDE-DNUM E167 — gravitational phase-transition engine (PRS16 §V / VO12 §9). Homogeneous coupled model, closed FRW ball
(comoving boundary chi_b) inside which collapse restores a symmetry, raising the vacuum energy, followed by an Einstein–Cartan
spin–torsion bounce. 8 pi G = 1 (NEON units), k = +1.

Matter (conservative by construction, single action):
  symmetron sigma: V(sigma) = V0 - mu^2 sigma^2/2 + lam sigma^4/4, V0 = mu^4/(4 lam) (V(v) = 0, v = mu/sqrt(lam));
  dust with sigma-dependent mass A(sigma) = 1 + sigma^2/(2 Mc^2): rho_m = A(sigma) n, n = n0 a^-3, p_m = 0;
  spin fluid: rho_s = p_s = -B a^-6 (Weyssenhoff average, as CI18).
  V_eff = V + n sigma^2/(2 Mc^2): symmetric phase (sigma -> 0, vacuum energy V0 switched ON) for n > n_t = mu^2 Mc^2.
  sigma'' + 3H sigma' + V'(sigma) + n sigma/Mc^2 = 0;  3H^2 = sigma'^2/2 + V + A n - B a^-6 - 3/a^2;
  Hdot = -(sigma'^2 + A n - 2 B a^-6)/2 + 1/a^2.  Energy exchange dust<->field: d(A n a^3)/dt = n a^3 A'(sigma) sigma'.
Outcomes (homogeneous interior, single bounce followed, NO multicycle): sustained expansion (>= 30 e-folds after the bounce);
  recollapse (second turnaround; not followed further: VO12 forbids multicycle runs); singular-collapse guard (a < e^-8).
Boundary (comoving chi_b): C = (adot^2 + 1) sin^2 chi_b, p_b = total pressure; classification per chi_b:
  re-expansion into parent (never trapped, recollapses or re-expands with C < 1),
  temporary trapped region (C > 1 while Rdot < 0, then anti-trapped after the bounce: black-to-white; inner apparent horizon by
  the regular-centre lemma; E166 budget applies),
  sustained cosmological expansion (anti-trapped, w -> -1; junction obstruction E157/E163 applies).
Causality (identity): H R_b = adot sin chi_b = sqrt(C - sin^2 chi_b). A transition front launched at the centre at speed <= c needs
  time >= R_b to reach the boundary; the homogeneous model assumes it happens everywhere within the transition duration dt_tr
  (time for sigma to fall from 0.9 v to 0.1 v). Required front speed  v_req = R_b / dt_tr  (c = 1).
PRE-REGISTERED:
 E167a  Friedmann constraint residual |3H^2 - rho + 3/a^2| / (|rho| + 3/a^2) < 1e-8 throughout every run.
 E167b  every sustained-expansion run: boundary anti-trapped for all chi_b in {0.05, 0.3, 0.8, 1.3} and p_b/rho < -0.9 at the end.
 E167c  identity H R_b = sqrt(C - sin^2 chi_b) to 1e-10 (all runs, all chi_b).
 E167d  for every chi_b whose boundary is trapped before the bounce, v_req > 1 (the homogeneous transition is acausal there).
Output: DATA/E167_phase_transition_engine.json
"""
import json, os, math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
CHI = (0.05, 0.3, 0.8, 1.3)


def model(mu, lam, Mc2, n0=3.0, B=0.08):
    V0 = mu**4 / (4 * lam); v = mu / math.sqrt(lam)
    V = lambda s: V0 - mu * mu * s * s / 2 + lam * s**4 / 4
    dV = lambda s: -mu * mu * s + lam * s**3
    A = lambda s: 1 + s * s / (2 * Mc2)
    def rho_p(al, s, sd):
        n = n0 * math.exp(-3 * al); sp_ = B * math.exp(-6 * al)
        return 0.5 * sd * sd + V(s) + A(s) * n - sp_, 0.5 * sd * sd - V(s) - sp_
    def rhs(t, y):
        al, H, s, sd = y
        n = n0 * math.exp(-3 * al)
        return [H, -0.5 * (sd * sd + A(s) * n - 2 * B * math.exp(-6 * al)) + math.exp(-2 * al),
                sd, -3 * H * sd - dV(s) - n * s / Mc2]
    return dict(V0=V0, v=v, V=V, A=A, rho_p=rho_p, rhs=rhs, n0=n0, B=B, nt=mu * mu * Mc2)


def run(mu, lam, Mc2, efolds=30.0, tmax=400.0):
    md = model(mu, lam, Mc2); v = md["v"]
    f = lambda a: md["A"](v) * md["n0"] / a**3 - md["B"] / a**6 - 3 / a**2
    ag = np.geomspace(0.05, 50, 20001); fv = np.array([f(x) for x in ag])
    idx = [i for i in range(len(ag) - 1) if fv[i] > 0 >= fv[i + 1]]
    if not idx: return None
    a0 = brentq(f, ag[idx[0]], ag[idx[0] + 1], xtol=1e-15); al0 = math.log(a0)
    y0 = [al0, 0.0, v * (1 - 1e-9), 0.0]
    state = dict(bounced=False, al_b=None)
    def ev_big(t, y): return y[0] - (state["al_b"] if state["al_b"] is not None else 1e9) - efolds
    ev_big.terminal = True
    def ev_small(t, y): return y[0] + 8
    ev_small.terminal = True
    def ev_H(t, y): return y[1]
    # integrate in segments: until bounce (H crosses 0 upward), then until 30 e-folds or second turnaround
    s1 = solve_ivp(md["rhs"], (0, tmax), y0, method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.01,
                   events=[(lambda t, y: y[1] if t > 1e-6 else -1.0), ev_small], dense_output=True)
    ev_up = lambda t, y: y[1]; ev_up.direction = 1; ev_up.terminal = True
    s1 = solve_ivp(md["rhs"], (0, tmax), y0, method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.01, events=[ev_up, ev_small], dense_output=True)
    if len(s1.t_events[0]) == 0:
        return dict(mu=mu, lam=lam, Mc2=Mc2, outcome="no bounce (guard or tmax)", V0=md["V0"], nt=md["nt"])
    tb = s1.t_events[0][0]; yb = s1.y_events[0][0]
    state["al_b"] = yb[0]
    ev_dn = lambda t, y: y[1]; ev_dn.direction = -1; ev_dn.terminal = True
    ev_N = lambda t, y: y[0] - state["al_b"] - efolds; ev_N.terminal = True
    s2 = solve_ivp(md["rhs"], (tb, tb + tmax), yb + np.array([0, 1e-14, 0, 0]), method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.01,
                   events=[ev_dn, ev_N], dense_output=True)
    outcome = "sustained expansion" if len(s2.t_events[1]) else ("recollapse (second turnaround; not followed)" if len(s2.t_events[0]) else "undetermined (tmax)")
    t = np.concatenate([s1.t, s2.t[1:]]); Y = np.concatenate([s1.y, s2.y[:, 1:]], axis=1)
    al, H, s, sd = Y; a = np.exp(al); ad = a * H
    rho, p = np.array([md["rho_p"](x, y_, z) for x, y_, z in zip(al, s, sd)]).T
    ham = np.abs(3 * H**2 - rho + 3 / a**2) / (np.abs(rho) + 3 / a**2)
    kb = len(s1.t) - 1
    # transition timing: sigma from 0.9 v to 0.1 v during the collapse
    try:
        i9 = next(i for i in range(kb) if s[i] < 0.9 * md["v"]); i1 = next(i for i in range(i9, kb) if s[i] < 0.1 * md["v"])
        dt_tr = float(t[i1] - t[i9]); t_tr = float(t[i9])
    except StopIteration:
        dt_tr = None; t_tr = None
    bnds = []
    for chi in CHI:
        sn = math.sin(chi); C = (ad**2 + 1) * sn * sn; Rb = a * sn; Rd = ad * sn
        ident = np.abs(H * Rb - np.sqrt(np.maximum(C - sn * sn, 0))) / (np.abs(H * Rb) + 1e-300)
        ident = float(np.max(np.where(np.abs(H * Rb) > 1e-6, ident, 0)))
        ident_abs = np.abs(np.abs(H * Rb) - np.sqrt(np.maximum(C - sn * sn, 0))) / (np.abs(H * Rb) + 1e-300)
        ident_abs = float(np.max(np.where(np.abs(H * Rb) > 1e-6, ident_abs, 0)))
        trapped_before = bool(np.any((C[:kb] > 1) & (Rd[:kb] < 0)))
        anti_after = bool(np.any((C[kb:] > 1) & (Rd[kb:] > 0)))
        anti_end = bool(C[-1] > 1 and Rd[-1] > 0)
        if outcome == "sustained expansion":
            cls = "sustained expansion (anti-trapped boundary; junction obstruction E157/E163)" if anti_end else "sustained expansion, boundary untrapped (!)"
        elif trapped_before:
            cls = "temporary trapped region (black-to-white; inner AH; E166 budget)" if anti_after else "trapped; no anti-trapping in followed window"
        else:
            cls = "re-expansion into parent (no trapping)"
        vreq = (float(Rb[int(np.searchsorted(t, t_tr))]) / dt_tr) if dt_tr else None
        bnds.append(dict(chi_b=chi, trapped_before_bounce=trapped_before, anti_trapped_after=anti_after, anti_trapped_end=anti_end,
                         p_over_rho_end=float(p[-1] / rho[-1]), classification=cls, identity_err=ident, identity_err_abs=ident_abs, v_req=vreq))
    return dict(mu=mu, lam=lam, Mc2=Mc2, V0=md["V0"], nt=md["nt"], a0=a0, outcome=outcome,
                efolds_after_bounce=float(al[-1] - state["al_b"]), max_ham=float(ham.max()), t_transition=t_tr, dt_transition=dt_tr,
                sigma_at_bounce_over_v=float(s[kb] / md["v"]), rho_plus_p_at_bounce=float(rho[kb] + p[kb]), boundaries=bnds)


if __name__ == "__main__":
    out = dict(experiment="E167")
    runs = []
    for mu in (0.3, 0.6):
        for lam_f in (1 / 100, 1 / 20, 1 / 4):
            for nt in (5.0, 20.0):
                lam = mu * mu * lam_f; Mc2 = nt / (mu * mu)
                r = run(mu, lam, Mc2)
                if r is None: continue
                runs.append(r)
                print({k: v for k, v in r.items() if k != "boundaries"}, flush=True)
                for b in r.get("boundaries", []): print("   ", b)
    out["runs"] = runs
    ok = [r for r in runs if "boundaries" in r]
    sus = [r for r in ok if r["outcome"] == "sustained expansion"]
    tb = [(r, b) for r in ok for b in r["boundaries"] if b["trapped_before_bounce"]]
    out["verdict"] = dict(
        E167a=bool(all(r["max_ham"] < 1e-8 for r in ok)),
        E167b=bool(all(all(b["anti_trapped_end"] and b["p_over_rho_end"] < -0.9 for b in r["boundaries"]) for r in sus)) if sus else None,
        E167c=bool(all(b["identity_err"] < 1e-10 for r in ok for b in r["boundaries"])),
        E167d=bool(all(b["v_req"] is not None and b["v_req"] > 1 for r, b in tb)) if tb else None,
        n_runs=len(runs), n_sustained=len(sus), outcomes=sorted({r["outcome"] for r in runs}))
    # POST HOC: E167c FAILED as registered: H R_b is negative during contraction, the identity is |H R_b| = sqrt(C - sin^2 chi_b)
    # (all registered errors were exactly 2 = sign flip). E167d returned false because v_req is undefined where the transition did not
    # complete before the bounce (sigma never fell below 0.1 v); restricted to completed transitions. E167a failed for the one run that
    # hit tmax (residual 8e-5; long integration drift) — kept.
    out["verdict"]["posthoc_E167c_abs"] = bool(all(b["identity_err_abs"] < 1e-10 for r in ok for b in r["boundaries"]))
    done = [(r, b) for r, b in tb if b["v_req"] is not None]
    out["verdict"]["posthoc_E167d_completed_transitions"] = bool(all(b["v_req"] > 1 for r, b in done)) if done else None
    out["verdict"]["n_trapped_with_completed_transition"] = len(done)
    out["verdict"]["E167a_failed_runs"] = [dict(mu=r["mu"], lam=r["lam"], Mc2=r["Mc2"], outcome=r["outcome"], max_ham=r["max_ham"]) for r in ok if r["max_ham"] >= 1e-8]
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E167_phase_transition_engine.json"), "w"), indent=1)
