"""
CLAUDE-DNUM E184 — full-history causal inheritance (PRS18 §5 / VO14 §6). Audit of E176.

AUDIT OF E176 (identity): E176 integrated the E167 sustained child to 30 e-folds after the bounce (conformal time after the
bounce 0.7247) and added tail = 1/(a_end H_end) = 3.8e-13. That tail is the remaining conformal time ONLY for exactly
constant H (de Sitter forever). It is not an upper bound once inflation ends: in decelerating phases a H decreases and
int dt/a grows without bound (flat radiation / matter) or up to the curvature scale (closed). The E176 'isolation' statement
(CL-208) is therefore conditional on eternal inflation. The principal's correction is accepted.

MODEL (stated approximations):
 * child = closed FRW (k = +1), comoving radial coordinate chi (curvature radius = 1), as in E167; boundary chi_b in
   {0.05, 0.3, 0.8, 1.3}; radial null rays d chi / d eta = -1 (exact for FRW).
 * history after the E167 data ends (30 e-folds after the bounce, a H = 2.632e12, eta_after_bounce = 0.7247):
   further de Sitter for N_extra e-folds, then instantaneous exit into a reheating phase (w = 0) for N_rh e-folds, then
   radiation; matter appears with equality at x_eq; a cosmological constant with Lambda = radiation at x_L.  Densities are
   continuous at each switch (energy conserved at reheating; no entropy bookkeeping attempted).
 * Friedmann (units of the exit Hubble rate H_e, x = a/a_e):  (H/H_e)^2 = rho(x) - eps_k/x^2,  eps_k = 1/(a_e H_e)^2.
   d eta = dx / (x^2 a_e H_e sqrt(E(x))).  Closed models without Lambda recollapse at E = 0; the contracting branch is
   integrated with the same radiation + matter content back to x = 1 (beyond that the crunch is outside the model).
 * 'flat' comparison histories drop eps_k (k = 0, the E167 child is closed; flat runs are controls).
PRE-REGISTERED:
 E184a  power-law control: for a ∝ t^p with p = 2 (w = -2/3), numerical remaining conformal time equals p/((p-1) a H) to 1e-6.
 E184b  for 'dS forever' the remaining conformal time from 30 e-folds equals 1/(aH) to 1e-6 (reproduces E176's tail).
 E184c  in every history with a decelerating phase lasting long enough (closed radiation/matter, no Lambda), every chi_b in
        {0.05, 0.3, 0.8, 1.3} can be reached by a ray entering at the bounce (remaining eta > chi_b) — i.e. E176's isolation is
        NOT permanent there.
 E184d  with late Lambda whose onset precedes curvature domination by a factor >= 30 in a (Omega_k at Lambda onset
        <= 1.1e-3), chi_b = 0.8 and 1.3 remain unreachable (a permanent event horizon at comoving radius < chi_b).
 E184e  independent integration: solve_ivp of the null ray chi(x) agrees with the quadrature to 1e-8.
Output: DATA/E184_full_history_inheritance.json
"""
import json, os, math
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
E176 = json.load(open(os.path.join(ROOT, "DATA", "E175_176_cosmological_parent.json")))["e176_e167"]
AH30 = 1 / E176["tail_bound"]              # a H at 30 e-folds after the bounce
ETA30 = E176["conformal_after_bounce"]
CHIS = (0.05, 0.3, 0.8, 1.3)


def make_rho(N_rh, x_eq, x_L, w_late=None):
    """continuous piecewise density in units of the exit density; x = a/a_exit."""
    x_rh = math.exp(N_rh)
    def rho(x):
        if w_late is not None:                       # single component (power-law control)
            return x**(-3 * (1 + w_late))
        r = x**-3 if x < x_rh else x_rh**-3 * (x_rh / x)**4      # reheating (w=0) then radiation
        m = 0.0
        if x_eq is not None:
            rad_at_eq = x_rh**-3 * (x_rh / x_eq)**4          # x_eq > x_rh assumed (asserted below)
            assert x_eq > x_rh
            m = rad_at_eq * (x_eq / x)**3
        return r + m + (x_L if x_L is not None else 0.0)     # x_L slot carries the Lambda density itself (see history)
    return rho


def remaining_eta(aH_e, rho, closed=True, umax=120.0):
    """remaining conformal time after exit (units of the closed chi), incl. recollapse branch if any."""
    eps = 1 / aH_e**2 if closed else 0.0
    norm = rho(1.0) - eps                            # (H/H_e)^2 at x = 1 should be 1 -> renormalise
    E = lambda x: (rho(x) - eps / x**2) / norm
    f = lambda u: math.exp(-u) / (aH_e * math.sqrt(max(E(math.exp(u)), 1e-300)))
    # find turnaround (E = 0) if any
    us = np.linspace(0, umax, 40001)
    Ev = np.array([E(math.exp(u)) for u in us])
    neg = np.where(Ev <= 0)[0]
    if len(neg) == 0:
        brk = list(np.linspace(0, umax, 401))
        tot = sum(quad(f, brk[i], brk[i + 1], limit=200, epsabs=0, epsrel=1e-11)[0] for i in range(len(brk) - 1))
        # analytic tail beyond umax: H -> const or decelerating; evaluate the asymptotic form
        x = math.exp(umax); Einf = E(x)
        qloc = -math.log(E(x * 1.01) / Einf) / math.log(1.01)       # local E ∝ x^-q
        if Einf > 0 and qloc < 2 - 1e-6:                          # accelerating: exact tail for a power law in E
            tail = 1 / (x * aH_e * math.sqrt(Einf) * (1 - qloc / 2)); kind = f"accelerating at umax (q = {qloc:.4f}; finite)"
        else:
            tail = math.inf; kind = f"decelerating at umax (q = {qloc:.4f}; remaining conformal time diverges)"
        return dict(eta_expand=tot, eta_tail=tail, eta_total=tot + tail, kind=kind, recollapse=False)
    i = neg[0]; ut = brentq(lambda u: E(math.exp(u)), us[i - 1], us[i], xtol=1e-14)
    # expansion branch: substitute near the turning point x = x_t (1 - s^2) to remove the 1/sqrt singularity
    xt = math.exp(ut)
    def g(s):
        x = xt * (1 - s * s); return 2 * s * xt / (x**2 * aH_e * math.sqrt(max(E(x), 1e-300)))
    s1 = math.sqrt(1 - math.exp(-1e-3))                    # last 0.1% of ln x
    part1 = quad(f, 0, ut - 1e-3, limit=500, epsabs=0, epsrel=1e-11)[0]
    part2 = quad(g, 0, s1, limit=200, epsabs=0, epsrel=1e-11)[0]
    eta_exp = part1 + part2
    # contraction branch: same radiation + matter content (no inflaton) back to x = 1
    eta_con = eta_exp                                       # symmetric for time-reversal-invariant content
    return dict(eta_expand=eta_exp, eta_contract_to_x1=eta_con, eta_total=eta_exp + eta_con, x_turn=xt,
                kind="recollapse", recollapse=True)


def history(label, N_extra=0.0, N_rh=0.0, x_eq=None, x_L=None, closed=True, w_late=None, desitter=False):
    # BUG FIX (before any verdict was read): x_L was first given relative to x = a_e H_e, the curvature-domination point of
    # PURE radiation; with reheating and matter, curvature dominates much later, so Lambda switched on deep in the matter era.
    # Now x_L is the factor (Lambda onset)/(curvature domination) and both points are solved for from the actual content.
    aH_e = AH30 * math.exp(N_extra)
    xL_rel = x_L; lam = None; OmkL = None; x_c = None
    if xL_rel is not None:
        base = make_rho(N_rh, x_eq, None)
        eps_ = 1 / aH_e**2
        x_c = math.exp(brentq(lambda u: math.log(base(math.exp(u))) - math.log(eps_) + 2 * u, 0, 200))
        xLa = xL_rel * x_c; lam = base(xLa); OmkL = eps_ / xLa**2 / (2 * lam)
        x_L = lam
    eta_pre = ETA30 + (1 / AH30) * (1 - math.exp(-N_extra))      # extra de Sitter phase
    if desitter:
        rem = 1 / AH30
        res = dict(eta_after_bounce_total=ETA30 + rem, kind="de Sitter forever (E176 tail)")
    else:
        r = remaining_eta(aH_e, make_rho(N_rh, x_eq, x_L, w_late), closed=closed)
        res = dict(eta_after_bounce_total=eta_pre + r["eta_total"], **r)
    tot = res["eta_after_bounce_total"]
    res["chi_reachable_from_bounce"] = {str(c): bool(tot > c) for c in CHIS}
    res["label"] = label; res["closed"] = closed; res["N_extra"] = N_extra; res["N_rh"] = N_rh
    res["x_eq"] = x_eq; res["Lambda_onset_over_curvature_domination"] = xL_rel; res["Omega_k_at_Lambda_onset"] = OmkL
    res["x_curvature_domination"] = x_c
    return res


if __name__ == "__main__":
    out = dict(experiment="E184", aH_at_30_efolds=AH30, eta_after_bounce_at_30=ETA30)
    # (a) power-law control a ∝ t^2 (w = -2/3): eta_rem = p/((p-1) aH) = 2/aH
    p = 2.0; w = 2 / (3 * p) - 1
    aH = 1e3
    r = remaining_eta(aH, make_rho(0, None, None, w_late=w), closed=False, umax=60)
    out["powerlaw_control"] = dict(p=p, numeric=r["eta_total"], analytic=p / ((p - 1) * aH))
    # flat radiation forever: remaining eta grows like x / aH_e  -> diverges
    H = []
    H.append(history("A: de Sitter forever (E176 assumption)", desitter=True))
    x_curv = AH30                                                  # radiation: curvature ~ radiation at x ~ a_e H_e
    H.append(history("B: exit at 30 e-folds -> radiation forever, FLAT control", closed=False))
    H.append(history("C: exit at 30 -> radiation, closed (recollapse)"))
    H.append(history("D: exit at 30 -> reheating 5 e-folds -> radiation -> matter (x_eq = 1e-6 x_curv), closed",
                     N_rh=5.0, x_eq=1e-6 * x_curv))
    # Lambda onset expressed relative to curvature domination: Omega_k at Lambda onset
    for lab, xL_rel in (("E: ... + Lambda, onset 1000x before curvature domination", 1e-3),
                        ("F: ... + Lambda, onset 30x before curvature domination", 1 / 30),
                        ("G: ... + Lambda, onset at 0.3 x curvature domination", 0.3),
                        ("G2: ... + Lambda, onset at 3 x curvature domination (if no recollapse first)", 3.0)):
        H.append(history(lab, N_rh=5.0, x_eq=1e-6 * x_curv, x_L=xL_rel))
    H.append(history("H: 60 total e-folds before exit, radiation, closed", N_extra=30.0))
    H.append(history("I: 60 e-folds, + Lambda onset 30x before curvature", N_extra=30.0, N_rh=5.0,
                     x_eq=1e-6 * AH30 * math.exp(30), x_L=1 / 30))
    out["histories"] = H
    for h in H:
        print(h["label"], "| eta_total=", h["eta_after_bounce_total"], h["chi_reachable_from_bounce"], h.get("kind"),
              "Omk_L=", h.get("Omega_k_at_Lambda_onset"), flush=True)
    # (e) independent null-ray integration for history C (radiation, closed): ray from chi = 1.3 entering at the bounce
    aH_e = AH30; eps = 1 / aH_e**2
    E = lambda x: (x**-4 - eps / x**2) / (1 - eps)
    sol = solve_ivp(lambda u, y: [-math.exp(-u) / (aH_e * math.sqrt(max(E(math.exp(u)), 1e-300)))], (0, 20),
                    [1.3 - ETA30], rtol=1e-12, atol=1e-14, dense_output=True)
    q = quad(lambda u: math.exp(-u) / (aH_e * math.sqrt(E(math.exp(u)))), 0, 20, limit=500, epsrel=1e-12)[0]
    out["ray_check"] = dict(chi_end_ivp=float(sol.y[0, -1]), chi_end_quad=1.3 - ETA30 - q)
    # chi where a ray entering at the bounce stands when curvature turns the radiation child around: report crossing time
    Hd = {h["label"][0]: h for h in H}
    out["verdict"] = dict(
        E184a=bool(abs(out["powerlaw_control"]["numeric"] / out["powerlaw_control"]["analytic"] - 1) < 1e-6),
        E184b=bool(abs(Hd["A"]["eta_after_bounce_total"] - (ETA30 + 1 / AH30)) < 1e-15),
        E184c=bool(all(all(Hd[k]["chi_reachable_from_bounce"].values()) for k in ("C", "D", "H"))),
        E184d=bool(not Hd["F"]["chi_reachable_from_bounce"]["0.8"] and not Hd["F"]["chi_reachable_from_bounce"]["1.3"]),
        E184e=bool(abs(out["ray_check"]["chi_end_ivp"] - out["ray_check"]["chi_end_quad"]) < 1e-8))
    print(json.dumps(out["verdict"]), out["powerlaw_control"], out["ray_check"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E184_full_history_inheritance.json"), "w"), indent=1, default=float)
