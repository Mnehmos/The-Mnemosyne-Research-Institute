"""
CLAUDE-DNUM E158 — vacuum-bubble walls beyond the conservative thin wall (PRS15 §8 / VO11 item 8).

Setting: de Sitter interior (Hubble rate H), Schwarzschild exterior (mass M), thin wall of surface energy sigma(tau) > 0 and ARBITRARY
surface pressure P(tau) (the conservative wall of Farhi–Guth / Blau–Guendelman–Guth has P = -sigma, sigma const). G = 1.
Israel:  beta_in - beta_out = kappa R,  kappa = 4 pi sigma,  beta_in = s_in sqrt(1 - H^2 R^2 + Rdot^2), beta_out = s_out sqrt(1 - 2M/R + Rdot^2).
Algebra (exact, at each instant, any kappa > 0, any P):
   beta_in  = [2M + (kappa^2 - H^2) R^3] / (2 kappa R^2),   beta_out = [2M - (kappa^2 + H^2) R^3] / (2 kappa R^2).
LEMMA W (identity-level): beta_out < 0  iff  (kappa^2 + H^2) R^3 > 2M.  In particular, once the interior vacuum Misner–Sharp mass
   m_V = H^2 R^3 / 2 exceeds M, the exterior side of ANY positive-energy wall lies beyond the Einstein–Rosen bridge (region III/IV side).
   beta_out can change sign only through beta_out = 0, i.e. 1 - 2M/R + Rdot^2 = 0, which needs R <= 2M (wall inside the trapped
   [contracting] or anti-trapped [expanding] Schwarzschild region).
Wall conservation (no flux: T_{tau n} = 0 for dS and vacuum): d(sigma R^2)/dtau = -P d(R^2)/dtau. With P = w sigma: sigma ∝ R^{-2(1+w)}.
PRE-REGISTERED:
 E158a  Lemma W algebra: on 10^5 random (M, kappa, H, R) the two closed forms satisfy beta_in - beta_out = kappa R and
        beta_in^2 - beta_out^2 = 2M/R - H^2 R^2 to 1e-10 relative; sign(beta_out) = sign(2M - (kappa^2+H^2)R^3) in every sample.
 E158b  conservative wall (w = -1), grid of (M H, kappa/H): every trajectory that reaches R H >= 10 (inflates) has beta_out < 0 at all
        R >= its minimum radius; every bounded trajectory has beta_out > 0 at its maximum radius only if R_max^3 (kappa^2+H^2) < 2M.
 E158c  dynamical walls w in {-1, -2/3, -1/3, 0, +1/3}: for every trajectory integrated from R0 = 0.5/H with Rdot0 >= 0 that reaches
        R H >= 10, beta_out < 0 at the end, and if beta_out > 0 initially the wall passed R <= 2M (sign change only there) — or no
        such trajectory exists.
Output: DATA/E158_dynamical_walls.json
"""
import json, os, math
import numpy as np
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def betas(M, k, H, R):
    return (2 * M + (k * k - H * H) * R**3) / (2 * k * R * R), (2 * M - (k * k + H * H) * R**3) / (2 * k * R * R)


def lemma_random(n=100000, seed=158):
    g = np.random.default_rng(seed)
    M, k, H, R = (10**g.uniform(-3, 3, n) for _ in range(4))
    bi, bo = betas(M, k, H, R)
    e1 = np.abs(bi - bo - k * R) / np.maximum(np.abs(bi) + np.abs(bo), k * R)
    e2 = np.abs(bi**2 - bo**2 - (2 * M / R - H * H * R * R)) / np.maximum(bi**2 + bo**2, 1e-300)
    sign_ok = np.all(np.sign(bo) == np.sign(2 * M - (k * k + H * H) * R**3))
    return dict(max_rel_e1=float(e1.max()), max_rel_e2=float(e2.max()), sign_rule=bool(sign_ok))


def conservative_classes(H=1.0):
    """Rdot^2 = beta_in^2 - 1 + H^2 R^2 =: -U(R). Turning points U = 0. Classify the allowed regions."""
    rows = []
    for MH in (1e-3, 1e-2, 0.1, 0.3, 1.0, 3.0):
        for kH in (0.1, 0.5, 1.0, 2.0, 10.0):
            M, k = MH / H, kH * H
            R = np.geomspace(1e-4 / H, 1e3 / H, 400001)
            bi, bo = betas(M, k, H, R)
            allowed = bi**2 - 1 + H * H * R * R >= 0
            # connected allowed intervals
            idx = np.flatnonzero(np.diff(allowed.astype(int)))
            edges = [0] + list(idx + 1) + [len(R)]
            ints = [(edges[j], edges[j + 1]) for j in range(len(edges) - 1) if allowed[edges[j]]]
            unb, bnd = [], []
            for a_, b_ in ints:
                if b_ == len(R):   # extends to large R: inflating branch, from R_min = R[a_]
                    sc = [j for j in range(a_, b_ - 1) if np.sign(bo[j]) != np.sign(bo[j + 1])]
                    unb.append(dict(R_min_H=float(R[a_] * H), from_R_zero=bool(a_ == 0), beta_out_all_negative=bool(np.all(bo[a_:b_] < 0)),
                                    beta_out_at_Rmin=float(bo[a_]), sign_change_R_over_2M=[float(R[j] / (2 * M)) for j in sc]))
                else:
                    Rm = R[b_ - 1]
                    bnd.append(dict(R_max_H=float(Rm * H), beta_out_at_Rmax=float(bo[b_ - 1]),
                                    rule=bool((bo[b_ - 1] > 0) == ((k * k + H * H) * Rm**3 < 2 * M))))
            rows.append(dict(MH=MH, kappa_over_H=kH, unbounded=unb, bounded=bnd))
    return rows


def dynamical(w, MH, k0H, Rd0, H=1.0, R0H=0.5):
    """wall with P = w sigma: kappa = k0 (R0/R)^{2(1+w)}. Second-order form from d/dtau of Rdot^2 = beta_in^2 - 1 + H^2 R^2."""
    M, R0 = MH / H, R0H / H
    kap = lambda R: k0H * H * (R0 / R)**(2 * (1 + w))
    def U(R):   # Rdot^2 = F(R)
        bi, _ = betas(M, kap(R), H, R); return bi * bi - 1 + H * H * R * R
    F0 = U(R0)
    if F0 < Rd0**2 - 1e-12 and F0 < 0:
        return None
    def rhs(t, y):
        R, Rd = y
        h = 1e-7 * R
        return [Rd, 0.5 * (U(R + h) - U(R - h)) / (2 * h)]
    ev_big = lambda t, y: y[0] * H - 10; ev_big.terminal = True
    ev_small = lambda t, y: y[0] * H - 1e-3; ev_small.terminal = True
    sol = solve_ivp(rhs, (0, 200 / H), [R0, math.sqrt(max(F0, 0))], rtol=1e-10, atol=1e-13, events=(ev_big, ev_small), max_step=0.05 / H)
    R = sol.y[0]
    _, bo = betas(M, kap(R), H, R)
    inflates = len(sol.t_events[0]) > 0
    return dict(w=w, MH=MH, k0H=k0H, inflates=inflates, beta_out_start=float(bo[0]), beta_out_end=float(bo[-1]),
                min_R_over_2M=float((R / (2 * M)).min()),
                sign_changed=bool(np.any(np.sign(bo) != np.sign(bo[0]))),
                sign_change_only_inside_2M=bool(all(R[j] <= 2 * M * (1 + 1e-6) or R[j + 1] <= 2 * M * (1 + 1e-6)
                                                for j in range(len(R) - 1) if np.sign(bo[j]) != np.sign(bo[j + 1]))))


if __name__ == "__main__":
    out = dict(experiment="E158")
    out["lemma_random"] = lemma_random(); print(out["lemma_random"], flush=True)
    cls = conservative_classes(); out["conservative_classes"] = cls
    unb = [u for r in cls for u in r["unbounded"]]; bnd = [b for r in cls for b in r["bounded"]]
    print("unbounded branches", len(unb), "all beta_out<0:", all(u["beta_out_all_negative"] for u in unb),
          "| bounded", len(bnd), "rule:", all(b["rule"] for b in bnd), flush=True)
    dyn = []
    for w in (-1.0, -2 / 3, -1 / 3, 0.0, 1 / 3):
        for MH in (0.01, 0.1, 1.0):
            for k0H in (0.3, 1.0, 3.0):
                r = dynamical(w, MH, k0H, 0.0)
                if r: dyn.append(r)
    out["dynamical"] = dyn
    infl = [d for d in dyn if d["inflates"]]
    print("dynamical runs", len(dyn), "inflating", len(infl))
    for d in infl: print("  ", d)
    # POST HOC (E158b failed as registered: 13 of the 30 unbounded branches extend down to R -> 0 (no potential barrier):
    # these are the white-hole-origin (or time-reversed black-hole) branches, on which beta_out changes sign; the registered statement
    # forgot them). Refined check: branches with R_min > 0 have beta_out < 0 throughout; branches from R -> 0 change sign only at R <= 2M.
    ph_b = bool(all(u["beta_out_all_negative"] for u in unb if not u["from_R_zero"])
                and all(all(x <= 1 for x in u["sign_change_R_over_2M"]) for u in unb if u["from_R_zero"]))
    # POST HOC (E158c is vacuous-ish: every registered inflating run started at R0 = 0.5/H < 2M, i.e. already inside R <= 2M; the
    # smaller-M starts were forbidden). Extension: start ON the bounded branch / anywhere allowed with R0 > 2M and beta_out(R0) > 0,
    # expanding, and ask whether any trajectory reaches R H >= 10.
    ext = []
    for w in (-1.0, -2 / 3, -1 / 3, 0.0, 1 / 3):
        for MH in (1e-3, 0.01, 0.1, 0.3, 1.0):
            for k0H in (0.1, 0.3, 1.0, 3.0, 10.0):
                for R0H in np.geomspace(max(2.5 * MH, 1e-3), 5, 12):
                    M, k = MH, k0H
                    bi, bo = betas(M, k, 1.0, R0H)
                    if bo <= 0 or bi * bi - 1 + R0H**2 < 0: continue
                    r = dynamical(w, MH, k0H, 0.0, R0H=float(R0H))
                    if r: r["R0H"] = float(R0H); ext.append(r)
    out["posthoc_dynamical_outside_starts"] = ext
    n_inf = sum(1 for d in ext if d["inflates"])
    print("post-hoc outside starts", len(ext), "inflating", n_inf)
    out["verdict"] = dict(posthoc_E158b_refined=ph_b, posthoc_outside_start_runs=len(ext), posthoc_outside_start_inflating=n_inf,
        posthoc_outside_inflating_all_crossed_2M=bool(all(d["min_R_over_2M"] <= 1 for d in ext if d["inflates"])),
        E158a=bool(out["lemma_random"]["max_rel_e1"] < 1e-10 and out["lemma_random"]["max_rel_e2"] < 1e-10 and out["lemma_random"]["sign_rule"]),
        E158b=bool(all(u["beta_out_all_negative"] for u in unb) and all(b["rule"] for b in bnd)),
        E158c=bool(all(d["beta_out_end"] < 0 and (d["beta_out_start"] < 0 or (d["sign_changed"] and d["sign_change_only_inside_2M"])) for d in infl)),
        n_inflating_dynamical=len(infl), n_inflating_starting_same_side=sum(1 for d in infl if d["beta_out_start"] > 0))
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E158_dynamical_walls.json"), "w"), indent=1)
