"""CLAUDE-DNUM E343-PH — POST HOC (not registered). Five of 32 E343 trajectories (i = 2, 4, 9, 19, 26) stayed in the band for
the full 5 yr with R ≈ 0.507. This script re-integrates them with dense output and reports where they sit (period ratio to Io,
radius, eccentricity), the late-time generated power, the angular momentum passed to Io, and the steady-state D4 test
P_el ?= (Ω − n_Io) ℓ_Io, where ℓ_Io = dL_to_Io/dt (per unit mass).
"""
import json, os, math, sys
import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(__file__))
from E342_tether_jacobi import f3, MU, RJ, OM, N_IO, A_IO, DAY, ROOT, M, E2


def go(i, r0, ph):
    v = math.sqrt(MU / r0); s0 = [r0 * math.cos(ph), r0 * math.sin(ph), -v * math.sin(ph), v * math.cos(ph), 0, 0, 0]
    T = 5 * 365.25 * DAY
    sol = solve_ivp(f3, (0, T), s0, method="DOP853", rtol=1e-11, atol=1e-6, max_step=6 * 3600.0, dense_output=True)
    tt = np.linspace(0, T, 20001); Y = sol.sol(tt)
    r = np.hypot(Y[0], Y[1]); E = 0.5 * (Y[2]**2 + Y[3]**2) - MU / r; a = -MU / (2 * E); L = Y[0] * Y[3] - Y[1] * Y[2]
    e = np.sqrt(np.maximum(0, 1 - L**2 / (MU * a))); nrat = np.sqrt(MU / a**3) / N_IO
    lam = np.arctan2(Y[1], Y[0]) - N_IO * tt; lam = (lam + np.pi) % (2 * np.pi) - np.pi     # longitude relative to Io
    late = tt > 3 * 365.25 * DAY
    Pel = np.polyfit(tt[late], Y[4][late], 1)[0] * M; ell = np.polyfit(tt[late], Y[6][late], 1)[0]      # W, per-kg L rate to Io
    pred = (OM - N_IO) * ell * M
    return dict(i=i, a_over_aIo_late_mean=float(a[late].mean() / A_IO), a_spread=float(np.ptp(a[late]) / A_IO), e_late_mean=float(e[late].mean()),
                n_over_nIo_late=float(nrat[late].mean()), lam_rel_late_min_deg=float(np.degrees(lam[late].min())), lam_rel_late_max_deg=float(np.degrees(lam[late].max())),
                P_el_late_W=float(Pel), P_spin_late_W=float(OM * ell * M), D4_pred_W=float(pred), D4_ratio=float(Pel / pred) if pred else None,
                P_to_Io_W=float(N_IO * ell * M), Eel_5yr_MWh=float(Y[4][-1] * M / 3.6e9), min_dist_Io_km=None)


if __name__ == "__main__":
    E = json.load(open(os.path.join(ROOT, "DATA", "E343_io_sink.json")))
    tr = [r for r in E["runs"] if r["reason"] == "time"]
    res = [go(r["i"], r["r0_over_aIo"] * A_IO, r["phase"]) for r in tr]
    json.dump(dict(experiment="E343-PH (post hoc)", trapped=res), open(os.path.join(ROOT, "DATA", "E343_posthoc_trapped.json"), "w"), indent=1)
    for x in res: print(json.dumps(x))


def theta_star(acc):
    """Analytic co-orbital equilibrium (POST HOC): leading angle θ at r = a_Io where Io's tangential pull (direct + indirect)
    balances a tangential thrust acceleration acc: (μ_Io/a²) sinθ [1 − 1/(8 sin³(θ/2))] = −acc."""
    from scipy.optimize import brentq
    from E342_tether_jacobi import MU_IO
    f = lambda th: MU_IO / A_IO**2 * math.sin(th) * (1 - 1 / (8 * math.sin(th / 2) ** 3)) + acc
    return math.degrees(brentq(f, 1e-3, math.pi / 3 - 1e-9))
