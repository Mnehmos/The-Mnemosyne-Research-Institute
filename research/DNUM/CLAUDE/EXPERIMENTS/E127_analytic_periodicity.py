"""
CLAUDE-DNUM E127 — analytic period of the effective closed-FRW interior (PRS11 VO08A item 3).

COMPETING HYPOTHESES / REJECTION CRITERIA (registered before running):
 H127a  the period is linear in mass exactly (at fixed R0/R_s, rho_c -> infinity);  H127b  only approximately.
 Rejected if the closed form below disagrees with the CP24 quadrature (E120) by more than 1e-6 relative where the bounce
 correction is negligible, or if the predicted correction exponent does not match the numerics.
Derivation (G = c = 1). Closed FRW with w = const and the effective term, a_dot^2 = A a^-(1+3w) (1 - rho/rho_c) - 1.
 (i) rho_c -> inf: a_max = A^(1/(1+3w)); x = a/a_max:
       T = 2 a_max I(w),   I(w) = int_0^1 x^((1+3w)/2) / sqrt(1 - x^(1+3w)) dx = B((3+3w)/(2(1+3w)), 1/2) / (1+3w).
     Dust: I = pi/2, T = pi a_max. In areal terms (boundary at chi0, sin^2 chi0 = 2 M/R_max at turnaround):
       T = 2 I(w) R_max^(3/2) / (2 M_max)^(1/2)         (dust: T = pi sqrt(R0^3 / (2M)) = 2 x free-fall time)
     At fixed R0/R_s this is EXACTLY linear in M (dimensional analysis: only M and R0 enter): H127a, in the limit.
 (ii) finite rho_c: the bounce removes the neighbourhood of a = 0. Near a = 0 the GR fall time from a to 0 is
     (2/3) a^(3/2) A^(-1/2) (dust), so the correction is delta T / T = -c eps^(1/2) with eps = rho0/rho_c (a_min ∝ eps^(1/3)
     a0); c fitted and compared with the analytic value c = (4/(3 pi)) * k_b where k_b is computed from the exact quadrature.
 (iii) exterior: an observer in the parent region never sees a bounce (the surface crosses r_+ at infinite Schwarzschild t);
     see E128 for the global structure. Interior proper time is the only clock defined across the cycle.
 Angular momentum: no homogeneous (FRW) interior with rotation exists; no consistent extension is attempted (recorded).
Output: DATA/E127_analytic_periodicity.json
"""
import json, os, sys
import mpmath as mp
sys.path.insert(0, os.path.dirname(__file__))
from E120_effective_bounce_collapse import run, MSUN_M
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
mp.mp.dps = 40
C_LIGHT = mp.mpf("2.998e8")


def I_w(w):
    w = mp.mpf(w)
    return mp.beta((3 + 3 * w) / (2 * (1 + 3 * w)), mp.mpf(1) / 2) / (1 + 3 * w)


def I_w_numeric(w):
    w = mp.mpf(w); n = 1 + 3 * w
    return mp.quad(lambda x: x**(n / 2) / mp.sqrt(1 - x**n), [0, 1])


def T_closed(M_msun, R0_over_Rs, w=0):
    M = mp.mpf(M_msun) * MSUN_M; R0 = R0_over_Rs * 2 * M
    return 2 * I_w(w) * R0**mp.mpf(1.5) / mp.sqrt(2 * M) / C_LIGHT        # seconds


if __name__ == "__main__":
    out = dict(experiment="E127")
    out["I_w"] = {str(w): dict(beta=float(I_w(w)), quad=float(I_w_numeric(w))) for w in (0, mp.mpf(1) / 3, 1, -mp.mpf(1) / 4)}
    out["I_dust_minus_pi_over_2"] = float(I_w(0) - mp.pi / 2)
    e120 = json.load(open(os.path.join(ROOT, "DATA", "E120_effective_bounce_collapse.json")))["rows"]
    cmp_ = []
    for r in e120:
        Tc = T_closed(r["M_msun"], r["R0_over_Rs"])
        cmp_.append(dict(M=r["M_msun"], rho_c=r["rho_c_kgm3"], T_quad_s=r["cycle_period_s"], T_closed_s=float(Tc),
                         rel_diff=float((mp.mpf(r["cycle_period_s"]) - Tc) / Tc)))
    out["compare_E120"] = cmp_
    # mass scaling: exactly linear at fixed R0/R_s in the rho_c -> inf limit
    out["seconds_per_Msun_at_5Rs"] = float(T_closed(1, 5.0))
    out["days_1e9Msun_5Rs"] = float(T_closed(1e9, 5.0) / 86400)
    out["PRS11_check"] = dict(principal_days=4.05, closed_form_days=out["days_1e9Msun_5Rs"],
                              rel_diff=(4.05 - out["days_1e9Msun_5Rs"]) / out["days_1e9Msun_5Rs"])
    # bounce correction: scan eps = rho0/rho_c with moderate values where the correction is resolvable
    M, R0s = 10.0, 5.0
    rho0 = 3 * M * MSUN_M / (4 * float(mp.pi) * (R0s * 2 * M * MSUN_M)**3) / 7.4247e-28
    T0 = T_closed(M, R0s)
    scan = []
    for e in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-8):
        r = run(M, R0s, rho0 / e)
        scan.append(dict(eps=e, dT_over_T=float((mp.mpf(r["cycle_period_s"]) - T0) / T0)))
    import numpy as np
    # PRE-REGISTERED prediction dT/T ∝ eps^(1/2) is tested first (it fails; kept as a failed method). Analytically the eps^(1/2)
    # coefficient vanishes: D = int_1^inf [u^2/sqrt(u^3-1) - sqrt(u)] du - int_0^1 sqrt(u) du = 0 (bounce adds no time at leading
    # order). Next terms: curvature near the bounce ~ eps^(1/2) * eps^(1/3) = eps^(5/6), and the potential at all a ~ eps.
    # closed form: int_1^U [u^2/sqrt(u^3-1) - sqrt(u)] du = (2/3)[sqrt(U^3-1) - U^(3/2) + 1]  ->  2/3, minus int_0^1 sqrt(u) = 2/3
    D_leading = (mp.mpf(2) / 3) * (mp.sqrt(mp.mpf(10)**60 - 1) - mp.mpf(10)**30 + 1) - mp.mpf(2) / 3
    E = np.array([s["eps"] for s in scan]); Y = np.array([s["dT_over_T"] for s in scan])
    loc = np.diff(np.log(Y)) / np.diff(np.log(E))
    small = E <= 1e-4
    Xm = np.column_stack([E[small]**(5 / 6), E[small]]); coef, *_ = np.linalg.lstsq(Xm, Y[small], rcond=None)
    resid = float(np.max(np.abs(Xm @ coef - Y[small]) / Y[small]))
    Xh = np.column_stack([E[small]**0.5, E[small]]); coefh, *_ = np.linalg.lstsq(Xh, Y[small], rcond=None)
    residh = float(np.max(np.abs(Xh @ coefh - Y[small]) / Y[small]))
    out["bounce_correction"] = dict(scan=scan, sign="positive: the bounce LENGTHENS the period", local_slopes=loc.tolist(),
                                    eps_half_coefficient_analytic=float(D_leading),
                                    fit_eps56_eps1=dict(c56=float(coef[0]), c1=float(coef[1]), max_rel_resid=resid),
                                    fit_eps12_eps1_preregistered=dict(c12=float(coefh[0]), c1=float(coefh[1]), max_rel_resid=residh))
    sl = 5 / 6 if resid < 0.05 and resid < residh else float("nan")
    # equation-of-state dependence (same R_max, M_max): T(w)/T(dust)
    out["T_ratio_vs_dust"] = {str(w): float(I_w(w) / I_w(0)) for w in (0, mp.mpf(1) / 3, 1)}
    v = dict(H127a=bool(all(abs(c["rel_diff"]) < 1e-6 for c in cmp_)),
             preregistered_eps_half_prediction_holds=bool(residh < 0.05 and abs(D_leading) > 1e-10),
             eps_5_6_plus_eps_fits=bool(resid < 0.05))
    out["verdict"] = v
    print(json.dumps({k: out[k] for k in ("I_w", "compare_E120", "seconds_per_Msun_at_5Rs", "PRS11_check", "bounce_correction", "T_ratio_vs_dust", "verdict")}, indent=1, default=float))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E127_analytic_periodicity.json"), "w"), indent=1, default=float)
