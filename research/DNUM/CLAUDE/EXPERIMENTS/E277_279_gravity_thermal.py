"""
CLAUDE-DNUM E277–E279 — Nariai limit of the E259 junction, causal classification and unstable mode, continuum thermal pressure
(CP38; registered in CLAUDE/VALIDATION/CP38_preregistration.md, commit 587b012, before this run).
E259 model: Minkowski light interior, Schwarzschild–de Sitter heavy exterior f(r) = 1 − 2m/r − χ r², units R_flat = 1, κ = g, χ = 4g/3,
static wall R* = 1/(1 + 3g/4), m = (χ + g²) R*³/4, β_in = 1, β_out = (1 − g/4)/(1 + 3g/4).
Output: DATA/E277_279_gravity_thermal.json
"""
import json, os, math, sys, time
import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.special import kn
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
mp.mp.dps = 50


def wall(g):
    g = mp.mpf(g); chi = 4 * g / 3; R = 1 / (1 + 3 * g / 4); m = (chi + g * g) * R**3 / 4
    f = lambda r: 1 - 2 * m / r - chi * r * r; fp = lambda r: 2 * m / r**2 - 2 * chi * r
    bo = (1 - g / 4) / (1 + 3 * g / 4)
    r0 = mp.cbrt(m / chi); F0 = f(r0)
    y = (R - r0) * mp.sqrt(3 * chi / F0) if F0 > 0 else mp.nan
    return dict(g=g, chi=chi, R=R, m=m, beta_out=bo, f_R=f(R), fp_R=fp(R), r0=r0, F0=F0, y=y, disc=27 * m * m * chi,
                f_over_F0=f(R) / F0 if F0 != 0 else mp.nan, ratio_fp=fp(R) / (2 * bo) if bo != 0 else mp.nan)


def e277():
    rows = []
    for sgn in (+1, -1):
        for k in range(2, 13):
            w = wall(4 + sgn * mp.mpf(10)**(-k))
            rows.append(dict(side=sgn, k=k, y=float(w["y"]), f_over_F0=float(w["f_over_F0"]), fp_over_2beta=float(w["ratio_fp"]),
                             F0=float(w["F0"]), disc=float(w["disc"]), R_minus_r0=float(w["R"] - w["r0"])))
    last = [r for r in rows if r["k"] == 12]
    ok = all(abs(abs(r["y"]) - 1 / math.sqrt(2)) < 1e-6 and abs(r["f_over_F0"] - 0.5) < 1e-6 and abs(r["fp_over_2beta"] + 4) < 1e-6 for r in last)
    # identity at every g: f'(R)/(2 beta_out) = -g (the tau-tau Israel component equals the angular one, kappa = g)
    ident = max(abs(float(wall(g)["ratio_fp"] + g)) for g in (0.01, 0.5, 1, 2, 3.5, 3.99, 4.01, 6, 20, 100))
    # analytic limit: f ≈ F0 − 3χ(r − r0)² ⇒ f(R)/F0 = 1 − y², so y² → 1/2 ⇔ f(R)/F0 → 1/2
    w4 = wall(4)
    nariai = dict(r0=float(w4["r0"]), ell_dS2=float(1 / mp.sqrt(3 * w4["chi"])), Lambda_eff=float(3 * w4["chi"]), R_wall=float(w4["R"]),
                  y_wall=1 / math.sqrt(2), accel=float((1 / mp.sqrt(2)) / ((1 / mp.sqrt(3 * w4["chi"])) * mp.sqrt(1 - mp.mpf(1) / 2))),
                  K_theta_jump=float(1 / w4["R"] - 0), K_tau_jump=float(0 - (-(1 / mp.sqrt(2)) / ((1 / mp.sqrt(3 * w4["chi"])) * mp.sqrt(mp.mpf(1) / 2)))),
                  kappa=4.0,
                  metric="ds^2 = -(1 - y^2) dT^2 + ell^2 dy^2/(1 - y^2) + r0^2 dOmega^2, ell = r0 = 1/4 (dS2 x S2, Nariai), T = sqrt(F0) t/ell-rescaled; "
                         "obtained from SdS with r = r0 + y sqrt(F0/(3 chi)), t = T/(sqrt(F0)·sqrt(3chi)) as F0 -> 0",
                  chart_note="In the SdS chart at g = 4 the static region between r_b and r_c has zero coordinate width (r_b = r_c = r0, f(R) = 0): "
                             "the wall appears to sit on a horizon. In the rescaled Nariai coordinates the wall is the static timelike worldline "
                             "|y| = 1/sqrt2 with proper acceleration 4; the degenerate chart, not the geometry, is singular.")
    # sign bookkeeping: which side of y the wall sits for g -> 4±
    sides = {str(r["side"]): float(np.sign(r["y"])) for r in last}
    return dict(rows=rows, E277a=bool(ok), identity_fp_over_2beta_plus_g_max=ident, nariai=nariai, wall_side_sign_y=sides,
                E277b=bool(abs(nariai["accel"] - 4) < 1e-12 and abs(nariai["K_theta_jump"] - 4) < 1e-12 and abs(nariai["K_tau_jump"] - 4) < 1e-12 and ident < 1e-30))


def X(R, m, g): k, c = g, 4 * g / 3; return m / (k * R * R) + (c + k * k) * R / (2 * k)


def e278():
    rows = []; ok = True
    for g in (0.1, 0.5, 1.0, 2.0, 3.9, 4.0, 4.1, 6.0, 20.0):
        g = mp.mpf(g); w = wall(g); R, m = w["R"], w["m"]
        V = lambda r: 1 - X(r, m, g)**2
        Vpp_num = mp.diff(V, R, 2); lam_cf = mp.sqrt(6 * m / (g * R**4)); lam_num = mp.sqrt(-Vpp_num / 2)
        ok = ok and abs(lam_cf - lam_num) / lam_cf < 1e-8
        chi = 4 * g / 3; rr = np.roots([-float(chi), 0, 1, -2 * float(m)]); rr = np.sort(rr[np.abs(rr.imag) < 1e-12].real); rr = rr[rr > 0]
        bo = float(w["beta_out"])
        cls = ("light interior + static wall + exterior static patch containing the COSMOLOGICAL horizon r_c (wall between r_b and r_c, normal toward increasing r)" if bo > 1e-12 else
               "light interior + exterior static patch on the BLACK-HOLE side: normal toward decreasing r, region bounded by the wall contains r_b (beyond the r-maximum)" if bo < -1e-12 else
               "Nariai limit: dS2 x S2 exterior, wall at |y| = 1/sqrt2")
        rows.append(dict(g=float(g), R=float(R), beta_out=bo, f_R=float(w["f_R"]), horizons=[float(x) for x in rr], lambda_closed=float(lam_cf),
                         lambda_numeric=float(lam_num), growth_time=float(1 / lam_cf), classification=cls,
                         two_way_signalling=bool(float(w["f_R"]) > -1e-30)))
    return dict(rows=rows, E278a=bool(ok),
                causal_summary=["For every g the wall worldline is timelike in a static region (f(R) = beta_out^2 >= 0; = 0 only in the degenerate SdS chart at g = 4, "
                                "where the Nariai chart shows a regular timelike worldline). Light rays cross it in both directions, so the light interior and the "
                                "adjacent exterior static region are in two-way causal contact; neither orientation by itself makes the interior causally disconnected.",
                                "beta_out > 0 (g < 4): the exterior region bounded by the wall contains the cosmological horizon; signals sent outward beyond r_c never return. "
                                "beta_out < 0 (g > 4): the bounded exterior contains the black-hole horizon r_b; signals sent inward past r_b never return.",
                                "The static solution is a maximum of the effective potential (V'' = -2 X'' < 0): perturbations grow as exp(lambda tau), lambda = sqrt(6m/(g R*^4)). "
                                "dR > 0 drives the wall outward (light region expands into the exterior); dR < 0 drives collapse. Which global diagram applies is decided "
                                "by this unstable mode, not by the sign of beta_out alone; no daughter-universe (causally disconnected) structure follows from beta_out < 0."])


# ---------------- E279 ----------------
def P_quad(m, T):
    f = lambda k: k * k * -np.log1p(-np.exp(-math.sqrt(k * k + m * m) / T))
    return T / (2 * math.pi**2) * quad(f, 0, np.inf, epsabs=1e-14, epsrel=1e-13, limit=400)[0]


def rho_quad(m, T):
    f = lambda k: k * k * math.sqrt(k * k + m * m) * math.exp(-math.sqrt(k * k + m * m) / T) / -math.expm1(-math.sqrt(k * k + m * m) / T)
    return 1 / (2 * math.pi**2) * quad(f, 0, np.inf, epsabs=1e-14, epsrel=1e-13, limit=400)[0]


def P_bessel(m, T, nmax=None):
    mp.mp.dps = 30
    m, T = mp.mpf(m), mp.mpf(T); s = mp.nsum(lambda n: mp.besselk(2, n * m / T) / n**2, [1, mp.inf])
    return m * m * T * T / (2 * mp.pi**2) * s


def e279():
    mL, mH, T = 1.31717633936, 1.50500713986, 2.5
    PL, PH = P_quad(mL, T), P_quad(mH, T); rH = rho_quad(mH, T); dP = PL - PH
    PLb, PHb = P_bessel(mL, T), P_bessel(mH, T); dPb = float(PLb - PHb)
    mp.mp.dps = 30
    z = lambda n: n * mp.mpf(mH) / T
    rHb = float(mp.mpf(mH)**2 * mp.mpf(T)**2 / (2 * mp.pi**2) * mp.nsum(lambda n: 3 * mp.besselk(2, z(n)) / n**2 + z(n) / n**2 * mp.besselk(1, z(n)), [1, mp.inf]))
    mp.mp.dps = 50                                                     # rho = T dP/dT − P in closed Bessel form
    tgt = dict(dP=0.08383488288, rho_H=12.29720206, ratio=146.683596)
    rel = dict(dP=abs(dP - tgt["dP"]) / tgt["dP"], rho=abs(rH - tgt["rho_H"]) / tgt["rho_H"], ratio=abs(rH / dP - tgt["ratio"]) / tgt["ratio"],
               dP_bessel_vs_quad=abs(dPb - dP) / dP, rho_bessel_vs_quad=abs(rHb - rH) / rH)
    # one-loop MS-bar vacuum energy difference
    V1 = lambda m, mu: m**4 / (64 * math.pi**2) * (math.log(m * m / (mu * mu)) - 1.5)
    cw = [dict(mu=mu, dV1_L_minus_H=V1(mL, mu) - V1(mH, mu)) for mu in (0.1, 0.5, 1.0, 1.5, 2.5, 10.0)]
    # classical equipartition: ΔP_cl(Λ) = (T/4π²) ∫_0^Λ k² ln((k²+mH²)/(k²+mL²)) dk  → slope (T/4π²)(mH² − mL²)
    cl = []
    for Lam in (5.0, 10.0, 20.0, 40.0, 80.0):
        v = T / (4 * math.pi**2) * quad(lambda k: k * k * math.log((k * k + mH * mH) / (k * k + mL * mL)), 0, Lam, limit=400)[0]; cl.append(dict(Lambda=Lam, dP_cl=v))
    slopes = [(cl[i + 1]["dP_cl"] - cl[i]["dP_cl"]) / (cl[i + 1]["Lambda"] - cl[i]["Lambda"]) for i in range(len(cl) - 1)]
    slope_pred = T / (4 * math.pi**2) * (mH * mH - mL * mL)
    return dict(P_L=PL, P_H=PH, dP=dP, rho_H=rH, ratio=rH / dP, dP_bessel=dPb, rho_H_bessel=rHb, targets=tgt, rel=rel,
                E279a=bool(rel["dP"] < 1e-9 and rel["rho"] < 1e-8 and rel["ratio"] < 1e-8 and rel["dP_bessel_vs_quad"] < 1e-9 and rel["rho_bessel_vs_quad"] < 1e-8),
                sign_note="dP = P_L − P_H > 0: the light vacuum's bath exerts the larger pressure, pushing the wall into the heavy region",
                coleman_weinberg=cw, cw_note="ΔV1 depends on the renormalisation scale mu (and on the finite counterterms fixing the tree-level vacuum energies): "
                                             "it is not a prediction until a physical renormalisation condition is imposed",
                species_note="n_s identical free species multiply dP and rho by n_s; the ratio rho_H/dP is unchanged",
                classical=cl, classical_slopes=slopes, classical_slope_pred=slope_pred,
                E279c=bool(abs(slopes[-1] - slope_pred) / slope_pred < 0.01))


if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E277-E279")
    out["E277"] = e277(); print("E277", out["E277"]["E277a"], out["E277"]["E277b"], out["E277"]["identity_fp_over_2beta_plus_g_max"], out["E277"]["wall_side_sign_y"], flush=True)
    for r in out["E277"]["rows"]:
        if r["k"] in (2, 6, 12): print(r, flush=True)
    out["E278"] = e278(); print("E278", out["E278"]["E278a"], [(r["g"], r["lambda_closed"]) for r in out["E278"]["rows"]], flush=True)
    out["E279"] = e279(); print("E279", out["E279"]["E279a"], out["E279"]["rel"], out["E279"]["E279c"], out["E279"]["classical_slopes"], out["E279"]["classical_slope_pred"], flush=True)
    out["wall_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ROOT, "DATA", "E277_279_gravity_thermal.json"), "w"), indent=1, default=float)
