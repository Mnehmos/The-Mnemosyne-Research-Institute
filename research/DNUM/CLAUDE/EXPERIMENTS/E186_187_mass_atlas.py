"""
CLAUDE-DNUM E186 / E187 — synthetic black-hole mass atlas and minimum viable cosmogenesis mass (PRS18 §6 / VO14 §8–9).

MODEL (CP28 E154 / CP29 E162 / CP30 E174; conditional): core with limiting density rho_c, r_-^3 = 3M/(4 pi rho_c),
kappa_- = 3M/r_-^2 (leading order in r_-/M), survival window dv_* = B_max/kappa_-, B_max = (1/2) ln(12 rho_P/rho_c)
(s-wave Polyakov, Unruh/in-vacuum state at r_-, observer threshold 'energy density <= rho_c'), and the Lemma E/E′ requirement
that a fraction f = 1 - 1/C_i of the enclosed mass be removed inside dv_*:  L_req = f M c^2 / dv_*.
All formulas are extrapolations of E154 and are NOT valid near M ~ m_P or rho_c ~ rho_P (quantum gravity).
ADDED CHECKS (each labelled):
 * horizon existence: r_- < 2M  <=>  M > M_ext = sqrt(3/(32 pi G rho_c)) c^2/G-type scale (computed exactly in-code);
 * Hawking lifetime t_ev = 5120 pi G^2 M^3/(hbar c^4) (single massless species, recalled) and T_H;
 * horizon Kretschmann K = 48 G^2 M^2/(c^4 r_+^6) in Planck units;
 * Bekenstein–Hawking entropy S/k_B = 4 pi G M^2/(hbar c);
 * conjectural maximum luminosity L_P = c^5/G (Dyson/Gibbons-type; NOT a theorem): flag L_req <= L_P;
 * heuristic quantum-inequality ratio Q = f M c^2 dv_*/hbar (Ford–Roman-type flat-space bound |E_neg| <~ hbar/dt, recalled,
   applied outside its derived domain): Q <= 1 would be needed for a quantum-field source of the negative energy.
PRE-REGISTERED:
 E186a  scaling: d ln L_req / d ln M = 4/3 (fixed rho_c) and d ln L_req / d ln rho_c = 2/3 at fixed B (to 1e-9); with
        B = B_max(rho_c) the exponent is 2/3 + d ln(1/B)/d ln rho_c (reported).
 E186b  reproduces the E174 table entries (10 Msun & 1e9 Msun at C = 2, 'Planck' rho_c = 5.155e96 kg/m^3) to 1e-6 and the
        principal's explorer value 3.137e16 L_P (M = 2.176e4 kg, f = 0.5) to 1e-3.
 E186c  the mass M_* where L_req = L_P and the horizon-existence mass M_ext both scale as rho_c^{-1/2} up to the slowly varying
        B^{3/4}; for rho_c = rho_P, M_*/M_ext < 10 (no controlled window at Planck density).
 E187a  NEGATIVE-RESULT TEST: over M in [m_P, 1e12 Msun] and rho_c in [1e-40, 1e-1] rho_P, there is NO point that
        simultaneously has: horizon; M >= 10 m_P; rho_c <= 0.1 rho_P; L_req <= L_P; Q <= 1.  (Criteria that fail for
        every mass — matter stability, ignition mechanism, global junction consistency — are recorded separately and are
        not needed for this test.)
Output: DATA/E186_187_mass_atlas.json
"""
import json, os, math
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, hbar, Msun = 6.674e-11, 2.998e8, 1.0546e-34, 1.989e30
lp = math.sqrt(hbar * G / c**3); mP = math.sqrt(hbar * c / G); tP = lp / c
rhoP = c**5 / (hbar * G**2); LP = c**5 / G
RHO_E174 = 5.155e96


def point(M, rho_c, f=0.5, B=None):
    Mg = G * M / c**2; rg = rho_c * G / c**2
    rm = (3 * Mg / (4 * math.pi * rg))**(1 / 3)
    km = 3 * Mg / rm**2
    Bm = 0.5 * math.log(12 * rhoP / rho_c) if B is None else B
    dv = Bm / km / c
    L = f * M * c**2 / dv
    rp = 2 * Mg
    return dict(M_kg=M, M_over_mP=M / mP, rho_c=rho_c, rho_over_rhoP=rho_c / rhoP, horizon=bool(rm < rp),
                r_minus_over_r_plus=rm / rp, kappa_minus=km, B_max=Bm, dv_star_s=dv, dv_over_tP=dv / tP,
                L_req_W=L, L_req_over_LP=L / LP, Q_QI=f * M * c**2 * dv / hbar,
                t_evap_s=5120 * math.pi * G**2 * M**3 / (hbar * c**4), T_H_K=hbar * c**3 / (8 * math.pi * G * M * 1.380649e-23),
                K_horizon_planck=0.75 * (lp / Mg)**4, S_BH_kB=4 * math.pi * G * M**2 / (hbar * c))


def M_ext(rho_c):
    rg = rho_c * G / c**2
    return math.sqrt(3 / (32 * math.pi * rg)) * c**2 / G


def M_star(rho_c, f=0.5):
    from scipy.optimize import brentq
    return math.exp(brentq(lambda lm: math.log(point(math.exp(lm), rho_c, f)["L_req_over_LP"]), math.log(1e-40), math.log(1e45)))


if __name__ == "__main__":
    out = dict(experiment="E186_E187")
    # E186a scaling
    p1, p2 = point(1e30, 1e80, B=10.0), point(1e31, 1e80, B=10.0)
    p3 = point(1e30, 1e81, B=10.0)
    sM = math.log(p2["L_req_W"] / p1["L_req_W"]) / math.log(10); sR = math.log(p3["L_req_W"] / p1["L_req_W"]) / math.log(10)
    q1, q2 = point(1e30, 1e80), point(1e30, 1e81)
    sR_B = math.log(q2["L_req_W"] / q1["L_req_W"]) / math.log(10)
    out["scaling"] = dict(dlnL_dlnM=sM, dlnL_dlnrho_fixedB=sR, dlnL_dlnrho_with_Bmax=sR_B)
    # E186b reproduction
    e174 = json.load(open(os.path.join(ROOT, "DATA", "E174_defocusing_audit.json")))["power_by_compactness"]
    rep = []
    for r in e174:
        if "conventional Planck" in r["rho_c_label"]:
            pr = point(r["M_msun"] * Msun, RHO_E174, f=0.5)
            rep.append(dict(M_msun=r["M_msun"], label=r["rho_c_label"], E174=r["by_Ci"]["2.0"], here=pr["L_req_over_LP"]))
    out["reproduce_E174"] = rep
    princ = point(2.176e4, rhoP, f=0.5)
    out["reproduce_principal"] = dict(here=princ["L_req_over_LP"], principal=3.137e16, here_W=princ["L_req_W"], principal_W=1.138e69)
    # atlas
    masses = [mP * 10**k for k in np.arange(0, 49, 1.0)]
    rhos = [rhoP, 0.1 * rhoP, 1e-10 * rhoP, 1e70, 1e-40 * rhoP]
    out["atlas"] = [point(M, rc) for rc in rhos for M in masses]
    out["windows"] = []
    for rc in [rhoP * 10**(-k) for k in range(0, 41, 5)]:
        Ms, Me = M_star(rc), M_ext(rc)
        from scipy.optimize import brentq
        MQ = math.exp(brentq(lambda lm: math.log(point(math.exp(lm), rc)["Q_QI"]), math.log(1e-60), math.log(1e60)))
        out["windows"].append(dict(rho_over_rhoP=rc / rhoP, M_star_kg=Ms, M_ext_kg=Me, M_QI_kg=MQ, Mstar_over_Mext=Ms / Me,
                                   MQI_over_Mext=MQ / Me, M_ext_over_mP=Me / mP))
    for w in out["windows"]:
        print({k: f"{v:.3e}" for k, v in w.items()}, flush=True)
    # E187a grid test
    hits = []
    for lr in np.linspace(-40, -1, 79):
        rc = rhoP * 10**lr
        for lm in np.linspace(0, math.log10(1e12 * Msun / mP), 300):
            P = point(mP * 10**lm, rc)
            if P["horizon"] and P["M_over_mP"] >= 10 and P["L_req_over_LP"] <= 1 and P["Q_QI"] <= 1:
                hits.append((lr, lm))
    out["E187_grid"] = dict(points=79 * 300, hits=len(hits), first_hits=hits[:5])
    out["E187_mass_independent_failures"] = {
        "matter stability": "no admissible matter model passes the gate at any mass (E173; E182 toy: finite-rate instability)",
        "inflationary ignition": "no admissible ignition mechanism (E167 engine relies on the ill-posed tied fluid)",
        "global consistency": "X30 / Corollary T / Lemma W(_c) are mass-independent (stated in units of M)",
        "reheating": "not modelled",
        "engineered vs natural": "same mass and composition => same local dynamics; engineering chooses initial data only; "
                                 "data with necks / anti-trapped regions require DEC violation outside S_m (Corollary T)"}
    w0 = out["windows"][0]
    out["verdict"] = dict(
        E186a=bool(abs(sM - 4 / 3) < 1e-9 and abs(sR - 2 / 3) < 1e-9),
        E186b=bool(all(abs(r["here"] / r["E174"] - 1) < 1e-6 for r in rep) and len(rep) > 0
                   and abs(princ["L_req_over_LP"] / 3.137e16 - 1) < 1e-3),
        E186c=bool(w0["Mstar_over_Mext"] < 10),
        E187a_no_controlled_window=bool(len(hits) == 0))
    # POST HOC: E186b FAILED as registered (agreement 1.7e-4, not 1e-6): this script passed the rounded rho_c = 5.155e96,
    # E162 used the exact c^5/(hbar G^2) = 5.15582e96. Re-check with the exact value.
    rep2 = [dict(M_msun=r["M_msun"], E174=r["E174"], here_exact=point(r["M_msun"] * Msun, rhoP, f=0.5)["L_req_over_LP"]) for r in rep]
    out["posthoc_reproduce_E174_exact_rhoP"] = rep2
    out["verdict"]["E186b_note"] = "FAILED as registered: rounded rho_P (5.155e96) gave 1.7e-4 disagreement"
    out["verdict"]["posthoc_E186b_exact_rhoP"] = bool(all(abs(r["here_exact"] / r["E174"] - 1) < 1e-9 for r in rep2))
    print(json.dumps(dict(scaling=out["scaling"], rep=rep, princ=out["reproduce_principal"], grid=out["E187_grid"],
                          verdict=out["verdict"]), indent=1, default=float))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E186_187_mass_atlas.json"), "w"), indent=1, default=float)
