"""
CLAUDE-DNUM E154 — dimensionally consistent semiclassical budget (PRS15 §4 / VO11 item 4). Audit of E151 (CP27).

ERROR IN E151 (confirmed here): B_max = (1/2) ln(48 pi rho_geom / (l_p^2 kappa^2)) compares the 2-D Polyakov energy density
hbar kappa^2/(48 pi) (in G = c = 1: l_p^2 kappa^2, DIMENSIONLESS = 2-D energy per unit length) with a 4-D density rho_geom [1/m^2].
The argument of the log carries units m^-2 -> the CP27 numbers 45–61 are meaningless as stated (erratum E-CP28-2).

s-wave normalisation (principal's first pass): rho_4D = rho_2D/(4 pi r^2). Survival condition
   l_p^2 kappa^2 e^{2B} / (48 pi * 4 pi r_-^2) <= rho_geom   =>   B_max = (1/2) ln(192 pi^2 rho_geom r_-^2 / (l_p^2 kappa^2)).
Closed form (derived here): with kappa = 3M/r_-^2 (1 + O(r_-/M)) and r_-^3 = 3M/(4 pi rho_c) (1 + O(r_-/M)),
   rho r_-^2/kappa^2 = 1/(16 pi^2 rho)  =>  B_max = (1/2) ln(12 / (rho_geom l_p^2)) = (1/2) ln(12 rho_P / rho_c),
INDEPENDENT OF M (rho_P = c^5/(hbar G^2)).
PRE-REGISTERED:
 E154a  the dimension of the E151 log argument is m^-2 (symbolic unit check), the principal's is dimensionless.
 E154b  the six cases reproduce 32.00 (rho_c = 1e70 kg/m^3) and 1.69 (rho_c = 2.11355e96) to +-0.01; closed form agrees to 1e-6.
 E154c  allowed Delta v for 1e9 Msun / Planck rho_c = 4.7e-60 s (+-5 %).
Audits (reported, not pass/fail): unamplified s-wave density / rho_c; a 4-D 'local thermal' bracket hbar kappa^4/(480 pi^2)
(NOT a derived RSET; shows the s-wave estimate is not conservative); clock and onset assumptions.
Output: DATA/E154_dimensional_budget.json
"""
import json, os, math
import sympy as sp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, hbar, Msun = 6.674e-11, 2.998e8, 1.0546e-34, 1.989e30
lp2 = hbar * G / c**3
rhoP = c**5 / (hbar * G**2)


def units_check():
    m = sp.Symbol("m", positive=True)
    rho_geom = m**-2; lp2s = m**2; kap = m**-1; r = m
    e151 = sp.simplify(48 * sp.pi * rho_geom / (lp2s * kap**2))
    principal = sp.simplify(192 * sp.pi**2 * rho_geom * r**2 / (lp2s * kap**2))
    return dict(E151_argument_units=str(e151 / (48 * sp.pi)), principal_argument_units=str(principal / (192 * sp.pi**2)))


def case(M_msun, rho_c):
    Mg = G * M_msun * Msun / c**2; rg = rho_c * G / c**2
    beta = 3 * Mg**2 / (2 * math.pi * rg)
    rm = (beta / (2 * Mg))**(1 / 3)
    for _ in range(60):
        rm = (beta / (2 * Mg - rm))**(1 / 3)
    fp = 2 * Mg / rm**2 - 4 * beta / rm**5          # exact f'(r_-)
    kap = abs(fp) / 2
    B_e151 = 0.5 * math.log(48 * math.pi * rg / (lp2 * kap**2))
    B_sw = 0.5 * math.log(192 * math.pi**2 * rg * rm**2 / (lp2 * kap**2))
    B_closed = 0.5 * math.log(12 * rhoP / rho_c)
    unamp = lp2 * kap**2 / (192 * math.pi**2 * rm**2) / rg                 # s-wave density at B = 0, over rho_c
    thermal = lp2 * kap**4 / (480 * math.pi**2) / rg                        # 4-D local-thermal bracket at B = 0
    return dict(M_msun=M_msun, rho_c=rho_c, kappa_per_m=kap, r_minus_m=rm, kappa_r_minus=kap * rm,
                B_E151=B_e151, B_swave=B_sw, B_closed=B_closed, dv_allowed_s=B_sw / (kap * c),
                unamplified_swave_over_rho_c=unamp, thermal4D_bracket_over_rho_c=thermal,
                B_thermal_bracket=0.5 * math.log(1 / thermal))


if __name__ == "__main__":
    out = dict(experiment="E154", units=units_check()); print(out["units"])
    rows = [case(M, rc) for M in (10, 4.3e6, 1e9) for rc in (1e70, 2.11355e96)]
    for r in rows:
        print({k: (round(v, 4) if isinstance(v, float) and abs(v) > 1e-3 and abs(v) < 1e4 else v) for k, v in r.items()})
    out["cases"] = rows
    out["clock_and_onset_audit"] = [
        "B is accumulated from the moment the outgoing boundary is within the near-horizon tracking region of r_- (after the bounce for the star surface); earlier exposure only increases B.",
        "Delta v is advanced time at r_-; along the outgoing core-side boundary dv/dtau = (E + Rdot)/f >= 1/E >= 1 (E <= 1), so the bound also holds (more strongly) in the boundary's proper time.",
        "The threshold 'observer energy <= rho_c' is a stated choice; B_max depends on it logarithmically.",
        "s-wave normalisation assumes the 2-D Polyakov field represents one 4-D s-wave mode with flux spread over 4 pi r^2; higher multipoles, the 4-D anomaly and state dependence are not included."]
    ok_b = all(abs(r["B_swave"] - (32.00 if r["rho_c"] < 1e80 else 1.69)) < 0.01 and abs(r["B_swave"] / r["B_closed"] - 1) < 1e-6 for r in rows)
    big = [r for r in rows if r["M_msun"] == 1e9 and r["rho_c"] > 1e80][0]
    out["verdict"] = dict(E154a=bool(out["units"]["E151_argument_units"] == "m**(-2)" and out["units"]["principal_argument_units"] == "1"),
                          E154b=bool(ok_b), E154c=bool(abs(big["dv_allowed_s"] / 4.7e-60 - 1) < 0.05))
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E154_dimensional_budget.json"), "w"), indent=1)
