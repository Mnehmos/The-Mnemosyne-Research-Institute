"""
CLAUDE-DNUM E159 + E160 — semiclassical backreaction control and quantum-nucleation feasibility (PRS15 §9–§10 / VO11 items 9–10).

E159 (controlled approximation only). Test-field semiclassics at the CP27 inner horizon is a perturbative expansion in
   eps(dv) = <T>_amplified / rho_c = eps0 * exp(2 kappa dv),   eps0 = unamplified s-wave density / rho_c  (E154).
First-order backreaction (linear response of the geometry) is CONTROLLED only while eps << 1. We compute, per E154 case,
   dv_ctrl (eps = 0.1) and dv_* (eps = 1); and the same with the 4-D local-thermal bracket (E154, a bracket, not an RSET).
What we can say inside the controlled window: the geometry is the CP27 one up to O(eps) corrections (identity-level statement
   of perturbation theory). What we cannot say: anything at eps ~ 1, which is exactly where E154 places the survival question.
   No full 4-D RSET on a dynamical regular-BH background exists in this programme; that is the MISSING THEORY (recorded).
PRE-REGISTERED:
 E159a  dv_* kappa = B_max (E154, s-wave) to 1e-9 relative for all six cases (consistency identity).
 E159b  for the 4-D thermal bracket eps0 > 1 in all six cases, i.e. there is no controlled window at all under that bracket.

E160 (feasibility, NOT a derivation). FGG / FMP (Farhi–Guth–Guven 1990; Fischler–Morgan–Polchinski 1990) are UNREAD here (access
blocked); the commonly quoted scaling of the tunnelling suppression, exp(-S) with S of order the exterior black-hole entropy
A/(4 l_p^2) = 4 pi (M/m_p)^2, is used ONLY as a RECALLED order-of-magnitude assumption, flagged as such. We tabulate S for the
masses relevant to DNUM and record the dichotomy: wherever S = O(1) the masses are Planckian and the semiclassical (Euclidean)
calculation is itself uncontrolled; wherever the calculation is controlled (S >> 1), the rate is suppressed by exp(-S).
 E160a  S(M_crit, Planck rho_c) < 100 and S(1 Msun) > 1e70 (numerical statement about the recalled formula).
Output: DATA/E159_160_backreaction_nucleation.json
"""
import json, os, math
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, hbar, Msun = 6.674e-11, 2.998e8, 1.0546e-34, 1.989e30
mp_kg = math.sqrt(hbar * c / G)


def e159():
    d = json.load(open(os.path.join(ROOT, "DATA", "E154_dimensional_budget.json")))
    rows = []
    for r in d["cases"]:
        k = r["kappa_per_m"] * c   # 1/s
        e0 = r["unamplified_swave_over_rho_c"]; e0t = r["thermal4D_bracket_over_rho_c"]
        dv_star = -math.log(e0) / (2 * k); dv_ctrl = (math.log(0.1) - math.log(e0)) / (2 * k)
        rows.append(dict(M_msun=r["M_msun"], rho_c=r["rho_c"], eps0_swave=e0, eps0_thermal=e0t,
                         dv_ctrl_s=dv_ctrl, dv_star_s=dv_star, kappa_dvstar=k * dv_star, B_max=r["B_swave"],
                         rel=abs(k * dv_star / r["B_swave"] - 1), thermal_controlled_window=bool(e0t < 1)))
    return rows


def e160():
    Mcrit = lambda rho_c: math.sqrt(8 / (9 * math.pi * rho_c * G / c**2)) * c**2 / G
    rows = []
    for name, M in (("M_crit (Planck rho_c)", Mcrit(2.11355e96)), ("M_crit (toy 1e70)", Mcrit(1e70)), ("1 Msun", Msun),
                    ("10 Msun", 10 * Msun), ("4.3e6 Msun", 4.3e6 * Msun), ("1e9 Msun", 1e9 * Msun)):
        rows.append(dict(case=name, M_kg=M, M_over_mp=M / mp_kg, S_recalled=4 * math.pi * (M / mp_kg)**2,
                         log10_S=math.log10(4 * math.pi * (M / mp_kg)**2)))
    return rows


if __name__ == "__main__":
    out = dict(experiment="E159_E160")
    out["E159"] = e159(); out["E160"] = e160()
    for r in out["E159"]: print(r)
    for r in out["E160"]: print(r)
    out["verdict"] = dict(E159a=bool(all(r["rel"] < 1e-9 for r in out["E159"])),
                          E159b=bool(all(not r["thermal_controlled_window"] for r in out["E159"])),
                          E160a=bool(out["E160"][0]["S_recalled"] < 100 and out["E160"][2]["S_recalled"] > 1e70))
    out["missing_theory"] = [
        "4-D renormalised stress tensor (state-dependent, all multipoles) on a DYNAMICAL regular-BH / bounce background, through eps ~ 1.",
        "Self-consistent semiclassical evolution beyond linear response (no controlled small parameter once eps ~ 1).",
        "A Euclidean / Hamiltonian tunnelling calculation for the DNUM bounce geometry (FGG/FMP unread; their applicability to a "
        "torsion-bounce interior with NEC violation at the bounce is not established).",
        "A measure / interpretation of a nucleation 'rate' for a disconnected child spacetime (FMP-type ambiguities, recalled, unverified)."]
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E159_160_backreaction_nucleation.json"), "w"), indent=1)
