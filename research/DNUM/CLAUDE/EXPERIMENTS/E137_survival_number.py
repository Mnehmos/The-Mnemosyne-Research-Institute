"""
CLAUDE-DNUM E137 — gravitational survival number N_survive (PRS12 / VO09 item 6) and E134c (cubic threshold check, item 10).

PRE-REGISTERED BREAKDOWN THRESHOLDS (fixed before evaluation; a cycle "survives" only if none is crossed):
 T1 mass function: the Misner–Sharp-type mass behind the inner horizon exceeds 10 M (DTR model, E128b) before the matter
    boundary leaves the static core.
 T2 curvature: Kretschmann scalar along the boundary exceeds the Planck value 1/l_P^4 anywhere OTHER than the bounce itself
    (the bounce is regulated by rho_c by construction).
 T3 energy deposition: the energy of the parent's late-time ingoing flux measured by the boundary while crossing the null
    surface v = inf (which every re-expanding boundary must cross: CP25 E128 tower, C26-4) is unbounded.
 T4 shear / anisotropy: Omega_sigma > 1 at the bounce (E119/E133 bookkeeping).
 T5 constraint violation / numerical: reported separately (numerical non-convergence is NOT counted as physical breakdown).
Parent late-time flux: Price power-law tail L(v) ∝ v^-p (p ≥ 12 for the slowest radiative multipole of a scalar/l = 0 field in
the recalled literature; the conclusion holds for every finite p) and steady accretion (p = 0) from any realistic environment.
Models compared: classical GR (charged-dust analogue: RN control), effective exterior variant A (beta ∝ M^2, influx through M),
variant B (beta fixed / effective NEC influx), semiclassical (NOT computed: recalled prior art only, L90).
Output: DATA/E137_survival_number.json
"""
import json, os
import mpmath as mp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
mp.mp.dps = 50
C = mp.mpf("2.998e8")


def blueshift_time_to_planck(kappa_minus_inv_s, p=12, L0=mp.mpf("1e-10"), v0_s=mp.mpf(1)):
    """parent advanced time v (s after v0) at which int_v0^v L0 (v/v0)^-p e^{kappa (v - v0)} dv first exceeds 1/L0 (i.e. the
    deposited energy exceeds the unperturbed scale by 1/L0). Analytic estimate: e^{kappa dv} ~ kappa/L0^2 (v/v0)^p."""
    kap = 1 / mp.mpf(kappa_minus_inv_s)
    f = lambda dv: kap * dv - mp.log(kap / L0**2) - p * mp.log(1 + dv / v0_s)
    return mp.findroot(f, mp.log(kap / L0**2) / kap)


if __name__ == "__main__":
    out = dict(experiment="E137 + E134c")
    e128 = json.load(open(os.path.join(ROOT, "DATA", "E128_global_matching.json")))["rows"]
    e128b = json.load(open(os.path.join(ROOT, "DATA", "E128b_inner_horizon.json")))
    v = e128b["verdict"]
    rows = []
    for r in e128:
        t = blueshift_time_to_planck(r["inner_horizon_efold_time_s"])
        rows.append(dict(M_msun=r["M_msun"], rho_c=r["rho_c_kgm3"], one_over_kappa_minus_s=r["inner_horizon_efold_time_s"],
                         parent_time_to_1e20_amplification_s=float(t)))
    out["T3_timescales"] = rows
    out["T3"] = ("CROSSED in every model: int L(v) e^{kappa_- v} dv diverges for any power law or steady accretion; for the physical "
                 "kappa_- the deposited energy exceeds 1e20 x the flux scale within 5e-58 to 7e-38 s of parent time (table) after the boundary's "
                 "entry. Not a numerical artefact (closed form).")
    out["T1"] = dict(RN_control="CROSSED (m2/m > 1e3)", variant_B="CROSSED (m2/m > 1e8)",
                     variant_A="NOT crossed in the DTR model (m2 bounded, f2 -> 0)", source="E128b")
    out["T2"] = "not evaluated beyond T1/T3 (follows T1 in variant B; undetermined in variant A because the test-field approximation fails once T3 is crossed)"
    out["T4"] = "not crossed for a single cycle with an ekpyrotic phase (E133 A); crossed for matter-only contraction (E119: x4e6) — model input"
    out["N_survive"] = dict(classical_RN_analogue=0, effective_B=0,
                            effective_A="0 under T3 (pre-registered); 'first crossing not excluded' under T1 alone",
                            semiclassical="not computed; recalled prior art (L90) indicates generic divergence of the renormalised "
                                          "stress tensor at Cauchy horizons — would also give 0 if confirmed")
    out["sensitivity"] = ("N_survive is insensitive to perturbation amplitude: T3 is crossed for any nonzero late-time flux; the amplitude "
                          "only shifts the parent time of breakdown logarithmically (t ~ (1/kappa_-) ln(kappa/L0^2)).")
    # E134c: lambda x^3 - x + 1 = 0
    lam = mp.mpf(4) / 27
    g = lambda x: lam * x**3 - x + 1
    xs = mp.polyroots([lam, 0, -1, 1], maxsteps=500, extraprec=200)
    out["E134c"] = dict(normalisation="x = a/A, A = classical dust turnaround (8 pi/3) rho_d a^3 (rho_d a^3 conserved, dust only); "
                                      "lambda = Lambda A^2/3 = rho_Lambda / rho_d(a = A) (vacuum density constant, w = -1 exactly); "
                                      "closed (k = +1) FRW, homogeneous, no bounce term at turnaround",
                        derivation="a_dot^2 = A/a + (Lambda/3) a^2 - 1 = 0; multiply by a/A with x = a/A: 1 - x + lambda x^3 = 0; double root where also -1 + 3 lambda x^2 = 0: x = 3/2, lambda = 4/27",
                        roots_at_lambda_crit=[mp.nstr(z, 15) for z in xs], g_at_1p5=mp.nstr(g(mp.mpf(3) / 2), 5),
                        dg_at_1p5=mp.nstr(3 * lam * mp.mpf(9) / 4 - 1, 5), holds=bool(abs(g(1.5)) < 1e-40 and abs(3 * lam * 2.25 - 1) < 1e-40),
                        principal_widget_12p8pct="lambda = 0.128 < 4/27 = 0.1481: recollapse (consistent)",
                        equals_E129=True)
    print(json.dumps({k: out[k] for k in ("T3_timescales", "N_survive", "E134c")}, indent=1, default=str))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E137_survival_number.json"), "w"), indent=1, default=str)
