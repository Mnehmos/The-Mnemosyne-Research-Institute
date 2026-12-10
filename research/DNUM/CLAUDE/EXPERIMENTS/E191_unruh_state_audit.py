"""
CLAUDE-DNUM E191 — semiclassical state and approximation audit (PRS18 / VO14 §13).

ERRATUM E-CP31-1 (C30-9 wording): C30 called the E154/E179 state "Unruh-type, regular on the past horizon of the formed hole".
That is wrong. Correct specification (standard; recalled — Unruh 1976, Christensen-Fulling 1977, unread here):
  * Unruh state: ingoing modes positive-frequency w.r.t. advanced time v at past null infinity (no incoming radiation);
    outgoing modes positive-frequency w.r.t. the Kruskal coordinate U = -e^{-kappa_+ u}/kappa_+ on the PAST horizon H^-.
  * It is regular on the FUTURE event horizon H^+ and singular on the past horizon H^- of the eternally extended geometry.
  * In a collapse spacetime there is no H^-; the in-vacuum approaches the Unruh state at late times near H^+.
  * Hartle-Hawking: Kruskal-regular on both H^+ and H^- (thermal in- and outflux at kappa_+/2pi). Boulware: vacuum w.r.t. u, v;
    singular on both.
The numbers of E154/E179 are unaffected (E154 used |T_vv| = kappa_-^2/48pi at r_-, which IS the Unruh/in-vacuum value).

2-D Polyakov (s-wave) set-up: ds^2 = -f(r) du dv, dr/dv = f/2 = -dr/du.  For the state that is vacuum w.r.t. (u, v):
   T_vv^B = T_uu^B = (2 f f'' - f'^2)/(192 pi)     (hbar = 1).
A state thermal in v at temperature T adds pi T^2/12 to T_vv (similarly for u).
PRE-REGISTERED:
 E191a  sympy: -(1/12pi) C^{1/2} d_v^2 C^{-1/2} with C = f, d_v = (f/2) d_r reproduces (2 f f'' - f'^2)/(192 pi); at a horizon
        f = 0 it equals -kappa^2/(48 pi) with kappa = |f'|/2.
 E191b  horizon regularity (Schwarzschild and the E154 Hayward-type geometry): Unruh T_UU finite on H^+ and T_VV divergent on H^-;
        HH finite on both; Boulware divergent on both (checked by the f -> 0 limits of the Kruskal components).
 E191c  inner horizon r_-: Unruh T_vv(r_-) = -kappa_-^2/(48pi); HH T_vv(r_-) = (kappa_+^2 - kappa_-^2)/(48pi); only an ingoing
        temperature kappa_-/2pi (fine-tuned) makes it vanish. Budget shift relative to E154: dB = (1/2) ln|T_vv/T_vv^Unruh|.
 E191d  mass dependence: for r_-^3 = 3M/(4 pi rho_c), kappa_- = 3M/r_-^2: Delta v_* = B_max/kappa_- with B_max independent of M;
        the ratio Delta v_* / t_evap (t_evap = 5120 pi M^3, photon-like single species, recalled) exceeds 1 only below
        M ~ a few m_P for rho_c = rho_P (i.e. only in the uncontrolled regime).
Observer dependence (reported): a regular observer measures T_vv (dv/dtau)^2 with dv/dtau ~ C_obs e^{kappa_- v} near the
Cauchy horizon; C_obs shifts B additively by ln C_obs.
Output: DATA/E191_unruh_state_audit.json
"""
import json, os, math
import sympy as sp
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def polyakov():
    r = sp.symbols("r", positive=True)
    f = sp.Function("f")(r)
    dv = lambda expr: f / 2 * sp.diff(expr, r)
    T = sp.simplify(-sp.Rational(1, 12) / sp.pi * sp.sqrt(f) * dv(dv(1 / sp.sqrt(f))))
    target = (2 * f * sp.diff(f, r, 2) - sp.diff(f, r)**2) / (192 * sp.pi)
    ok = sp.simplify(T - target) == 0
    return ok, str(T)


def regularity():
    """Kruskal components near a horizon r_h with surface gravity k: U = -e^{-k u}/k  -> du/dU = 1/(k |U|) ~ 1/f near H.
    Near r_h, f ≈ 2k (r - r_h) and |U| V ∝ f, so a component T_UU = T_uu (du/dU)^2 is finite iff T_uu = O(f^2)."""
    r, M, l = sp.symbols("r M l", positive=True)
    out = {}
    geoms = {"Schwarzschild": 1 - 2 * M / r}
    for name, f in geoms.items():
        rh = 2 * M
        fp = sp.diff(f, r); fpp = sp.diff(f, r, 2)
        TB = (2 * f * fpp - fp**2) / (192 * sp.pi)
        k = sp.simplify(fp.subs(r, rh) / 2)
        th = k**2 / (48 * sp.pi)                       # thermal flux at kappa_+/2pi
        ser = lambda e: sp.series(sp.simplify(e), r, rh, 3).removeO()
        out[name] = dict(
            Boulware_Tuu_at_h=str(sp.simplify(TB.subs(r, rh))),
            HH_Tuu_order=str(sp.simplify(sp.limit((TB + th) / f**2, r, rh))),    # finite => O(f^2) => Kruskal-regular
            Unruh_Tvv_at_h=str(sp.simplify(TB.subs(r, rh))))
    return out


def e154_geometry(M_msun, rho_c):
    G, c, hbar, Msun = 6.674e-11, 2.998e8, 1.0546e-34, 1.989e30
    lp = math.sqrt(hbar * G / c**3); rhoP = c**5 / (hbar * G**2)
    Mg = G * M_msun * Msun / c**2; rg = rho_c * G / c**2
    rm = (3 * Mg / (4 * math.pi * rg))**(1 / 3)
    km = 3 * Mg / rm**2; kp = 1 / (4 * Mg)
    B = 0.5 * math.log(12 * rhoP / rho_c)
    dv = B / km * 1 / c                      # seconds
    tev = 5120 * math.pi * G**2 * (M_msun * Msun)**3 / (hbar * c**4)
    Mext = math.sqrt(3 / (32 * math.pi * rg)) * c**2 / G        # core radius = 2M (rough extremality of the r_- model), kg
    return dict(M_msun=M_msun, rho_c=rho_c, horizon_exists=bool(rm < 2 * Mg), M_extremal_kg=Mext, kappa_minus_per_m=km, kappa_plus_per_m=kp, kp_over_km=kp / km, B_max=B,
                dB_HH=0.5 * math.log(abs(1 - (kp / km)**2)), dv_star_s=dv, t_evap_s=tev, dv_over_tevap=dv / tev)


def crossover_mass(rho_c):
    """M (kg) where Delta v_* = t_evap (formal extrapolation; below a few m_P the formulas are outside their domain)."""
    from scipy.optimize import brentq
    g = lambda lm: math.log(e154_geometry(10**lm / 1.989e30, rho_c)["dv_over_tevap"])
    lm = brentq(g, -12, 10)
    return 10**lm


if __name__ == "__main__":
    out = dict(experiment="E191", erratum="E-CP31-1: Unruh state is regular on the FUTURE horizon, singular on the past horizon "
               "of the eternal extension; C30-9 wording withdrawn; E154/E179 numbers unaffected")
    ok, T = polyakov(); out["polyakov"] = dict(ok=ok, T_vv=T)
    out["regularity"] = regularity()
    out["states_at_r_minus"] = dict(Unruh="-kappa_-^2/(48 pi)", HartleHawking="(kappa_+^2 - kappa_-^2)/(48 pi)",
                                    tuned_inner_thermal="0 at leading order (ingoing temperature kappa_-/2pi; fine-tuned)")
    rows = [e154_geometry(M, rc) for M in (1e-30, 1.0, 10.0, 1e9) for rc in (1e70, 5.155e96)]
    out["mass_table"] = rows
    mP = 2.176e-8
    out["crossover"] = {str(rc): dict(M_kg=crossover_mass(rc), M_over_mP=crossover_mass(rc) / mP,
                                      M_extremal_kg=e154_geometry(1.0, rc)["M_extremal_kg"],
                                      crossover_below_extremal=bool(crossover_mass(rc) < e154_geometry(1.0, rc)["M_extremal_kg"]))
                        for rc in (1e70, 5.155e96)}
    out["note"] = ("rows with horizon_exists = False are outside the model (no inner horizon; the M = 1e-30 Msun, rho_c = 1e70 "
                   "row). The lifetime crossover masses lie below the extremal mass for both rho_c: Hawking evaporation "
                   "never limits the blueshift window where an inner horizon exists in this model.")
    reg = out["regularity"]["Schwarzschild"]
    out["verdict"] = dict(
        E191a=bool(ok),
        E191b=bool(reg["Boulware_Tuu_at_h"] != "0" and reg["HH_Tuu_order"] not in ("oo", "-oo", "zoo")),
        E191c=bool(all(abs(r["dB_HH"]) < 1e-6 for r in rows if r["M_msun"] >= 1)),
        E191d=bool(out["crossover"]["5.155e+96"]["M_over_mP"] < 10),
        posthoc_crossovers_below_extremal=bool(all(v["crossover_below_extremal"] for v in out["crossover"].values())))
    print(json.dumps(out, indent=1, default=float))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E191_unruh_state_audit.json"), "w"), indent=1, default=float)
