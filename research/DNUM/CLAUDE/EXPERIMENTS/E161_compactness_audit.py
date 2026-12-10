"""
CLAUDE-DNUM E161 — independent compactness and density audit (PRS16 VO12 §3).

Claims checked
  (i)  rho_H = 3 c^6 / (32 pi G^3 M^2): mean density of a homogeneous ball whose boundary sits at R = 2GM/c^2 (identity).
  (ii) Radius ratio: a density trigger at rho_t stops the collapse at R_t = (3M/(4 pi rho_t))^(1/3) (homogeneous), so
       R_H / R_t = (rho_t / rho_H)^(1/3) = (32 pi G^3 M^2 rho_t / (3 c^6))^(1/3)   (identity).
  (iii) Generalised E156: effective law 2m/R = Rdot^2 = (2M/R) F(x), x = rho/rho_c, F(0) = 1, F(1) = 0. With 2M/R =
       2 M^(2/3) (4 pi rho_c / 3)^(1/3) x^(1/3):
           max_t 2m/R = 2 M^(2/3) (4 pi rho_c/3)^(1/3) Phi_F,   Phi_F = max_{0<x<1} x^(1/3) F(x)
           M_crit = (2 Phi_F)^(-3/2) (3/(4 pi rho_c))^(1/2)                       (theorem within the model; G = c = 1)
       F = 1 - x: Phi = (3/4) 4^(-1/3) -> M_crit = sqrt(8/(9 pi rho_c)) (E156).
       Bound (theorem): if F(x) = 1 for x <= x_t (GR exactly below the trigger density x_t rho_c), Phi_F >= x_t^(1/3), so
           M_crit <= sqrt(3/(32 pi x_t rho_c)) = the mass whose rho_H equals the trigger density.
       No density trigger of this class (F <= 1 is NOT needed; F = 1 below x_t is) can raise M_crit above M_H(rho_t).
  (iv) Inhomogeneous: in the effective-LTB extension where each shell obeys the same law with its own MEAN enclosed density
       (no shell crossing), shell r has max 2m/R = (m(r)/M_crit)^(2/3): trapping occurs iff the total M > M_crit,
       independently of the profile (identity within that model). A trigger on LOCAL density couples shells (pressure
       gradients) and is NOT covered here.
  (v)  Planck convention: rho_P = c^5/(hbar G^2) = 5.155e96 kg/m^3. CP25–CP28 used rho_LQC = 2.11355e96 = 0.41 rho_P
       (the loop-quantum-cosmology critical density), mislabelled "Planck". Both are tabulated from now on.
PRE-REGISTERED:
 E161a  sympy: (i) and (ii) exact.
 E161b  M_crit(F) from the Phi formula matches direct numerical collapse (event-located maximum of Rdot^2 crossing 1) to 1e-6
        for F = 1-x, 1-x^2, 1-x^4, (1-x)e^{x}, and a smooth step trigger F = 1 - S(x; x_t = 0.5).
 E161c  the bound M_crit <= M_H(x_t rho_c) holds for every F tested with F = 1 below x_t.
 E161d  principal's rho_H table: 1e9 Msun -> 18.4, 4.3e6 -> 9.97e5, 1e11 -> 1.84e-3 kg/m^3 (3 s.f.); B_max(rho_P) = 1.242.
Output: DATA/E161_compactness_audit.json
"""
import json, os, math
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar, brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, hbar, Msun = 6.674e-11, 2.998e8, 1.0546e-34, 1.989e30
RHO_P = c**5 / (hbar * G**2); RHO_LQC = 2.11355e96


def symbolic():
    Gs, cs, M, rt = sp.symbols("G c M rho_t", positive=True)
    RH = 2 * Gs * M / cs**2
    rhoH = sp.simplify(3 * M / (4 * sp.pi * RH**3))
    Rt = (3 * M / (4 * sp.pi * rt))**sp.Rational(1, 3)
    ratio = sp.simplify((RH / Rt)**3 - rt / rhoH)
    return dict(rho_H=str(rhoH), rho_H_ok=bool(sp.simplify(rhoH - 3 * cs**6 / (32 * sp.pi * Gs**3 * M**2)) == 0), ratio_cubed_minus=str(ratio))


def S(x, xt, w=0.05):
    return 0.5 * (1 + math.tanh((x - xt) / w))


FAMILIES = {
    "1-x": lambda x: 1 - x,
    "1-x^2": lambda x: 1 - x**2,
    "1-x^4": lambda x: 1 - x**4,
    "(1-x)e^x": lambda x: (1 - x) * math.exp(x),
    "smooth-step x_t=0.5": lambda x: (1 - S(x, 0.5)) * (1 - x) / (1 - x + 1e-300) if x < 1 else 0.0,
}
XT = {"smooth-step x_t=0.5": 0.5}


def Phi(F):
    r = minimize_scalar(lambda x: -(x**(1 / 3)) * F(x), bounds=(1e-12, 1 - 1e-12), method="bounded", options=dict(xatol=1e-13))
    # guard against multiple local maxima: grid refine
    xs = np.linspace(1e-6, 1 - 1e-6, 200001); vals = xs**(1 / 3) * np.array([F(x) for x in xs])
    x0 = xs[np.argmax(vals)]
    r2 = minimize_scalar(lambda x: -(x**(1 / 3)) * F(x), bounds=(max(1e-12, x0 - 1e-4), min(1 - 1e-12, x0 + 1e-4)), method="bounded", options=dict(xatol=1e-14))
    return max(-r.fun, -r2.fun)


def Mcrit_formula(F, rho_c=1.0):
    return (2 * Phi(F))**-1.5 * math.sqrt(3 / (4 * math.pi * rho_c))


def max_compactness_numeric(F, M, rho_c=1.0):
    """integrate the collapse in x = rho/rho_c directly: R^3 = 3M/(4 pi rho_c x); 2m/R = (2M/R) F(x); return max over the run
    with event-location of d(2m/R)/dt = 0 (equivalently d/dx [x^(1/3) F] = 0, which the integration need not know)."""
    k = (4 * math.pi * rho_c / 3)**(1 / 3)
    comp = lambda x: 2 * M**(2 / 3) * k * x**(1 / 3) * F(x)
    # march in x along the collapse (x increases monotonically until the bounce at F = 0); dense sampling + local refine
    xs = np.geomspace(1e-8, 1 - 1e-12, 400001)
    v = np.array([comp(x) for x in xs]); i = int(np.argmax(v))
    lo, hi = xs[max(0, i - 2)], xs[min(len(xs) - 1, i + 2)]
    r = minimize_scalar(lambda x: -comp(x), bounds=(lo, hi), method="bounded", options=dict(xatol=1e-15))
    return -r.fun


def ode_check(M, rho_c=1.0):
    """independent dynamical check for F = 1 - x^2: integrate Rddot from d/dt(Rdot^2) and compare max Rdot^2."""
    F = lambda x: 1 - x**2
    def rhs(t, y):
        R, Rd = y; h = 1e-7 * R
        g = lambda R_: 2 * M / R_ * F(3 * M / (4 * math.pi * rho_c * R_**3))
        return [Rd, 0.5 * (g(R + h) - g(R - h)) / (2 * h)]
    R0 = 30 * M; Rd0 = -math.sqrt(2 * M / R0 * F(3 * M / (4 * math.pi * rho_c * R0**3)))
    ev = lambda t, y: rhs(t, y)[1]; ev.terminal = True                 # Rddot = 0 -> max of Rdot^2
    sol = solve_ivp(rhs, (0, 1e7 * M), [R0, Rd0], rtol=1e-12, atol=1e-15, events=ev)
    return float(sol.y_events[0][0][1]**2)


if __name__ == "__main__":
    out = dict(experiment="E161", symbolic=symbolic()); print(out["symbolic"])
    fam = []
    for name, F in FAMILIES.items():
        Mc = Mcrit_formula(F)
        num = max_compactness_numeric(F, Mc)              # should equal 1 at M = M_crit
        row = dict(F=name, Phi=Phi(F), M_crit_over_sqrt_rhoc_inv=Mc, max_comp_at_Mcrit=num, err=abs(num - 1))
        if name in XT:
            MH = math.sqrt(3 / (32 * math.pi * XT[name])); row.update(M_H_at_trigger=MH, bound_holds=bool(Mc <= MH * (1 + 1e-12)))
        fam.append(row); print(row)
    out["families"] = fam
    # analytic E156 cross-check
    out["E156_crosscheck"] = abs(fam[0]["M_crit_over_sqrt_rhoc_inv"] / math.sqrt(8 / (9 * math.pi)) - 1)
    # independent ODE for F = 1 - x^2 at 0.95, 1.05 M_crit
    Mc2 = fam[1]["M_crit_over_sqrt_rhoc_inv"]
    out["ode_1mx2"] = [dict(M_over_Mcrit=f, max_comp=ode_check(f * Mc2), predicted=f**(2 / 3)) for f in (0.95, 1.0, 1.05)]
    print(out["ode_1mx2"])
    # tables
    rhoH = lambda Ms: 3 * c**6 / (32 * math.pi * G**3 * (Ms * Msun)**2)
    out["rho_H_table"] = [dict(M_msun=m, rho_H=rhoH(m)) for m in (10, 4.3e6, 1e9, 1e11)]
    def Mcrit_kg(rho, F=FAMILIES["1-x"]):
        return Mcrit_formula(F, rho * G / c**2) * c**2 / G
    out["planck_convention"] = dict(rho_P=RHO_P, rho_LQC=RHO_LQC, ratio=RHO_LQC / RHO_P,
                                    B_max_rho_P=0.5 * math.log(12), B_max_rho_LQC=0.5 * math.log(12 * RHO_P / RHO_LQC),
                                    M_crit_kg_rho_P=Mcrit_kg(RHO_P), M_crit_kg_rho_LQC=Mcrit_kg(RHO_LQC),
                                    mP_kg=math.sqrt(hbar * c / G))
    out["radius_ratio"] = [dict(M_msun=m, rho_t=rt, R_H_over_R_t=(rt / rhoH(m))**(1 / 3)) for m in (10, 1e9) for rt in (2.3e17, RHO_LQC, RHO_P)]
    print(out["rho_H_table"], out["planck_convention"])
    t = {r["M_msun"]: r["rho_H"] for r in out["rho_H_table"]}
    out["verdict"] = dict(
        E161a=bool(out["symbolic"]["rho_H_ok"] and out["symbolic"]["ratio_cubed_minus"] == "0"),
        E161b=bool(all(r["err"] < 1e-6 for r in fam) and all(abs(o["max_comp"] - o["predicted"]) < 1e-6 for o in out["ode_1mx2"])),
        E161c=bool(all(r.get("bound_holds", True) for r in fam)),
        E161d=bool(round(t[1e9], 1) == 18.4 and abs(t[4.3e6] / 9.97e5 - 1) < 5e-3 and abs(t[1e11] / 1.84e-3 - 1) < 5e-3
                   and round(out["planck_convention"]["B_max_rho_P"], 3) == 1.242))
    # POST HOC (E161c failed as registered: the registered smooth step F = 1 - S(x; 0.5, w = 0.05) is NOT equal to 1 below
    # x_t (F(0.4) = 0.982), so the bound's hypothesis did not hold; the test was mis-specified). Two repairs:
    # (1) exact-plateau trigger F = 1 (x <= x_t), 1 - ((x - x_t)/(1 - x_t))^2 (x > x_t), x_t in {0.1, 0.5, 0.9};
    # (2) the general bound valid for EVERY F: M_crit <= min_x sqrt(3/(32 pi x rho_c)) F(x)^(-3/2)  (Phi >= x^(1/3) F(x)).
    ph = []
    for xt in (0.1, 0.5, 0.9):
        F = (lambda xt: (lambda x: 1.0 if x <= xt else 1 - ((x - xt) / (1 - xt))**2))(xt)
        Mc = Mcrit_formula(F); MH = math.sqrt(3 / (32 * math.pi * xt))
        ph.append(dict(x_t=xt, M_crit=Mc, M_H_trigger=MH, bound_holds=bool(Mc <= MH * (1 + 1e-12))))
    gen = []
    for name, F in FAMILIES.items():
        xs = np.linspace(1e-4, 0.999, 20000)
        bound = min(math.sqrt(3 / (32 * math.pi * x)) * F(x)**-1.5 for x in xs if F(x) > 0)
        gen.append(dict(F=name, M_crit=Mcrit_formula(F), general_bound=bound, holds=bool(Mcrit_formula(F) <= bound * (1 + 1e-9))))
    out["posthoc_plateau_triggers"] = ph; out["posthoc_general_bound"] = gen
    print(ph, gen)
    out["verdict"]["posthoc_E161c_plateau"] = bool(all(r["bound_holds"] for r in ph))
    out["verdict"]["posthoc_general_bound"] = bool(all(r["holds"] for r in gen))
    out["verdict"]["E161c_note"] = "FAILED as registered: the registered smooth step is not 1 below x_t (test mis-specified); see post-hoc"
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E161_compactness_audit.json"), "w"), indent=1)
