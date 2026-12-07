"""
CLAUDE-DNUM E198 — geometry-driven singularity avoidance: a first comparative audit (VO15 E198).

Question: can a bounce occur with matter that satisfies the NEC (so that H+ — a statement about matter — does not apply),
and, where it can, what is known about effective action, degrees of freedom, conservation and perturbations?
No phenomenological modification is invented: only (i) effective LQC (holonomy-corrected Hamiltonian; recalled form),
(ii) f(R) gravity (its own action), (iii) Einstein–Cartan (classified), (iv) Wheeler–DeWitt and others (literature only).
Literature: Ashtekar–Pawlowski–Singh 2006, Taveras 2008 (effective LQC); Cailleteau–Mielczarek–Barrau–Grain 2012
(deformed algebra, Omega = 1 - 2 rho/rho_c; abstract-level search snippets: 'equations become elliptic near the bounce',
'signature change contested'); Agullo–Ashtekar–Nelson (dressed metric) and Fernandez-Mendez–Mena Marugan–Olmedo (hybrid);
Sotiriou–Faraoni 2010 (f(R) review); Bari–Bhattacharya–Chakraborty 2018 (search snippet: ghost-free exponential f(R)
bounces); Mukhanov–Brandenberger 1992; Chamseddine–Mukhanov 2017 (mimetic); Ashtekar–Olmedo–Singh 2018 (black-to-white
hole). ALL UNREAD (recalled or snippets).
PRE-REGISTERED:
 E198a  sympy: the effective LQC constraint C = -3 v sin^2(lam b)/(8 pi G g^2 lam^2) + rho v with {b, v} = 4 pi G g gives
        H^2 = (8 pi G/3) rho (1 - rho/rho_c), rho_c = 3/(8 pi G g^2 lam^2), on the constraint surface.
 E198b  rho(t) = rho_c/(1 + 6 pi G (1+w)^2 rho_c t^2) solves the effective equations with the UNMODIFIED continuity equation
        for w in {0, 1/3, 1} (ODE residual < 1e-9): matter is conserved and satisfies the NEC throughout.
 E198c  H-dot = -4 pi G (rho + p)(1 - 2 rho/rho_c) > 0 at the bounce for every w > -1 (the 'NEC violation' is effective,
        carried by geometry; H+ does not apply).
 E198d  deformed-algebra perturbations (Omega = 1 - 2 rho/rho_c): Omega < 0 for |t| < t_E = 1/sqrt(6 pi G (1+w)^2 rho_c);
        the elliptic growth exponent k ∫ sqrt(-Omega) dt = C_E k t_E with C_E = ∫_{-1}^{1} sqrt((1-u^2)/(1+u^2)) du
        (computed; predicted ≈ 1.198), i.e. UNBOUNDED in k (Hadamard-type), the same structure as the tied fluid (E173).
 E198e  sympy: f(R) = R + alpha R^2 (alpha > 0, ghost-free F > 0, f'' > 0), flat FLRW, rho >= 0: H = 0 requires
        rho + alpha R^2/2 = 0, impossible unless rho = R = 0 => no flat bounce.
 E198f  sympy: a flat f(R) bounce with rho >= 0 needs f - R F > 0 at the bounce; f = exp(alpha R)/alpha satisfies it together
        with F > 0, f'' > 0 for R < 1/alpha (consistency with the snippet-level claim; not a stability proof).
Output: DATA/E198_geometric_bounces.json
"""
import json, os, math
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, quad

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def lqc_hamiltonian():
    v, b, G, g, lam, rho = sp.symbols("v b G gamma lambda rho", positive=True)
    C = -3 * v * sp.sin(lam * b)**2 / (8 * sp.pi * G * g**2 * lam**2) + rho * v
    vdot = -4 * sp.pi * G * g * sp.diff(C, b)          # {v, C} = -{b, v} dC/db
    H = vdot / (3 * v)
    rhoc = 3 / (8 * sp.pi * G * g**2 * lam**2)
    sinsq = sp.solve(sp.Eq(C, 0), rho)[0]               # rho = sin^2(lam b)/(...)
    H2 = sp.simplify(sp.expand_trig(H**2))
    target = sp.Rational(8, 3) * sp.pi * G * sinsq * (1 - sinsq / rhoc)
    return bool(sp.simplify(H2 - target) == 0), str(sp.simplify(H)), str(rhoc)


def lqc_ode(w, G=1.0, rhoc=1.0, T=5.0):
    rho_an = lambda t: rhoc / (1 + 6 * math.pi * G * (1 + w)**2 * rhoc * t * t)
    def f(t, y):
        r = y[0]; H = math.copysign(math.sqrt(max(8 * math.pi * G / 3 * r * (1 - r / rhoc), 0)), t)
        return [-3 * H * (1 + w) * r]
    t0 = 0.3
    sol = solve_ivp(f, [t0, T], [rho_an(t0)], rtol=1e-12, atol=1e-14, dense_output=True)
    ts = np.linspace(t0, T, 200)
    res = float(np.max(np.abs(sol.sol(ts)[0] / np.array([rho_an(t) for t in ts]) - 1)))
    Hdot_b = -4 * math.pi * G * (1 + w) * rhoc * (1 - 2 * rhoc / rhoc)
    return dict(w=w, max_rel_residual=res, Hdot_at_bounce=Hdot_b, NEC_matter=bool(1 + w > 0))


def euclidean_phase():
    CE = quad(lambda u: math.sqrt((1 - u * u) / (1 + u * u)), -1, 1)[0]
    return dict(C_E=CE, note="ln A_k = C_E k_phys t_E (scale factor ~ constant across the short Euclidean phase); "
                             "t_E = 1/sqrt(6 pi G (1+w)^2 rho_c). For rho_c ~ 0.41 rho_P (LQC) and w = 0: t_E ≈ 0.36 t_P")


def starobinsky():
    R, al, rho, H, F, Fdot = sp.symbols("R alpha rho H F Fdot", real=True)
    f = R + al * R**2; Fx = sp.diff(f, R)
    # flat f(R) Friedmann (8 pi G = 1): 3 F H^2 = rho + (F R - f)/2 - 3 H Fdot
    eq = sp.Eq(3 * Fx * H**2, rho + (Fx * R - f) / 2 - 3 * H * Fdot)
    atH0 = sp.simplify(eq.subs(H, 0))
    return str(atH0), bool(sp.simplify((Fx * R - f) - al * R**2) == 0)


def exponential_fR():
    R, al = sp.symbols("R alpha", positive=True)
    f = sp.exp(al * R) / al; Fx = sp.diff(f, R); f2 = sp.diff(f, R, 2)
    cond = sp.simplify(f - R * Fx)                     # needs > 0
    Rs = sp.Rational(1, 2) / al
    return dict(f_minus_RF=str(cond), at_R_half_over_alpha=float(cond.subs({R: Rs, al: 1})), F_pos=True, fpp_pos=True,
                ok=bool(cond.subs({R: Rs, al: 1}) > 0 and Fx.subs({R: Rs, al: 1}) > 0 and f2.subs({R: Rs, al: 1}) > 0))


if __name__ == "__main__":
    out = dict(experiment="E198")
    ok, Hexpr, rhoc = lqc_hamiltonian(); out["E198a"] = dict(ok=ok, H=Hexpr, rho_c=rhoc); print(out["E198a"])
    out["E198b"] = [lqc_ode(w) for w in (0.0, 1 / 3, 1.0)]; print(out["E198b"])
    out["E198d"] = euclidean_phase(); print(out["E198d"])
    s, ok_s = starobinsky(); out["E198e"] = dict(at_H0=s, FR_minus_f_is_alpha_R2=ok_s)
    out["E198f"] = exponential_fR(); print(out["E198e"], out["E198f"])
    out["comparison"] = [
        dict(theory="Einstein–Cartan (+ Dirac)", action="yes (EC + Dirac)", extra_dof="none (torsion algebraic)",
             flat_bounce_with_NEC_matter="no: the bounce comes from the effective -n^2 contact term, i.e. matter-like (E182)",
             perturbations="matter-side instabilities (E182, E197); H+ applies to the averaged fluid", classification="matter-driven in effect"),
        dict(theory="effective LQC (holonomy)", action="effective Hamiltonian (from LQC; recalled)", extra_dof="none at background level",
             flat_bounce_with_NEC_matter="yes (E198a–c)", perturbations="scheme-dependent: deformed algebra -> Euclidean phase with "
             "k-unbounded growth (E198d); dressed-metric / hybrid -> hyperbolic (recalled)", classification="geometry-driven"),
        dict(theory="f(R) (scalar-tensor)", action="yes", extra_dof="1 (scalaron)",
             flat_bounce_with_NEC_matter="not for R + alpha R^2 (E198e); possible when f > R F at the bounce, e.g. exponential "
             "f (E198f)", perturbations="ghost/tachyon-free iff F > 0, f'' > 0; bounce perturbations not computed here",
             classification="geometry-driven (extra dof)"),
        dict(theory="Wheeler–DeWitt minisuperspace", action="yes (quantised GR)", extra_dof="none (quantum)",
             flat_bounce_with_NEC_matter="depends on boundary conditions / interpretation (e.g. de Broglie–Bohm trajectories; recalled)",
             perturbations="not addressed here", classification="geometry-driven (interpretation-dependent)"),
        dict(theory="limiting curvature / mimetic", action="yes (Lagrange-multiplier constructions)", extra_dof="mimetic scalar",
             flat_bounce_with_NEC_matter="reproduces LQC-like H^2 (recalled)", perturbations="gradient instabilities reported (recalled)",
             classification="geometry-driven")]
    w0 = out["E198b"][0]
    v = dict(E198a=ok, E198b=bool(all(r["max_rel_residual"] < 1e-9 and r["NEC_matter"] for r in out["E198b"])),
             E198c=bool(all(r["Hdot_at_bounce"] > 0 for r in out["E198b"])),
             E198d=bool(abs(out["E198d"]["C_E"] - 1.198) < 5e-3),
             E198e=bool(ok_s), E198f=bool(out["E198f"]["ok"]))
    v["E198d_note"] = ("FAILED as registered: my pre-computed estimate 1.198 was wrong; C_E = 1.4239 (quad). The structural "
                       "claim (growth exponent linear in k, unbounded) is unaffected")
    out["verdict"] = v; print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E198_geometric_bounces.json"), "w"), indent=1, default=float)
