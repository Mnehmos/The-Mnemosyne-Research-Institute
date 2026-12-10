"""
CLAUDE-DNUM E182 / E183 — microscopic Einstein–Cartan matter and published-bounce reproduction (PRS18 §4 / VO14 §4–5).

LITERATURE STATUS: all VO14 §5 sources UNREAD (arxiv.org / doi.org fail DNS in this session):
 Alexander et al. 2014 Fermi-bounce (PRD 90 123510); arXiv:1512.06074; PRD 102 083509 (ECD-Maxwell); Luz & Mena 2025;
 GRG 2026 (doi 10.1007/s10714-026-03547-w); Poplawski. Hehl & Datta 1971 (J. Math. Phys. 12, 1334) and Kerlick 1975 are RECALLED.
 Nothing below claims to reproduce a specific paper's equations or numbers.

E182 PART 1 — torsion elimination (structure, sympy): for a Dirac source only the axial torsion vector S couples. With
  L(S) = c1 S.S/(2 kappa) + c2 S.J_A + L_Dirac(Levi-Civita),  dL/dS = 0  =>  S = -(kappa c2/c1) J_A  (algebraic, non-dynamical),
  L_eff = L_Dirac - (kappa c2^2 / (2 c1)) J_A.J_A   — a four-fermion axial-axial contact term (Hehl–Datta form, recalled
  coefficient 3 kappa/16 up to convention-dependent sign).
E182 PART 2 — Fierz identities (numerical, random commuting spinors, Dirac representation, metric (+,-,-,-)):
  J_V.J_V = sigma^2 + omega^2 = -J_A.J_A,  J_V.J_A = 0,  sigma = psibar psi, omega = psibar i g5 psi.  => J_A spacelike/null.
E182 PART 3 — principal symbol: the Hehl–Datta equation i g^mu D_mu psi - m psi = lambda (psibar g5 g_a psi) g5 g^a psi has
  principal part g^mu k_mu (the interaction is algebraic): det = (k.k)^2, alpha^i = g^0 g^i Hermitian => symmetric hyperbolic,
  characteristic speeds = c.  Coupled Einstein–Cartan–Dirac local well-posedness: Luz & Mena 2025 (principal summary, unread).
E182 PART 4 — 1+1 toy linear stability (Soler / Gross–Neveu class, scalar channel, FLAT space; NOT the axial ECD channel):
  i psi_t = -i s1 psi_x + s3 (m - g s) psi,  s = psi^dag s3 psi.  Homogeneous state psi0 = e^{-i w t}(a, 0), w = m - g a^2.
  Its homogeneous energy density is eps = m n - (g/2) n^2 with n = a^2 — the SAME functional form as the E167/CI18 tied dust
  (alpha = g/2), whose fluid description is Hadamard ill-posed (E173).
PRE-REGISTERED:
 E182a  sympy: S = -(kappa c2/c1) J_A and L_eff = -(kappa c2^2/(2 c1)) J_A^2.
 E182b  Fierz: for 1000 random complex spinors |J_V^2 - (sigma^2+omega^2)| and |J_A^2 + (sigma^2+omega^2)| < 1e-12 (relative).
 E182c  symbol: det(g^mu k_mu) = (k.k)^2 symbolically; alpha^i Hermitian.
 E182d  toy: for g a^2 / m in {0.2, 0.5} (both signs of g), the maximal linear growth rate max_k Im(lambda) is FINITE and
        Im(lambda) -> 0 for k/m > 50 (no Hadamard ill-posedness), whereas the tied-fluid rate k sqrt(-c_s^2) grows without bound.
 E182e  toy vs fluid at long wavelength: for the case with fluid c_s^2 < 0 (g > 0, n < m/g), the field growth rate at k/m = 1e-3
        agrees with the fluid rate k sqrt(-c_s^2) within 20 %  (tests whether the fluid is the k -> 0 limit).
E183a  exact Fermi-bounce-type control (principal summary of the mechanism): flat FRW, rho = rho0 a^-3 - xi a^-6 (8 pi G = 3 units
        not used; G = 1): a^3(t) = xi/rho0 + 6 pi rho0 t^2 solves H^2 = (8 pi/3) rho (sympy) and the ODE reproduces it to 1e-9.
E183b  the bounce requires eps + p < 0 at the bounce (NEC), and as a single barotropic fluid eps(n) = rho0' n - xi' n^2 it has
        c_s^2 -> -inf at the enthalpy zero (E181 / H+).  Recorded: allowed only as a field-theoretic (non-fluid) effect.
Output: DATA/E182_183_einstein_cartan_dirac.json
"""
import json, os, math
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
rng = np.random.default_rng(182)


def torsion_elimination():
    S, J, kap, c1, c2 = sp.symbols("S J kappa c1 c2", real=True)
    L = c1 * S**2 / (2 * kap) + c2 * S * J
    Ssol = sp.solve(sp.diff(L, S), S)[0]
    Leff = sp.simplify(L.subs(S, Ssol))
    return dict(S=str(Ssol), L_eff=str(Leff), ok=bool(sp.simplify(Ssol + kap * c2 / c1 * J) == 0 and
                                                      sp.simplify(Leff + kap * c2**2 / (2 * c1) * J**2) == 0))


def gammas():
    I2, Z = np.eye(2), np.zeros((2, 2))
    sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
    g0 = np.block([[I2, Z], [Z, -I2]]).astype(complex)
    gs = [np.block([[Z, s], [-s, Z]]) for s in (sx, sy, sz)]
    g5 = 1j * g0 @ gs[0] @ gs[1] @ gs[2]
    return g0, gs, g5


def fierz(N=1000):
    g0, gs, g5 = gammas(); G = [g0] + gs; eta = np.diag([1, -1, -1, -1])
    worst = 0.0
    for _ in range(N):
        psi = rng.normal(size=4) + 1j * rng.normal(size=4)
        bar = psi.conj() @ g0
        sig = (bar @ psi).real; om = (bar @ (1j * g5) @ psi).real
        JV = np.array([(bar @ g @ psi) for g in G]); JA = np.array([(bar @ g5 @ g @ psi) for g in G])
        JV2 = (JV @ eta @ JV).real; JA2 = (JA @ eta @ JA).real; cross = abs(JV @ eta @ JA)
        s = sig**2 + om**2
        worst = max(worst, abs(JV2 - s) / s, abs(JA2 + s) / s, cross / s)
    return dict(samples=N, worst_relative=worst)


def symbol():
    k0, k1, k2, k3 = sp.symbols("k0 k1 k2 k3", real=True)
    I2, Z = sp.eye(2), sp.zeros(2)
    sx = sp.Matrix([[0, 1], [1, 0]]); sy = sp.Matrix([[0, -sp.I], [sp.I, 0]]); sz = sp.Matrix([[1, 0], [0, -1]])
    g0 = sp.diag(1, 1, -1, -1)
    gs = [sp.Matrix(sp.BlockMatrix([[Z, s], [-s, Z]])) for s in (sx, sy, sz)]
    P = g0 * k0 + gs[0] * k1 + gs[1] * k2 + gs[2] * k3
    det = sp.factor(P.det())
    herm = all(sp.simplify((g0 * g) - (g0 * g).H) == sp.zeros(4) for g in gs)
    return dict(det=str(det), alpha_hermitian=bool(herm),
                ok=bool(sp.simplify(det - (k0**2 - k1**2 - k2**2 - k3**2)**2) == 0 and herm))


def toy_growth(m, g, a, ks):
    s1 = np.array([[0, 1], [1, 0]], complex); s3 = np.array([[1, 0], [0, -1]], complex)
    psi0 = np.array([a, 0.0]); s0 = a * a; w = m - g * s0
    Pi = g * np.outer(s3 @ psi0, psi0 @ s3)
    rates = []
    for k in ks:
        Lk = s1 * k + s3 * (m - g * s0) - w * np.eye(2)
        Lmk = -s1 * k + s3 * (m - g * s0) - w * np.eye(2)
        A = np.block([[Lk - Pi, -Pi], [Pi, -Lmk + Pi]])
        rates.append(float(np.max(np.linalg.eigvals(A).imag)))
    return np.array(rates)


def toy_block():
    m = 1.0; ks = np.concatenate([np.geomspace(1e-4, 1, 200), np.linspace(1, 200, 2000)])
    rows = []
    for ratio in (0.2, 0.5):
        for sgn in (+1, -1):
            g = sgn * 1.0; a = math.sqrt(ratio * m / abs(g)); n = a * a
            r = toy_growth(m, g, a, ks)
            # fluid with eps = m n - (g/2) n^2 :  eps' = m - g n, eps'' = -g, c_s^2 = -g n/(m - g n)
            cs2 = -g * n / (m - g * n)
            k_small = 1e-3
            field_small = float(toy_growth(m, g, a, [k_small])[0])
            fluid_small = k_small * math.sqrt(-cs2) if cs2 < 0 else 0.0
            rows.append(dict(g=g, g_n_over_m=g * n / m, fluid_cs2=cs2, max_rate=float(r.max()),
                             k_at_max=float(ks[int(np.argmax(r))]), max_rate_k_gt_50=float(r[ks > 50].max()),
                             field_rate_k_small=field_small, fluid_rate_k_small=fluid_small,
                             fluid_rate_k_200=200 * math.sqrt(-cs2) if cs2 < 0 else 0.0))
    return rows


def fermi_bounce():
    t, r0, xi = sp.symbols("t rho0 xi", positive=True)
    x = xi / r0 + 6 * sp.pi * r0 * t**2                     # x = a^3
    a = x**sp.Rational(1, 3); H = sp.diff(a, t) / a
    res = sp.simplify(H**2 - sp.Rational(8, 3) * sp.pi * (r0 / x - xi / x**2))
    # numerical ODE check: ddot a from Raychaudhuri with p = -xi a^-6 * (1) ... use x'' = 12 pi rho0 (from x' ^2 = 24 pi (rho0 x - xi))
    R0, XI = 1.0, 0.1
    # Raychaudhuri: a'' = -(4 pi/3) a (rho + 3 p), matter p = 0, the xi term is stiff (w = 1): p = -xi a^-6
    ab = (XI / R0)**(1 / 3)
    sol = solve_ivp(lambda tt, y: [y[1], -(4 * math.pi / 3) * y[0] * (R0 * y[0]**-3 - 4 * XI * y[0]**-6)], (0, 2), [ab, 0.0],
                    rtol=1e-12, atol=1e-14, dense_output=True)
    sol.y = np.array([sol.y[0]**3])
    exact = XI / R0 + 6 * math.pi * R0 * sol.t**2
    # enthalpy of the 'fluid' eps = rho0 n - xi n^2 (n ∝ a^-3): eps + p = n eps' = rho0 n - 2 xi n^2 ; at the bounce n = rho0/xi
    n = sp.symbols("n", positive=True); eps = r0 * n - xi * n**2
    h = sp.simplify(n * sp.diff(eps, n)); hb = sp.simplify(h.subs(n, r0 / xi))
    cs2 = sp.simplify(n * sp.diff(eps, n, 2) / sp.diff(eps, n))
    return dict(friedmann_residual=str(res), ode_max_err=float(np.max(np.abs(sol.y[0] - exact) / exact)),
                enthalpy_at_bounce=str(hb), cs2=str(cs2), enthalpy_zero_at=str(sp.solve(sp.diff(eps, n), n)))


if __name__ == "__main__":
    out = dict(experiment="E182_E183", literature="ALL VO14 §5 sources UNREAD (DNS failure); Hehl–Datta 1971, Kerlick 1975 recalled")
    out["torsion"] = torsion_elimination()
    out["fierz"] = fierz()
    out["symbol"] = symbol()
    out["toy"] = toy_block()
    for r in out["toy"]:
        print(r, flush=True)
    out["fermi_bounce"] = fermi_bounce()
    fb = out["fermi_bounce"]
    neg = [r for r in out["toy"] if r["fluid_cs2"] < 0]
    out["verdict"] = dict(
        E182a=out["torsion"]["ok"], E182b=bool(out["fierz"]["worst_relative"] < 1e-12), E182c=out["symbol"]["ok"],
        E182d=bool(all(math.isfinite(r["max_rate"]) and r["max_rate_k_gt_50"] < 1e-6 for r in out["toy"])),
        E182e=bool(all(abs(r["field_rate_k_small"] / r["fluid_rate_k_small"] - 1) < 0.2 for r in neg)),
        E183a=bool(fb["friedmann_residual"] == "0" and fb["ode_max_err"] < 1e-9),
        E183b=bool(fb["enthalpy_at_bounce"].startswith("-")))
    print(json.dumps({k: v for k, v in out.items() if k not in ("toy",)}, indent=1, default=float))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E182_183_einstein_cartan_dirac.json"), "w"), indent=1, default=float)
