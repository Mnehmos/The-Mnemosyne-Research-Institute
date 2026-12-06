"""
CLAUDE-DNUM E60 — Directive 18 item 2: NON-RADIAL stability of single and nested self-gravitating thin shells.

NEWTONIAN membrane model (G = 1), the regime where the mechanism can be computed exactly here; relativistic perfect-fluid
shells are the subject of Pitre, Schneider & Poisson 2026 (arXiv:2604.05980; not read — relayed by the synthesis).
N concentric shells i (radius R_i, mass m_i, surface density sigma_i, isotropic 2-D surface pressure P_i, polytropic
response c_i^2 = dP/dsigma = kappa P/sigma), optional central mass M_c. Equilibrium: 2P_i/R_i = sigma_i g0_i,
g0_i = (M_c + sum_{j<i} m_j + m_i/2)/R_i^2. Perturbation of degree l (L = l(l+1)): xi = a Y n + b grad_s Y.
   continuity       Δσ/σ = -(2a - L b)/R
   normal  (outward) ä = s[(κ-1)(2/R)Δσ/σ + (L-2)a/R²] + (2M_<i + m_i)a/R³ + f_r  − κ_b (L−2)² a/(σR⁴)
   tangential        b̈ = −(c²/R)Δσ/σ − g0 a/R − φ_R/R − μ (L−2) b/(σR²)
with s = P/σ, f_r and φ_R the perturbed field of ALL shells (displaced uniform layers + tangential mass flow; self-terms
averaged across the layer), μ a 2-D shear modulus and κ_b a bending rigidity (elastic shells).
Validation: l = 0 single shell is stable iff κ > 3/2 (virial); l = 1 rigid translation (a = b, M_c = 0) is an exact zero
mode for one and for several shells.
Results: growth rates of fluid shells for l = 2..30; minimal μ or κ_b that stabilises; nested shells coupled for l >= 1
(no Birkhoff decoupling).
Output: DATA/E60_nonradial_shell_stability.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E60", python=platform.python_version())

def system(R, m, l, kappa=2.0, Mc=0.0, mu=None, kb=None):
    N = len(R); L = l * (l + 1); R = np.asarray(R, float); m = np.asarray(m, float)
    mu = np.zeros(N) if mu is None else np.asarray(mu, float); kb = np.zeros(N) if kb is None else np.asarray(kb, float)
    sig = m / (4 * np.pi * R**2); Min = np.array([Mc + m[:i].sum() for i in range(N)])
    g0 = (Min + m / 2) / R**2; s = g0 * R / 2; c2 = kappa * s
    # potential coefficients of shell j per unit a_j and b_j:  inside A_in r^l, outside A_out r^-(l+1)
    mu0 = m / (4 * np.pi)
    def coef(j):
        pre = -4 * np.pi / (2 * l + 1)
        Ain_a = pre * (-(l + 1) * mu0[j] * R[j] ** (-(l + 2)))
        Ain_b = pre * (mu0[j] * L / R[j] * R[j] ** (-(l + 1)))
        Aout_a = pre * (l * mu0[j] * R[j] ** (l - 1))
        Aout_b = pre * (mu0[j] * L / R[j] * R[j] ** l)
        return Ain_a, Ain_b, Aout_a, Aout_b
    M = np.zeros((2 * N, 2 * N))            # x = [a_0, b_0, a_1, b_1, ...]
    for i in range(N):
        ia, ib = 2 * i, 2 * i + 1
        # stress + background gravity
        dsa, dsb = -2 / R[i], L / R[i]      # Δσ/σ = dsa*a + dsb*b
        M[ia, ia] += s[i] * ((kappa - 1) * (2 / R[i]) * dsa + (L - 2) / R[i]**2)
        M[ia, ib] += s[i] * (kappa - 1) * (2 / R[i]) * dsb
        M[ia, ia] += (2 * Min[i] + m[i]) / R[i]**3 - kb[i] * (L - 2)**2 / (sig[i] * R[i]**4)
        M[ib, ia] += -c2[i] / R[i] * dsa - g0[i] / R[i]
        M[ib, ib] += -c2[i] / R[i] * dsb - mu[i] * (L - 2) / (sig[i] * R[i]**2)
        for j in range(N):
            Ain_a, Ain_b, Aout_a, Aout_b = coef(j)
            for col, (Ai, Ao) in [(2 * j, (Ain_a, Aout_a)), (2 * j + 1, (Ain_b, Aout_b))]:
                if R[i] < R[j]: fr = -l * Ai * R[i] ** (l - 1); ph = Ai * R[i] ** l
                elif R[i] > R[j]: fr = (l + 1) * Ao * R[i] ** (-l - 2); ph = Ao * R[i] ** (-l - 1)
                else: fr = 0.5 * (-l * Ai * R[i] ** (l - 1) + (l + 1) * Ao * R[i] ** (-l - 2)); ph = 0.5 * (Ai * R[i] ** l + Ao * R[i] ** (-l - 1))
                M[ia, col] += fr; M[ib, col] += -ph / R[i]
    return M, dict(s=s, sig=sig, g0=g0)

def growth(M):
    ev = np.linalg.eigvals(M)
    return float(np.max(ev.real)), ev

V = {}
# l = 0 virial: acceleration coefficient (Gm/R^3)(3/2 - kappa)
for kappa in [1.2, 1.5, 2.0]:
    Mm, _ = system([1.0], [1.0], 0, kappa)
    V[f"l0_kappa={kappa}"] = dict(coef=Mm[0, 0], expected=1.5 - kappa)
# l = 1 translation zero mode
for R, m in [([1.0], [1.0]), ([1.0, 2.5], [1.0, 3.0]), ([0.7, 1.3, 4.0], [0.2, 1.0, 5.0])]:
    Mm, _ = system(R, m, 1, 2.0)
    x = np.zeros(2 * len(R)); x[0::2] = 1; x[1::2] = 1
    V[f"l1_translation_N={len(R)}"] = float(np.max(np.abs(Mm @ x)))
out["validation"] = V
print(V)

# single fluid shell, central mass ratio Mc/m
A = {}
for Mc in [0.0, 1.0, 10.0]:
    for kappa in [1.6, 2.0, 3.0]:
        rates = {}
        for l in range(2, 31):
            gmax, _ = growth(system([1.0], [1.0], l, kappa, Mc)[0]); rates[l] = gmax
        unstable = [l for l, g in rates.items() if g > 1e-12]
        A[f"Mc/m={Mc}|kappa={kappa}"] = dict(unstable_l=unstable, max_growth2=max(rates.values()),
                                             growth2_l2=rates[2], growth2_l30=rates[30])
        print("fluid", Mc, kappa, "unstable l:", unstable[:5], "...", len(unstable), "max growth^2", round(max(rates.values()), 3))
out["A_fluid_single"] = A

# stabilisation: minimal shear modulus mu (units sigma*s) or bending kb (units sigma*s*R^2) for all l = 2..60
def min_param(kind, Mc, kappa):
    def stable(v):
        for l in range(2, 61):
            _, info = system([1.0], [1.0], l, kappa, Mc)
            sig, s = info["sig"][0], info["s"][0]
            kw = dict(mu=[v * sig * s]) if kind == "mu" else dict(kb=[v * sig * s])
            if growth(system([1.0], [1.0], l, kappa, Mc, **kw)[0])[0] > 1e-12: return False
        return True
    lo, hi = 0.0, 1e4
    if not stable(hi): return None
    for _ in range(60):
        mid = 0.5 * (lo + hi); (hi, lo) = (mid, lo) if stable(mid) else (hi, mid)
    return hi
B = {}
for Mc in [0.0, 1.0, 10.0]:
    for kind in ["mu", "kb"]:
        B[f"{kind}|Mc/m={Mc}|kappa=2"] = min_param(kind, Mc, 2.0)
        print("min", kind, Mc, B[f"{kind}|Mc/m={Mc}|kappa=2"])
# solids: in-plane stiffness kappa = c^2/s = 1/epsilon (epsilon = membrane strain); scan kappa and fit kb_min ∝ kappa^-1
for kappa in [10.0, 100.0, 1e3, 1e4]:
    B[f"kb|Mc/m=0|kappa={kappa:g}"] = min_param("kb", 0.0, kappa)
    print("kb kappa", kappa, B[f"kb|Mc/m=0|kappa={kappa:g}"], B[f"kb|Mc/m=0|kappa={kappa:g}"] * kappa)
# classical thin-shell buckling (Zoelly 1915, recalled): stable iff h/R > sqrt(3(1-nu^2)) * epsilon.
# Map: kb = E h^3/(12(1-nu^2)), P = eps E h/(1-nu) (biaxial), kappa ≈ 1/eps: kb/(P R^2) = (h/R)^2 (1-nu)/(12 (1-nu^2) eps)
A_fit = B["kb|Mc/m=0|kappa=10000"] * 1e4
nu = 0.3
hR_over_eps = np.sqrt(A_fit * 12 * (1 - nu**2) / (1 - nu))
out["B_zoelly_check"] = dict(A=A_fit, h_over_R_per_strain_model=hR_over_eps, zoelly_sqrt3=np.sqrt(3 * (1 - nu**2)),
                             note="model has no self-gravity-free limit identical to Zoelly; agreement within O(1) validates the mechanism")
print("Zoelly-like", hR_over_eps, np.sqrt(3 * (1 - nu**2)))
# full elastic shell of thickness h (E, nu = 0.3): in-plane modulus E h/(1-nu) -> kappa = 1/eps (P = eps E h/(1-nu)),
# shear mu = E h/(2(1+nu)), bending kb = E h^3/(12(1-nu^2)). Minimal h/R for stability of all l <= lmax, versus eps.
def solid_stable(hR, eps, Mc=0.0, lmax=200):
    _, info = system([1.0], [1.0], 2, 2.0, Mc); P = info["sig"][0] * info["s"][0]
    Eh = P * (1 - nu) / eps; mu_ = Eh / (2 * (1 + nu)); kb_ = Eh * hR**2 / (12 * (1 - nu**2))
    for l in list(range(2, 40)) + list(range(40, lmax, 7)):
        if growth(system([1.0], [1.0], l, 1 / eps, Mc, mu=[mu_], kb=[kb_])[0])[0] > 1e-12: return False
    return True
Z = {}
for eps in [1e-1, 1e-2, 1e-3]:
    lo, hi = 1e-6, 1.0
    for _ in range(40):
        mid = np.sqrt(lo * hi); (hi, lo) = (mid, lo) if solid_stable(mid, eps) else (hi, mid)
    Z[f"eps={eps:g}"] = dict(h_over_R_min=hi, ratio_to_eps=hi / eps)
    print("solid", eps, hi, hi / eps)
out["B_solid_shell"] = Z
out["B_solid_note"] = "Zoelly (recalled): h/R > sqrt(3(1-nu^2)) eps = 1.65 eps for a shell under uniform external pressure"
out["B_min_rigidity"] = B
out["B_units"] = "mu in units of sigma*s = P (the surface pressure); kb in units of P R^2"

# nested pair: coupling for l >= 1
C = {}
R, m = [1.0, 2.0], [1.0, 2.0]
for l in [1, 2, 3]:
    Mm, _ = system(R, m, l, 2.0)
    C[f"l={l}"] = dict(max_offdiag=float(np.max(np.abs(Mm[0:2, 2:4]))), growth2=growth(Mm)[0])
out["C_nested_coupling"] = C
out["C_note"] = "Off-diagonal blocks vanish only for l = 0 (Birkhoff/shell theorem); for l >= 1 shells exert tidal forces on each other."
json.dump(out, open(os.path.join(ROOT, "DATA", "E60_nonradial_shell_stability.json"), "w"), indent=1, default=float)
print(C)
