"""
CLAUDE-DNUM E46 — Directive 16 item 3: gravitational cavities beyond the static thin shell (G = c = 1, exterior mass M = 1).

A  Dynamic thin shell, flat interior / Schwarzschild exterior (Israel junction, Lanczos equations).
   Equation of motion: Rdot^2 + V(R) = 0,  V(R) = 1 - (M/m_s + m_s/(2R))^2,  m_s = 4 pi sigma R^2  (derived from
   sqrt(1+Rdot^2) - sqrt(1-2M/R+Rdot^2) = m_s/R). Energy equation d sigma/dR = -2 (sigma + p)/R.
   Linearised EOS p = p0 + eta (sigma - sigma0) (eta = dp/dsigma, "sound speed squared" if the matter is a fluid).
   Closed form: sigma(R) = -B + (sigma0 + B)(R0/R)^(2(1+eta)), B = (p0 - eta sigma0)/(1 + eta).
   Stable iff V''(R0) > 0. Output: eta_crit(R0) and the largest D = 1/sqrt(1 - 2/R0) that is stable with eta <= 1.
   Prior art: Brady, Louko & Poisson 1991 (shell around a hole); Idrissov 2026 (arXiv:2610.17629, abstract only — reports
   an exact causal stability radius for exactly this configuration; we have not read the text, so our number is an
   independent computation to be compared once the paper is obtained).
B  Collisionless (Einstein-cluster) shell: N particles of rest mass m with specific angular momentum l in random tangential
   directions; m_s(R) = N m sqrt(1 + l^2/R^2) (EOS fixed by kinematics, no free eta). Static solution and V''.
C  Layered cavities: K concentric static shells, Schwarzschild masses m_1 < ... < m_K = 1 between them, flat core.
   Each shell obeys the junction (s = sqrt(1 - 2m/R)):  sigma = (s_in - s_out)/(4 pi R),
   8 pi R p = (m_out/R)/s_out + s_out - (m_in/R)/s_in - s_in.  Core clock ratio
   D_core = 1 / [ s_1(R_1) * prod_{i>=2} s_i(R_i)/s_{i-1}(R_i) ]  (continuity of proper time across each shell).
   Maximise D_core under DEC (|p| <= sigma) on every shell. Literature anchor: anisotropic DEC bound 2m/r <= 0.963
   (Karageorgis & Stalker 2008, abstract-level; assignment of the 0.963 case to DEC not confirmed from full text).
D  Construction energy, slow rotation, communication, heat rejection, failure (collapse time when unstable).
Output: DATA/E46_cavity_stability.json
"""
import json, os, platform
import numpy as np
from scipy.optimize import brentq, minimize, fsolve
from scipy.integrate import quad

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E46", python=platform.python_version())
M = 1.0

def static_sp(R):
    s = np.sqrt(1 - 2 * M / R)
    sig = (1 - s) / (4 * np.pi * R)
    p = ((M / R) / s + s - 1) / (8 * np.pi * R)
    return sig, p, s

def V_eos(R, R0, eta):
    sig0, p0, _ = static_sp(R0)
    B = (p0 - eta * sig0) / (1 + eta)
    sig = -B + (sig0 + B) * (R0 / R) ** (2 * (1 + eta))
    ms = 4 * np.pi * sig * R * R
    return 1 - (M / ms + ms / (2 * R)) ** 2

def derivs(f, R0, h):
    v0, vp, vm = f(R0), f(R0 + h), f(R0 - h)
    v2p, v2m = f(R0 + 2 * h), f(R0 - 2 * h)
    d1 = (-v2p + 8 * vp - 8 * vm + v2m) / (12 * h)
    d2 = (-v2p + 16 * vp - 30 * v0 + 16 * vm - v2m) / (12 * h * h)
    return v0, d1, d2

# ---------------- A
A = dict(checks=[], scan=[])
for R0 in [2.2, 3.0, 6.0]:
    v0, d1, d2 = derivs(lambda R: V_eos(R, R0, 0.3), R0, 1e-3 * R0)
    A["checks"].append(dict(R0=R0, V=v0, Vp=d1))
def Vpp(R0, eta): return derivs(lambda R: V_eos(R, R0, eta), R0, 1e-3 * R0)[2]
def eta_crit(R0):
    etas = np.concatenate([np.linspace(-0.99, 2, 300), np.geomspace(2.01, 100, 200)])   # FD unreliable for eta >~ 300 (R^-2(1+eta) too steep)
    vals = np.array([Vpp(R0, e) for e in etas])
    sgn = np.sign(vals)
    idx = np.nonzero(np.diff(sgn) != 0)[0]
    roots = [brentq(lambda e: Vpp(R0, e), etas[i], etas[i + 1]) for i in idx]
    stable_hi = vals[-1] > 0
    return roots, bool(stable_hi), bool(vals[0] > 0)
for R0 in [2.0833, 2.2, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0, 12.0, 20.0]:
    roots, hi, lo = eta_crit(R0)
    sig0, p0, s = static_sp(R0)
    A["scan"].append(dict(R0=R0, D=1 / s, p_over_sigma=p0 / sig0, eta_roots=roots, stable_at_large_eta=hi,
                          stable_at_eta_minus_0p99=lo))
# largest causal-stable D: find R0 where eta_crit = 1
def ec1(R0):
    r, hi, lo = eta_crit(R0)
    return (r[0] if r else np.nan) - 1.0
Rs = np.geomspace(2.05, 30, 120)
ecs = []
for R0 in Rs:
    r, hi, lo = eta_crit(R0); ecs.append(r[0] if r else np.nan)
ecs = np.array(ecs)
A["eta_crit_curve"] = dict(R0=list(Rs), eta_crit=list(ecs))
# stability requires eta > eta_crit (checked by stable_at_large_eta); find R0 where eta_crit crosses 1
ok = np.isfinite(ecs)
i = np.nonzero(ok[:-1] & ok[1:] & (np.sign(ecs[:-1] - 1) != np.sign(ecs[1:] - 1)))[0]
if i.size:
    Rc = brentq(ec1, Rs[i[0]], Rs[i[0] + 1])
    A["causal_stability_radius_R_over_M"] = Rc
    A["D_max_stable_causal"] = 1 / np.sqrt(1 - 2 / Rc)
    A["p_over_sigma_there"] = static_sp(Rc)[1] / static_sp(Rc)[0]
# also eta_crit for DEC-saturating eta values 1/3 (radiation-like) etc.
for etaT in [1 / 3, 0.5]:
    j = np.nonzero(ok[:-1] & ok[1:] & (np.sign(ecs[:-1] - etaT) != np.sign(ecs[1:] - etaT)))[0]
    if j.size:
        Rt = brentq(lambda R: eta_crit(R)[0][0] - etaT, Rs[j[0]], Rs[j[0] + 1])
        A[f"stability_radius_eta={etaT:.3f}"] = dict(R=Rt, D=1 / np.sqrt(1 - 2 / Rt))
# step-size convergence of eta_crit at the causal radius
if "causal_stability_radius_R_over_M" in A:
    Rc = A["causal_stability_radius_R_over_M"]
    A["fd_convergence"] = {f"h={h:g}": brentq(lambda e: derivs(lambda R: V_eos(R, Rc, e), Rc, h * Rc)[2], 0.5, 2.0)
                           for h in [1e-2, 1e-3, 1e-4]}
out["A_thin_shell_dynamics"] = A

# ---------------- B Einstein cluster shell
def Vc(R, Nm, l): ms = Nm * np.sqrt(1 + l * l / (R * R)); return 1 - (M / ms + ms / (2 * R)) ** 2
Bc = []
for R0 in [2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0, 12.0, 20.0]:
    sig0, p0, s = static_sp(R0)
    v2 = 2 * p0 / sig0
    if v2 >= 1:
        Bc.append(dict(R0=R0, D=1 / s, feasible=False, v2=v2)); continue
    l = R0 * np.sqrt(v2 / (1 - v2)); Nm = 4 * np.pi * sig0 * R0**2 / np.sqrt(1 + l * l / R0**2)
    v0, d1, d2 = derivs(lambda R: Vc(R, Nm, l), R0, 1e-3 * R0)
    Bc.append(dict(R0=R0, D=1 / s, feasible=True, v2=v2, V=v0, Vp=d1, Vpp=d2, stable=bool(d2 > 0)))
# boundary
def vpp_c(R0):
    sig0, p0, s = static_sp(R0); v2 = 2 * p0 / sig0
    l = R0 * np.sqrt(v2 / (1 - v2)); Nm = 4 * np.pi * sig0 * R0**2 / np.sqrt(1 + l * l / R0**2)
    return derivs(lambda R: Vc(R, Nm, l), R0, 1e-4 * R0)[2]
Rgrid = np.linspace(2.27, 30, 400); vg = np.array([vpp_c(r) for r in Rgrid])
k = np.nonzero(np.diff(np.sign(vg)) != 0)[0]
Bout = dict(rows=Bc, feasible_min_R=2 / (1 - 1 / 9.0))
if k.size:
    Rcl = brentq(vpp_c, Rgrid[k[0]], Rgrid[k[0] + 1])
    Bout["stability_radius"] = Rcl; Bout["D_max_stable"] = 1 / np.sqrt(1 - 2 / Rcl)
out["B_einstein_cluster_shell"] = Bout

# ---------------- C layered static shells
def layered(x, K):
    # x: log-gaps of radii and logits of mass fractions; outermost mass = 1
    q = 1 / (1 + np.exp(-x[K:]))                 # K-1 fractions
    m = np.concatenate([[0.0], np.cumprod(q[::-1])[::-1], [1.0]])  # m_0=0, m_1..m_{K-1}, m_K=1
    m = np.concatenate([[0.0], np.sort(m[1:-1]), [1.0]])
    R = np.empty(K); Rcur = None
    for i in range(K):                            # R_i > 2 m_i (outside own horizon), increasing
        base = 2 * m[i + 1] if i == 0 else max(2 * m[i + 1], R[i - 1])
        R[i] = base * (1 + np.exp(x[i]))
    return m, R
def evaluate(m, R):
    K = len(R); s_in = []; s_out = []; ok = True; cons = []
    logD = 0.0
    for i in range(K):
        mi, mo = m[i], m[i + 1]
        si = np.sqrt(1 - 2 * mi / R[i]); so = np.sqrt(1 - 2 * mo / R[i])
        sig = (si - so) / (4 * np.pi * R[i])
        p = ((mo / R[i]) / so + so - (mi / R[i]) / si - si) / (8 * np.pi * R[i])
        cons += [sig - abs(p), sig]
        logD += -np.log(so / si)
    return logD, np.array(cons)
Cres = {}
rng = np.random.default_rng(3)
for K in [1, 2, 3, 5, 8]:
    best = None
    for trial in range(25 if K > 1 else 5):
        x0 = rng.normal(0, 1.5, 2 * K - 1)
        f = lambda x: -evaluate(*layered(x, K))[0]
        cons = {"type": "ineq", "fun": lambda x: evaluate(*layered(x, K))[1]}
        r = minimize(f, x0, constraints=[cons], method="SLSQP", options=dict(maxiter=2000, ftol=1e-12))
        if r.success or True:
            lD, cc = evaluate(*layered(r.x, K))
            if cc.min() > -1e-7 and (best is None or lD > best[0]):
                best = (lD, r.x)
    m, R = layered(best[1], K)
    Cres[f"K={K}"] = dict(D_core=float(np.exp(best[0])), radii=list(R), masses=list(m[1:]),
                          outer_compactness_2M_over_R=2 / R[-1])
# C2: two shells with a bounded mass hierarchy q = m1/m2 (core cavity inside shell 1)
C2 = {}
for q in [0.5, 0.2, 0.1, 1e-2, 1e-3, 1e-4]:
    best = 0.0; arg = None
    for R1 in np.geomspace(2 * q * 1.0001, 2.5, 200):
        for R2 in np.geomspace(max(R1, 2.0001), 40, 200):
            if R2 <= R1: continue
            lD, cc = evaluate(np.array([0, q, 1.0]), np.array([R1, R2]))
            if np.all(np.isfinite(cc)) and cc.min() >= 0 and lD > best: best, arg = lD, (R1, R2)
    C2[f"q={q:g}"] = dict(D_core=float(np.exp(best)), R1=arg[0], R2=arg[1], R2_over_R1=arg[1] / arg[0])
out["C2_two_shell_hierarchy"] = C2
out["C_layered"] = Cres
out["C_note"] = ("Static layered shells only; stability of the layered configuration not analysed. Lapse jump per shell "
                 "is bounded by the single-shell DEC limit applied to the local mass ratio.")

# ---------------- D construction, rotation, communication, heat, failure
Dd = {}
for D in [1.5, 2.0, 3.0, 5.0]:
    s = 1 / D
    Dd[f"D={D}"] = dict(binding_fraction_of_shell_energy=(1 - s) / 2,
                        shell_proper_mass_over_M=2 / (1 + s),  # m_s = R(1-s), M = R(1-s^2)/2
                        bandwidth_out_factor=1 / D, heat_out_factor=1 / D**2)
Dd["rotation"] = ("Slow rotation enters g_tphi at first order (Brill-Cohen-type interior rigid frame dragging); g_tt and "
                  "hence D are unchanged at O(Omega). O(Omega^2) corrections (Hartle formalism) not computed.")
# heat: shell of radius 1 m, interior local dissipation P_loc radiated by the shell at local temperature
for P in [1e3, 1e6]:
    Dd[f"shell_temperature_R=1m_P_loc={P:g}W_K"] = (P / (4 * np.pi * 1.0**2 * 5.670374e-8))**0.25
# failure: collapse time from R0 when slightly unstable (eta below critical), from R0 (1-1e-3) to 2M, proper time
def collapse_time(R0, eta):
    f = lambda R: 1 / np.sqrt(max(-V_eos(R, R0, eta), 1e-30))
    return quad(f, 2.0 + 1e-6, R0 * (1 - 1e-3), limit=400)[0]
for R0 in [2.5, 4.0]:
    Dd[f"collapse_proper_time_R0={R0}_eta=0"] = dict(tau_over_M=collapse_time(R0, 0.0),
                                                     tau_for_1m_cavity_s=collapse_time(R0, 0.0) * (1.0 / R0) / 2.99792458e8)
out["D_auxiliary"] = Dd
json.dump(out, open(os.path.join(ROOT, "DATA", "E46_cavity_stability.json"), "w"), indent=1, default=float)
print("checks", A["checks"])
for r in A["scan"]: print(round(r["R0"], 3), round(r["D"], 3), round(r["p_over_sigma"], 3), [round(x, 4) for x in r["eta_roots"]], r["stable_at_large_eta"], r["stable_at_eta_minus_0p99"])
print({k: v for k, v in A.items() if k.startswith(("causal", "D_max", "p_over", "stability"))})
print("cluster", {k: v for k, v in Bout.items() if k != "rows"}); [print(r) for r in Bc]
print(Cres); print(C2); print(A.get('fd_convergence')); print(Dd)
