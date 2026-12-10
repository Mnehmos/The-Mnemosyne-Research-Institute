"""
CLAUDE-DNUM E52 — Directive 17 item 1: collective radial stability of layered (nested) thin-shell cavities.

Derivation (G = c = 1). Concentric thin shells i = 1..K at radii R_1 < ... < R_K; flat core; region between shell i and
i+1 is vacuum, so by Birkhoff it is Schwarzschild with a CONSTANT mass parameter m_i (m_0 = 0, m_K = M). The Israel
junction for shell i is  sqrt(f_{i-1} + Rdot^2) - sqrt(f_i + Rdot^2) = m_s/R,  f_j = 1 - 2 m_j / R,  m_s = 4 pi sigma R^2,
giving  Rdot^2 + V_i(R) = 0,  V_i = f_{i-1} - (dm/m_s + m_s/(2R))^2,  dm = m_i - m_{i-1}  (constant),
and d sigma/dR = -2(sigma + p)/R (no flux through vacuum). Each V_i involves only (m_{i-1}, m_i) and the shell's own EOS,
so in spherical symmetry the shells are dynamically DECOUPLED until they cross: collective radial stability is exactly
the conjunction of single-shell stabilities — but with a Schwarzschild (not flat) interior, so the single-shell CP11 limit
does not carry over automatically. That is what is computed here.

A  Per-shell maps for interior/exterior mass ratio q = m_in/m_out: maximum lapse jump j = s_in/s_out (s = sqrt(f) at R)
   subject to (i) DEC |p| <= sigma (static), (ii) linear radial stability with causal response eta = dp/dsigma <= 1,
   (iii) collisionless support (m_s = N mu sqrt(1 + l^2/R^2)) with radial stability.
B  Constructive layered example: identical self-similar shells (same q, same R/m_out = x) give D_core = j^K with outer
   2M/R_K = 2/x fixed — arbitrarily large central redshift with bounded outer compactness, causal matter and (radial,
   linear) collective stability. Cross-check by evaluating every shell of an explicit K = 6 stack.
C  Lifecycle: total mass for a core cavity of proper radius 1 m reaching D = 10, 100, 1000 (optimised over q); binding
   energy released on assembly; heat transport; failure propagation (inner collapse leaves outer shells unaffected
   by Birkhoff; outer collapse sweeps inward); slow rotation (O(Omega) leaves g_tt unchanged).
Not analysed: non-radial perturbations (buckling/convective modes), finite thickness, nonlinear basins beyond V.
Output: DATA/E52_layered_cavity_stability.json
"""
import json, os, platform
import numpy as np
from scipy.optimize import brentq, minimize_scalar

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, MJ, Msun = 6.67430e-11, 2.99792458e8, 1.89813e27, 1.98892e30
out = dict(experiment="E52", python=platform.python_version())

def static(R, mi, mo):
    si, so = np.sqrt(1 - 2 * mi / R), np.sqrt(1 - 2 * mo / R)
    sig = (si - so) / (4 * np.pi * R)
    p = ((mo / R) / so + so - (mi / R) / si - si) / (8 * np.pi * R)
    return sig, p, si, so
def V(R, R0, mi, mo, eta):
    sig0, p0, _, _ = static(R0, mi, mo)
    B = (p0 - eta * sig0) / (1 + eta)
    sig = -B + (sig0 + B) * (R0 / R) ** (2 * (1 + eta))
    ms = 4 * np.pi * sig * R * R
    return 1 - 2 * mi / R - ((mo - mi) / ms + ms / (2 * R)) ** 2
def d012(f, x, h):
    a = [f(x + k * h) for k in (-2, -1, 0, 1, 2)]
    return a[2], (a[0] - 8 * a[1] + 8 * a[3] - a[4]) / (12 * h), (-a[0] + 16 * a[1] - 30 * a[2] + 16 * a[3] - a[4]) / (12 * h * h)
def vpp(R0, mi, mo, eta): return d012(lambda R: V(R, R0, mi, mo, eta), R0, 1e-4 * R0)[2]

# flat-interior regression (q = 0 must reproduce CP11: eta_crit = 1 at R = 2.3704)
out["check_q0_eta1_at_2.3704"] = vpp(2.3703931468699553, 0.0, 1.0, 1.0)
out["check_static_V_Vp"] = [d012(lambda R: V(R, R0, q, 1.0, 0.4), R0, 1e-4 * R0)[:2] for R0, q in [(2.5, 0.3), (4.0, 0.7)]]

def eta_crit(R0, mi, mo):
    if vpp(R0, mi, mo, 1.0) <= 0: return np.inf          # not stable even at eta = 1
    if vpp(R0, mi, mo, -0.9) > 0: return -0.9
    return brentq(lambda e: vpp(R0, mi, mo, e), -0.9, 1.0)
def Vcl(R, Nmu, l, mi, mo):
    ms = Nmu * np.sqrt(1 + l * l / (R * R)); return 1 - 2 * mi / R - ((mo - mi) / ms + ms / (2 * R)) ** 2
def cl_stable(R0, mi, mo):
    sig0, p0, _, _ = static(R0, mi, mo)
    if sig0 <= 0 or p0 <= 0: return False
    v2 = 2 * p0 / sig0
    if v2 >= 1: return False
    l = R0 * np.sqrt(v2 / (1 - v2)); Nmu = 4 * np.pi * sig0 * R0**2 / np.sqrt(1 + l * l / R0**2)
    return d012(lambda R: Vcl(R, Nmu, l, mi, mo), R0, 1e-4 * R0)[2] > 0

A = {}
for q in [0.0, 0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 0.98]:
    xs = np.geomspace(2.0005, 60, 3000)           # x = R/m_out
    best = dict(DEC=(1, None), causal_stable=(1, None), collisionless_stable=(1, None))
    for x in xs:
        if q > 0 and x <= 2 * q: continue
        sig, p, si, so = static(x, q, 1.0)
        if sig <= 0: continue
        j = si / so
        if abs(p) <= sig and j > best["DEC"][0]: best["DEC"] = (j, x)
        if abs(p) <= sig and j > best["causal_stable"][0] and eta_crit(x, q, 1.0) < 1.0: best["causal_stable"] = (j, x)
        if j > best["collisionless_stable"][0] and cl_stable(x, q, 1.0): best["collisionless_stable"] = (j, x)
    A[f"q={q:g}"] = {k: dict(j=float(v[0]), R_over_mout=(float(v[1]) if v[1] else None)) for k, v in best.items()}
    print(q, {k: (round(v[0], 4), round(v[1], 4) if v[1] else None) for k, v in best.items()}, flush=True)
out["A_per_shell"] = A

# ---------------- B explicit stack (self-similar, q = 0.1, causal-stable design point)
q = 0.1; d = A["q=0.1"]["causal_stable"]; x = d["R_over_mout"] * 1.002   # just inside the stable side
K = 6; m = [q ** (K - i) for i in range(K + 1)]    # m_0 tiny (core ~flat), m_K = 1
m[0] = 0.0
R = [x * m[i + 1] for i in range(K)]
shells = []; logD = 0.0
for i in range(K):
    sig, p, si, so = static(R[i], m[i], m[i + 1])
    ec = eta_crit(R[i], m[i], m[i + 1])
    shells.append(dict(i=i + 1, R=R[i], m_in=m[i], m_out=m[i + 1], p_over_sigma=p / sig, eta_crit=ec,
                       stable_at_eta_1=bool(ec < 1), lapse_jump=si / so))
    logD += np.log(si / so)
out["B_stack"] = dict(q=q, x=x, K=K, shells=shells, D_core=float(np.exp(logD)), outer_2M_over_R=2 / R[-1],
                      radii_increasing=bool(all(R[i] < R[i + 1] for i in range(K - 1))))

# ---------------- C lifecycle
Cc = {}
def total_mass_kg(Dt, qq, key="causal_stable", Rcore=1.0):
    j = A[f"q={qq:g}"][key]["j"]; xx = A[f"q={qq:g}"][key]["R_over_mout"]
    if j <= 1 or xx is None: return np.inf, None
    Kn = int(np.ceil(np.log(Dt) / np.log(j)))
    m1 = Rcore / xx                                   # innermost shell's outer mass in metres (G = c = 1)
    return m1 * qq ** (-(Kn - 1)) * c**2 / G if qq > 0 else (np.inf if Kn > 1 else m1 * c**2 / G), Kn
for key in ["DEC", "causal_stable", "collisionless_stable"]:
    for Dt in [10, 100, 1000]:
        rows = {}
        for qq in [0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 0.98]:
            Mkg, Kn = total_mass_kg(Dt, qq, key)
            rows[f"q={qq}"] = dict(K=Kn, M_total_kg=Mkg, M_total_Msun=Mkg / Msun)
        bestq = min(rows, key=lambda k: rows[k]["M_total_kg"])
        Cc[f"{key}|D={Dt}"] = dict(best=bestq, **rows[bestq], all=rows)
out["C_mass_for_1m_core"] = Cc
out["C_notes"] = dict(
    binding="Each shell releases (m_s - dm) on assembly; per CP11 single-shell values 25-40 % of its proper mass-energy.",
    heat="Core dissipation P reaches infinity as P/D_core^2; every shell must transmit or re-radiate it (each shell sees "
         "the flux from inside blueshifted relative to infinity by its own lapse).",
    failure="Inner-shell collapse: by Birkhoff, outer shells and exterior are unaffected (core lost, no outward signal in "
            "spherical symmetry). Outer-shell collapse crosses inner shells; junctions then change and a horizon forms "
            "once the enclosed mass is within its radius: failure propagates inward, not outward.",
    rotation="Slow rotation: O(Omega) frame dragging only; g_tt and D unchanged at first order; O(Omega^2) not computed.",
    not_analysed="Non-radial perturbations, finite thickness, nonlinear basins, assembly dynamics.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E52_layered_cavity_stability.json"), "w"), indent=1, default=float)
print("check q0", out["check_q0_eta1_at_2.3704"], out["check_static_V_Vp"])
print("stack", out["B_stack"]["D_core"], out["B_stack"]["outer_2M_over_R"], [ (s["stable_at_eta_1"], round(s["lapse_jump"],3), round(s["p_over_sigma"],3)) for s in shells])
for k, v in Cc.items(): print(k, v["best"], v["K"], f'{v["M_total_Msun"]:.3g} Msun')
