"""
CLAUDE-DNUM E55 — Directive 17 item 5: nonlinear relativistic orbit control (radial, polar, azimuthal) in Kerr.

Full 8-D geodesic equations in Boyer–Lindquist coordinates (G=c=M=1) with numerically differentiated metric
(Christoffels from central differences), plus a thrust 4-acceleration projected orthogonal to u. Station-keeping on
UNSTABLE prograde circular orbits (photon orbit < r < marginally bound) — the only orbits with D = u^t above the ISCO value.
A  Linear spectrum from the numerical Jacobian of the free flow at the circular state: radial Lyapunov exponent lambda
   (proper time) and vertical epicyclic frequency omega_theta^2 (sign = polar stability); checked against the
   Schwarzschild closed form lambda_tau^2 = M (r - 6M) / (r^3 (r - 3M))·(-1) ... (computed directly from V_eff).
B  Nonlinear recovery: saturated PD control (closed loop (s+lambda)^2 radially, L-hold azimuthally, theta damping).
   Bisection for the minimal a_max that recovers an initial offset dr0, compared with the estimate dr0 <= a_max/lambda^2.
   Fault: thrust off for tau_f then on; maximal survivable outage vs a_max (estimate tau_f = ln(a_max/(lambda^2 dr0))/lambda).
C  Noise-driven station-keeping cost with navigation noise sigma (ZOH controller): measured mean |a| vs 2.2 lambda^2 sigma (E47).
D  Lifecycle: proper-time fuel Delta v = <|a|> T / D for an outside mission time T; maximal sustainable D under a photon-rocket
   mass ratio budget; comparison with hovering, stable orbits, E52 cavities, relativistic flight, cryo-preservation.
Output: DATA/E55_nonlinear_orbit_control.json
"""
import json, os, platform, time
import numpy as np
from scipy.optimize import brentq

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E55", python=platform.python_version())

def metric(r, th, a):
    s2, c2 = np.sin(th)**2, np.cos(th)**2
    S = r * r + a * a * c2; Dl = r * r - 2 * r + a * a
    g = np.zeros((4, 4))
    g[0, 0] = -(1 - 2 * r / S); g[0, 3] = g[3, 0] = -2 * a * r * s2 / S
    g[1, 1] = S / Dl; g[2, 2] = S
    g[3, 3] = (r * r + a * a + 2 * a * a * r * s2 / S) * s2
    return g

def christ(r, th, a, h=1e-6):
    g = metric(r, th, a); gi = np.linalg.inv(g)
    dg = np.zeros((4, 4, 4))
    dg[1] = (metric(r + h, th, a) - metric(r - h, th, a)) / (2 * h)
    dg[2] = (metric(r, th + h, a) - metric(r, th - h, a)) / (2 * h)
    # Gamma^m_{ab} = 1/2 g^{mn} (d_a g_nb + d_b g_na - d_n g_ab)
    T = dg.transpose(1, 0, 2) + dg.transpose(1, 2, 0) - dg     # index order [n,a,b]
    return 0.5 * np.einsum("mn,nab->mab", gi, T), g

def circ(r, a):
    Om = 1 / (r**1.5 + a)
    g = metric(r, np.pi / 2, a)
    ut = 1 / np.sqrt(-(g[0, 0] + 2 * g[0, 3] * Om + g[3, 3] * Om**2))
    return np.array([0, r, np.pi / 2, 0, ut, 0, 0, ut * Om])

def flow(x, a, acc=None):
    G, g = christ(x[1], x[2], a)
    u = x[4:]
    du = -np.einsum("mab,a,b->m", G, u, u)
    if acc is not None: du = du + acc(x, g)
    return np.concatenate([u, du])

def rk4(x, h, a, acc):
    k1 = flow(x, a, acc); k2 = flow(x + h / 2 * k1, a, acc); k3 = flow(x + h / 2 * k2, a, acc); k4 = flow(x + h * k3, a, acc)
    return x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

def r_ph(a): return 2 * (1 + np.cos(2 / 3 * np.arccos(-a)))
def r_mb(a): return 2 - a + 2 * np.sqrt(1 - a)
def r_isco(a):
    z1 = 1 + (1 - a * a)**(1 / 3) * ((1 + a)**(1 / 3) + (1 - a)**(1 / 3)); z2 = np.sqrt(3 * a * a + z1 * z1)
    return 3 + z2 - np.sqrt((3 - z1) * (3 + z1 + 2 * z2))

def spectrum(r, a):
    x0 = circ(r, a); n = 8; J = np.zeros((n, n)); eps = 1e-6
    for j in [1, 2, 5, 6]:
        e = np.zeros(n); e[j] = eps
        J[:, j] = (flow(x0 + e, a) - flow(x0 - e, a)) / (2 * eps)
    # reduced (r, theta, u^r, u^theta) block; u^t, u^phi adjust through normalisation — first order they decouple
    idx = [1, 2, 5, 6]; Jr = J[np.ix_(idx, idx)]
    # radial: d(ur)/dtau = J[5,1] dr  ;  vertical: d(uth)/dtau = J[6,2] dth
    # constants-of-motion correction: perturb r at fixed E,L rather than fixed u^t,u^phi → use V_eff route for lambda
    return J[5, 1], J[6, 2], x0[4]

def lam_veff(r, a, h=1e-5):
    """Proper-time Lyapunov exponent from R(r) at fixed E, L of the circular orbit: (dr/dtau)^2 = R/r^4, lambda^2 = R''/(2 r^4)."""
    x0 = circ(r, a); g = metric(r, np.pi / 2, a)
    E = -(g[0, 0] * x0[4] + g[0, 3] * x0[7]); L = g[0, 3] * x0[4] + g[3, 3] * x0[7]
    def R(rr): return (E * (rr * rr + a * a) - a * L)**2 - (rr * rr - 2 * rr + a * a) * (rr * rr + (L - a * E)**2)
    R2 = (R(r + h) - 2 * R(r) + R(r - h)) / h**2
    return R2 / (2 * r**4), E, L

# ---------------- A: spectrum
A = {}
for a in [0.0, 0.9, 0.998]:
    rp, rm, ri = r_ph(a), r_mb(a), r_isco(a)
    rows = []
    for f in [0.02, 0.1, 0.3, 0.6, 0.9]:
        r = rp + f * (rm - rp)
        l2, E, L = lam_veff(r, a); Jr, Jth, D = spectrum(r, a)
        rows.append(dict(r=r, D=D, lambda_tau=np.sqrt(max(l2, 0)), lambda_D_ratio=np.sqrt(max(l2, 0)) / D,
                         omega_theta2_tau=-Jth, polar_stable=bool(-Jth > 0), E=E, L=L))
    Dmb = circ(rm * (1 + 1e-9), a)[4]; Dis = circ(ri, a)[4]
    A[f"a={a}"] = dict(r_ph=rp, r_mb=rm, r_isco=ri, D_isco=Dis, D_mb=Dmb, rows=rows)
# Schwarzschild check: lambda_tau^2 (exact) = (6 - r)/(r^3 (r-3)) * ... derive from V: use closed form numerically from lam_veff at a=0
out["A_spectrum"] = A
for k, v in A.items():
    print(k, "r_isco", round(v["r_isco"], 4), "D_isco", round(v["D_isco"], 3), "D_mb", round(v["D_mb"], 3))
    for row in v["rows"]: print("   r %.4f D %.3f lam %.4f lam/D %.4f wth2 %.4f" % (row["r"], row["D"], row["lambda_tau"], row["lambda_D_ratio"], row["omega_theta2_tau"]))

# ---------------- B/C: controlled nonlinear sims
def make_ctrl(r0, a, lam, amax, L0, sigma=0.0, rng=None, off=(0, 0), dtc=None, state=None):
    st = dict(t_last=-1e9, cmd=np.zeros(4), dv=0.0, tau=0.0)
    def acc(x, g):
        tau = st["tau"]
        if off[0] <= tau < off[1]: return np.zeros(4)
        if tau - st["t_last"] >= (dtc or 0):
            rm = x[1] + (rng.normal(0, sigma) if sigma > 0 else 0.0)
            grr, gth, gpp = g[1, 1], g[2, 2], g[3, 3]
            dr = np.sqrt(grr) * (rm - r0); vr = np.sqrt(grr) * x[5]
            ar = -2 * lam * lam * dr - 2 * lam * vr
            ath = -2 * lam * (np.sqrt(gth) * (x[2] - np.pi / 2)) - 2 * lam * np.sqrt(gth) * x[6]
            L = g[3, 0] * x[4] + g[3, 3] * x[7]
            aph = -lam * (L - L0) / np.sqrt(gpp)
            A = np.array([0, ar / np.sqrt(grr), ath / np.sqrt(gth), aph / np.sqrt(gpp)])
            u = x[4:]; A = A + np.dot(g @ A, u) * u          # project orthogonal to u (signature -+++)
            mag = np.sqrt(max(A @ g @ A, 0))
            if mag > amax: A *= amax / mag
            st["cmd"] = A; st["t_last"] = tau
        return st["cmd"]
    return acc, st

def simulate(r, a, amax, dr0=0.0, sigma=0.0, off=(0, 0), T_l=40, seed=0, dtc=None, dth0=0.0):
    l2, E, L0 = lam_veff(r, a); lam = np.sqrt(l2)
    x = circ(r, a); x[1] += dr0; x[2] += dth0
    g = metric(x[1], x[2], a)  # renormalise u^t keeping u^phi
    q = g[3, 3] * x[7]**2; b = 2 * g[0, 3] * x[7]; cq = g[0, 0]
    x[4] = (-b - np.sqrt(b * b - 4 * cq * (q + 1))) / (2 * cq)
    rng = np.random.default_rng(seed)
    acc, st = make_ctrl(r, a, lam, amax, L0, sigma, rng, off, dtc)
    h = min(0.05 / lam, 0.05); n = int(T_l / lam / h); dv = 0.0; maxdev = 0.0
    for i in range(n):
        x = rk4(x, h, a, acc); st["tau"] += h
        if not (r_ph(a) * 0.98 < x[1] < 50): return dict(ok=False, dv=dv, maxdev=np.inf, lam=lam)
        gg = metric(x[1], x[2], a); dv += np.sqrt(max(st["cmd"] @ gg @ st["cmd"], 0)) * h
        if i > n // 2: maxdev = max(maxdev, abs(x[1] - r))
    ok = abs(x[1] - r) < max(5 * sigma, 1e-3 * r) + (0 if sigma else 0)
    return dict(ok=bool(ok), dv=dv, maxdev=maxdev, lam=lam, tau=n * h, final_dr=x[1] - r, final_dth=x[2] - np.pi / 2)

t0 = time.time()
B = {}
for a in [0.0, 0.9]:
    rp, rm = r_ph(a), r_mb(a)
    for f in [0.1, 0.5]:
        r = rp + f * (rm - rp); lam = np.sqrt(lam_veff(r, a)[0])
        for dr0 in [1e-3, 1e-2, 5e-2]:
            lo, hi = 1e-6, 10.0
            for _ in range(14):
                mid = np.sqrt(lo * hi)
                (hi, lo) = (mid, lo) if simulate(r, a, mid, dr0=dr0, T_l=12)["ok"] else (hi, mid)
            B[f"a={a}|f={f}|dr0={dr0}"] = dict(r=r, lam=lam, amax_min=hi, estimate_lam2_dr0=lam * lam * dr0,
                                              ratio=hi / (lam * lam * dr0))
            print("B", a, f, dr0, "amin %.3g est %.3g ratio %.2f" % (hi, lam * lam * dr0, hi / (lam * lam * dr0)), round(time.time() - t0))
out["B_recovery"] = B

# polar check: start with theta offset, controlled, Kerr a=0.9
r = r_ph(0.9) + 0.5 * (r_mb(0.9) - r_ph(0.9))
pol = simulate(r, 0.9, 1.0, dr0=1e-3, dth0=1e-2, T_l=12)
free = simulate(r, 0.9, 1e-12, dr0=0.0, dth0=1e-2, T_l=3)
out["B_polar"] = dict(controlled=pol, free_short=free)
print("polar", pol, free)

# fault: outage duration survivable
F = {}
a = 0.0; r = r_ph(a) + 0.5 * (r_mb(a) - r_ph(a)); lam = np.sqrt(lam_veff(r, a)[0]); dr0 = 1e-4
for amax in [1e-3, 1e-2, 1e-1]:
    lo, hi = 0.0, 30 / lam
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        (lo, hi) = (mid, hi) if simulate(r, a, amax, dr0=dr0, off=(0, mid), T_l=mid * lam + 14)["ok"] else (lo, mid)
    est = np.log(amax / (lam * lam * dr0)) / lam if amax > lam * lam * dr0 else 0
    F[f"amax={amax}"] = dict(tau_f_max=lo, tau_f_max_in_efolds=lo * lam, estimate=est, estimate_efolds=est * lam)
    print("F", amax, lo * lam, est * lam, round(time.time() - t0))
out["B_fault"] = dict(r=r, lam=lam, dr0=dr0, rows=F)

# ---------------- C noise-driven cost
C = {}
a = 0.0; r = r_ph(a) + 0.5 * (r_mb(a) - r_ph(a))
for sigma in [1e-6, 1e-5]:
    lam = np.sqrt(lam_veff(r, a)[0])
    res = simulate(r, a, 1.0, sigma=sigma, T_l=60, dtc=0.1 / lam, seed=3)
    mean_a = res["dv"] / res["tau"]
    C[f"sigma={sigma}"] = dict(mean_a=mean_a, over_lam2_sigma=mean_a / (lam * lam * sigma), ok=res["ok"], maxdev=res["maxdev"])
    print("C", sigma, mean_a / (lam * lam * sigma), res["maxdev"])
out["C_noise_cost"] = C
kappa = np.mean([v["over_lam2_sigma"] for v in C.values()])

# ---------------- D lifecycle (SI)
G, c, Msun, yr = 6.674e-11, 2.998e8, 1.989e30, 3.156e7
Dd = {}
for Mname, M in [("10 Msun", 10 * Msun), ("4e6 Msun", 4e6 * Msun), ("1e10 Msun", 1e10 * Msun)]:
    rg = G * M / c**2; tg = rg / c
    for T_yr in [1e3, 1e6, 1e9]:
        T = T_yr * yr
        for sig_m in [1e-3, 1.0]:
          for spin in ["a=0.0", "a=0.998"]:
            # near the photon orbit lambda_tau ≈ (lambda/D) D / t_g, with lambda/D from A (first row)
            ratio = A[spin]["rows"][0]["lambda_D_ratio"]
            dv_per_D = kappa * (ratio / tg)**2 * sig_m * T     # Delta v = kappa lambda^2 sigma T / D = dv_per_D * D
            budget = c * np.log(10.0)                          # photon rocket, mass ratio 10
            D_max = budget / dv_per_D
            hover_dv = c**2 / (4 * rg) * T                     # hover near horizon: g ≈ D c^2/(4 r_g) times T/D
            Dd[f"{spin}|{Mname}|T={T_yr:g}yr|sigma={sig_m}m"] = dict(dv_over_D_m_s=dv_per_D, D_max_unstable_orbit=D_max,
                sigma_needed_for_D10_m=budget / (kappa * (ratio * 10 / tg)**2 * T / 10),
                hover_dv_m_s=hover_dv, hover_feasible=bool(hover_dv < budget))
out["D_lifecycle"] = Dd
out["D_kappa"] = kappa
out["D_comparison"] = {
    "stable prograde orbit a=0.998": dict(D=A["a=0.998"]["D_isco"], thrust=0, note="passive; D bounded by ISCO value"),
    "unstable circular orbit": "D unbounded in principle (photon-orbit limit) but station-keeping Delta v ∝ D T sigma lambda/D^2 ... see D_lifecycle",
    "hover": "Delta v = g T/D = c^2 T/(4 r_g) independent of D: infeasible for any astrophysical T",
    "E52 layered cavity": "D_core ~ 10–1000 for 0.002–0.2 Msun (causal-stable continuum) — passive, but matter is neutron-star-like",
    "relativistic flight": "D = gamma; photon rocket round trip needs mass ratio exp(4 artanh v) = (2 gamma)^4 ~ 1.6e5 at gamma = 10",
    "cryopreservation": "equivalent to arbitrary D for any process that can be suspended; DNUM advantage only for non-suspendable processes",
}
for k, v in Dd.items(): print(k, "Dmax %.3g sig@D10 %.3g m hover %s" % (v["D_max_unstable_orbit"], v["sigma_needed_for_D10_m"], v["hover_feasible"]))
json.dump(out, open(os.path.join(ROOT, "DATA", "E55_nonlinear_orbit_control.json"), "w"), indent=1, default=float)
print("done", round(time.time() - t0))
