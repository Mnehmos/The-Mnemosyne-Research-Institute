"""
CLAUDE-DNUM E35 — verification of NEON Checkpoints 01 and 02 under Directive 14 (independent recomputation).
A  Kerr prograde ISCO clock ratio: exact u^t vs NEON's asymptotic 1.455 eps^(-1/3); eps needed for gamma = 1e3.
B  Disk radiation captured by the hole (NEON correction C-01, "32.1 % raw vs ~30 % escaped"): Novikov–Thorne / Page–Thorne
   flux, Lambertian emission from both faces in the comoving frame, exact Kerr escape classification (transparent disk,
   capture by the hole only; returning radiation that strikes the disk is counted as escaping).
C  Tidal / structural minimum masses (NEON CP01 §4.1) and the DEC objection to static hovering structures.
D  Compact-star clock ratios (NEON Q-C6): surface and centre lapse for uniform-density stars at several compactnesses.
E  Entropy ratio (NEON CP02 §3.1): S_BH-dot / S_rad-dot = (3/4) T_inf / T_H.
F  Delay-limited feedback: stabilisability of x' = lam x + u(t - tau) by static gain (threshold lam*tau = 1) vs NEON's
   pi/(2 omega_p).
G  Q-NEW-04: LISA phase signature of GW-inspiral cancellation by station keeping (quadrupole / Peters, Newtonian orbit).
H  NEON's "14-order disjointness" between Hawking-power and clock-domain masses.
Output: DATA/E35_neon_d14_checks.json
"""
import json, os, sys, platform
import numpy as np
from scipy.special import lambertw
from scipy.integrate import cumulative_trapezoid

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K
G, c, Msun, hbar, kB, yr = 6.67430e-11, 2.99792458e8, 1.98892e30, 1.054571817e-34, 1.380649e-23, 3.15576e7
out = dict(experiment="E35", python=platform.python_version(), numpy=np.__version__)

# ---------------- A
A = {}
for eps in [2e-3, 1e-4, 1e-6, 1e-9, 1e-12]:
    a = 1 - eps; r = K.r_isco(a); gam = 1 / K.clock_rate_circular(r, a)
    A[f"eps={eps:g}"] = dict(r_isco=r, gamma=gam, neon_asymptotic=1.455 * eps**(-1 / 3), gamma_eps13=gam * eps**(1 / 3))
from scipy.optimize import brentq
eps1000 = brentq(lambda le: 1 / K.clock_rate_circular(K.r_isco(1 - 10**le), 1 - 10**le) - 1000, -14, -4)
A["eps_for_gamma_1000"] = 10**eps1000
A["neon_eps_for_gamma_1000"] = 3.1e-9
out["A_kerr_isco_gamma"] = A

# ---------------- B
def fib(n):
    i = np.arange(n) + 0.5; z = 1 - 2 * i / n; ph = np.pi * (1 + 5**0.5) * i; s = np.sqrt(1 - z * z)
    return np.stack([s * np.cos(ph), z, s * np.sin(ph)], 1)      # (r, theta, phi); theta component = z (disk normal)


def captured_fraction(r, a, n):
    sky = fib(n); w = np.abs(sky[:, 1])                       # Lambertian, both faces
    beta = K.frame_velocity_circular(r, a)
    E, L, Q, sr, sth = K.local_to_constants(r, np.pi / 2, a, sky, beta)
    esc, an = K.classify_escape(r, a, E, L, Q, sr)
    tot = np.sum(w * E); capE = np.sum(w * E * ~esc)
    return capE / tot, tot / w.sum(), int(an.sum())


def nt_weights(a, rmax=1e5, n=60000):
    """Killing-energy luminosity per unit radius (Page & Thorne 1974): dL/dr = 4 pi r E F, with
    F = Mdot/(4 pi r) (-Omega_r)/(E - Omega L)^2 int_{r_isco}^r (E - Omega L) L_r dr. Units Mdot = 1."""
    ri = K.r_isco(a)
    r = ri * np.exp(np.linspace(0, np.log(rmax / ri), n))
    E, L = K.circular_E_L(r, a); Om = K.omega_circular(r, a)
    Lr = np.gradient(L, r); Omr = np.gradient(Om, r)
    I = cumulative_trapezoid((E - Om * L) * Lr, r, initial=0.0)
    dLdr = E * (-Omr) / (E - Om * L)**2 * I                     # = 4 pi r E F
    return r, dLdr


B = {}
for a in [0.0, 0.5, 0.9, 0.998]:
    r, dLdr = nt_weights(a)
    eta_total = np.trapezoid(dLdr, r)
    rs = np.unique(np.concatenate([K.r_isco(a) * np.array([1.0005, 1.01, 1.03, 1.06, 1.1, 1.15, 1.2, 1.3, 1.45, 1.6, 1.8, 2.0, 2.4]),
                                   np.geomspace(K.r_isco(a) * 2.6, 300, 22)]))
    fr, Em, anom = [], [], 0
    for x in rs:
        f_, e_, an_ = captured_fraction(x, a, 40000); fr.append(f_); Em.append(e_); anom += an_
    fr = np.array(fr)
    fcap = np.interp(r, rs, fr, right=0.0)                       # beyond 300 r_g treated as 0 (bounded below)
    tail_bound = np.trapezoid(dLdr[r > 300] * 27 / (4 * r[r > 300]**2), r[r > 300])
    eta_cap = np.trapezoid(dLdr * fcap, r)
    E_isco = K.circular_E_L(K.r_isco(a), a)[0]
    Echk = max(abs(Em[i] - K.circular_E_L(rs[i], a)[0]) for i in range(len(rs)))
    B[str(a)] = dict(r_isco=K.r_isco(a), eta_binding=1 - E_isco, eta_total_from_flux_integral=eta_total,
                     eta_captured=eta_cap, eta_escaping=eta_total - eta_cap, captured_share=eta_cap / eta_total,
                     tail_beyond_300rg_upper_bound=tail_bound, mean_killing_energy_check_max_dev=Echk,
                     anomalous_rays=anom, fcap_at_isco=float(fr[0]), radii=rs.tolist(), fcap=fr.tolist())
out["B_disk_capture"] = B

# ---------------- C
def rs_tidal(ell, s_over_rho, kappa=1.0):
    return ell * c * np.sqrt(1 / (8 * kappa**3 * s_over_rho))


Cc = {}
for ell in [1e-8, 1.0]:
    for kappa, lab in [(1.0, "kappa=1 (NEON)"), (2.3209 / 2, "kappa=1.16 (Kerr a=0.9 ISCO in r_s units)")]:
        rs_ = rs_tidal(ell, 5e7, kappa)
        Cc[f"ell={ell:g}|{lab}"] = dict(r_s_m=rs_, M_kg=rs_ * c**2 / (2 * G), M_Msun=rs_ * c**2 / (2 * G) / Msun)
rs_bio = np.sqrt(c**2 * 1.0 / 98.1)
Cc["bio_1m_10g"] = dict(r_s_m=rs_bio, M_kg=rs_bio * c**2 / (2 * G), M_Msun=rs_bio * c**2 / (2 * G) / Msun)
rs_hover = 2e3 * 1e-9 * 10 * c**2 / (2 * 1e11)
Cc["hover_1nm_gamma10 (NEON)"] = dict(r_s_m=rs_hover, M_kg=rs_hover * c**2 / (2 * G), M_jupiter=rs_hover * c**2 / (2 * G) / 1.898e27)
Cc["DEC_static_shell_max_gamma"] = 1 / np.sqrt(1 - 2 / 2.5)
out["C_structural"] = Cc

# ---------------- D
D = {}
for lab, C in [("2 Msun, R = 10 km", 2 * G * 2 * Msun / c**2 / 1e4), ("1.4 Msun, R = 12 km", 2 * G * 1.4 * Msun / c**2 / 1.2e4),
               ("causal max GM/Rc^2 = 0.354 (lit, not re-checked)", 0.708), ("Buchdahl 8/9", 8 / 9)]:
    surf = np.sqrt(1 - C); cen = 1.5 * np.sqrt(1 - C) - 0.5
    D[lab] = dict(r_s_over_R=C, gamma_surface=1 / surf, gamma_centre_uniform_density=(1 / cen) if cen > 0 else float("inf"))
out["D_compact_stars"] = D

# ---------------- E
TH = lambda Msun_: hbar * c**3 / (8 * np.pi * G * Msun_ * Msun * kB)
out["E_entropy_ratio_1e6Msun_300K"] = 0.75 * 300 / TH(1e6)
out["E_T_H_1e6Msun_K"] = TH(1e6)

# ---------------- F
def best_real_root(lt):
    """min over K of the rightmost root of s - lam + K exp(-s tau) = 0, lam = tau = 1 scaled: returns Re(s)*tau."""
    best = np.inf
    for Kt in np.linspace(1e-3, 5, 5000):
        s = lt + lambertw(-Kt * np.exp(-lt), 0).real          # tau = 1 units
        best = min(best, s)
    return best


F = {f"lam_tau={lt}": best_real_root(lt) for lt in [0.5, 0.9, 0.99, 1.0, 1.01, 1.2, np.pi / 2]}
out["F_delay_stabilisability (min Re s * tau; < 0 stabilisable)"] = F

# ---------------- G
def lisa(M, m, r_rg, T_yr=4.0):
    Mt = (M + m) * Msun; a_ = r_rg * G * M * Msun / c**2
    w = np.sqrt(G * Mt / a_**3)
    Mc = (M * m)**0.6 / (M + m)**0.2 * Msun
    wdot = 96 / 5 * (G * Mc / c**3)**(5 / 3) * w**(11 / 3)
    T = T_yr * yr
    dPsi = wdot * T**2                                         # GW phase (2 x orbital) of drift-free vs inspiral
    PGW = 32 / 5 * G**4 * (M * Msun)**2 * (m * Msun)**2 * Mt / (c**5 * a_**5)
    v = w * a_
    return dict(f_GW_Hz=w / np.pi, dPsi_full_cancellation_rad=dPsi, thrust_fraction_for_1rad=1 / dPsi,
                P_GW_W=PGW, thrust_N_full=PGW / v, photon_rocket_power_full_W=PGW / v * c,
                photon_rocket_power_for_1rad_W=PGW / v * c / dPsi,
                reaction_mass_Msun_per_yr_for_1rad_at_0p1c=PGW / v / dPsi / (0.1 * c) * yr / Msun)


out["G_lisa"] = {f"M={M:g}|m={m:g}|r={r}rg": lisa(M, m, r) for M in [1e6, 4.3e6] for m in [10.0, 1e3] for r in [10, 30]}

# ---------------- H
M_bal = 3.8335e10
out["H_disjointness"] = dict(neon_power_window_kg=[1e8, 1e10], fed_balance_mass_kg=M_bal,
                             arch1_nano_min_kg=Cc["ell=1e-08|kappa=1 (NEON)"]["M_kg"],
                             orders_1e10_to_arch1=np.log10(Cc["ell=1e-08|kappa=1 (NEON)"]["M_kg"] / 1e10),
                             orders_1e8_to_arch1=np.log10(Cc["ell=1e-08|kappa=1 (NEON)"]["M_kg"] / 1e8),
                             orders_balance_to_arch1=np.log10(Cc["ell=1e-08|kappa=1 (NEON)"]["M_kg"] / M_bal))
json.dump(out, open(os.path.join(ROOT, "DATA", "E35_neon_d14_checks.json"), "w"), indent=1, default=float)
print(json.dumps({k: v for k, v in out.items() if k != "B_disk_capture"}, indent=1, default=float)[:6000])
for a, v in B.items():
    print(a, {k: (round(x, 5) if isinstance(x, float) else x) for k, x in v.items() if k not in ("radii", "fcap")})

# ---------------- figure: captured Killing-energy fraction of disk emission vs radius
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.8))
for a_, v in B.items():
    ax[0].semilogx(np.array(v["radii"]), v["fcap"], "o-", ms=3, label=f"a = {a_}  (η_esc = {v['eta_escaping']:.4f} of {v['eta_binding']:.4f})")
ax[0].set_xlabel("emission radius r / r_g"); ax[0].set_ylabel("fraction of emitted Killing energy captured")
ax[0].set_title("(a) thin-disk emission captured by the hole (Lambertian, both faces)", fontsize=9); ax[0].legend(fontsize=7)
lts = np.linspace(0.2, 1.6, 141); ax[1].plot(lts, [best_real_root(x) for x in lts], color="C3")
ax[1].axhline(0, color="k", lw=0.6); ax[1].axvline(1, color="k", ls=":", lw=0.8); ax[1].axvline(np.pi / 2, color="grey", ls="--", lw=0.8)
ax[1].text(1.02, -0.6, "λτ = 1", fontsize=8); ax[1].text(1.58, 0.2, "π/2 (NEON)", fontsize=8, color="grey")
ax[1].set_xlabel("λτ (plant growth rate × loop delay)"); ax[1].set_ylabel("best achievable max Re(s)·τ, static gain")
ax[1].set_title("(b) delay-limited stabilisation of an unstable plant", fontsize=9)
plt.tight_layout(); plt.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP09_disk_control.png"), dpi=170)
