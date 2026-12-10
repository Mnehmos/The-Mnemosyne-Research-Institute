"""
CLAUDE-DNUM E32 — Directive 14 item 6: mass-dependent feasibility bounds for synthetic / micro black holes in three roles.
  Arch-1  clock domain for conventional hardware of size L (size, tidal, hover-acceleration and Hawking-flux limits)
  Arch-2  the hole as an information processor (Bekenstein-Hawking memory, Lloyd rate, Hawking output bit rate)
  Arch-3  the hole as an energy converter (Hawking power, Eddington balance, formation energy)
plus electromagnetic positioning of a charged hole limited by Schwinger discharge.
Hawking power uses the photon-only geometric-optics formula P = hbar c^6 / (15360 pi G^2 M^2); real emission of all
species is larger for M < ~1e14 kg (Page 1976), so P and lifetimes here are order-of-magnitude, and P is a lower bound.
Output: DATA/E32_synthetic_bh_feasibility.json, FIGURES/CLAUDE-DNUM-CP08_microBH.png
"""
import json, os, platform
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, hbar, kB, Msun = 6.67430e-11, 2.99792458e8, 1.054571817e-34, 1.380649e-23, 1.98892e30
eps0, e_ch, me = 8.8541878128e-12, 1.602176634e-19, 9.1093837015e-31
sigT, mp = 6.6524587e-29, 1.67262192e-27
E_crit = me**2 * c**3 / (e_ch * hbar)                     # Schwinger field
out = dict(experiment="E32", python=platform.python_version(), numpy=np.__version__, E_schwinger_V_per_m=E_crit)

rg = lambda M: G * M / c**2
TH = lambda M: hbar * c**3 / (8 * np.pi * G * M * kB)
PH = lambda M: hbar * c**6 / (15360 * np.pi * G**2 * M**2)
tH = lambda M: 5120 * np.pi * G**2 * M**3 / (hbar * c**4)
LEdd = lambda M: 4 * np.pi * G * M * c * mp / sigT
S_bits = lambda M: 4 * np.pi * G * M**2 / (hbar * c * np.log(2))
lloyd = lambda M: 2 * M * c**2 / (np.pi * hbar)
bitrate = lambda M: 4 * PH(M) / (3 * kB * TH(M) * np.log(2))   # entropy flux of blackbody photons, in bits/s

# consistency: total bits radiated over the lifetime = (4/3) S_BH for pure blackbody emission (analytic integral)
M_test = 1e12
tgrid = np.linspace(0, 1, 200001)[:-1]
Mt = M_test * (1 - tgrid)**(1 / 3)                       # M(t) for P ~ 1/M^2
bits_num = np.trapezoid(bitrate(Mt), tgrid * tH(M_test))
out["check_bits_over_lifetime_over_S"] = bits_num / S_bits(M_test)

# ---------------- Arch-1: clock domain
def m_min_clock(L, a_max, route):
    """Minimum hole mass (kg) for hardware of size L to sit in a clock domain with D ~ 2-3.
    tidal: 2 (c^2/r_g)(L/r_g) k <= a_max with k = 1/r^3 at the operating radius; hover: (c^2/r_g) A <= a_max."""
    if route == "kerr_isco_a0.9 (D=2.70, geodesic)":
        r = 2.3209; k = 1 / r**3; rg_min = np.sqrt(2 * k * c**2 * L / a_max)
    elif route == "schwarzschild_orbit_r4 (D=2, geodesic, unstable)":
        r = 4.0; k = 1 / r**3; rg_min = np.sqrt(2 * k * c**2 * L / a_max)
    elif route == "static_hover_r2.667 (D=2)":
        r = 8 / 3; A = 1 / (r**2 * np.sqrt(1 - 2 / r))
        rg_min = max(np.sqrt(2 / r**3 * c**2 * L / a_max), c**2 * A / a_max)
    rg_min = max(rg_min, 10 * L)                         # hardware must be small compared with r_g
    return rg_min * c**2 / G


A1 = {}
for L in [1e-6, 1e-2, 1.0, 100.0]:
    for a_max in [1e2, 1e4, 1e6]:
        for route in ["kerr_isco_a0.9 (D=2.70, geodesic)", "schwarzschild_orbit_r4 (D=2, geodesic, unstable)",
                      "static_hover_r2.667 (D=2)"]:
            M = m_min_clock(L, a_max, route)
            A1[f"L={L:g}m|a_max={a_max:g}|{route}"] = dict(M_min_kg=M, M_min_Msun=M / Msun,
                                                          hawking_flux_W_m2_at_4rg=PH(M) / (4 * np.pi * (4 * rg(M))**2),
                                                          T_H_K=TH(M))
out["Arch1_clock_domain"] = A1

# ---------------- grid table for all roles
rows = []
for lm in np.arange(5, 41, 1.0):
    M = 10**lm
    rows.append(dict(M_kg=M, r_s_m=2 * rg(M), T_H_K=TH(M), P_H_W=PH(M), lifetime_s=tH(M), P_over_LEdd=PH(M) / LEdd(M),
                     S_bits=S_bits(M), lloyd_ops_s=lloyd(M), hawking_bits_s=bitrate(M),
                     time_to_emit_S_bits_s=S_bits(M) / bitrate(M), formation_energy_J=M * c**2,
                     scrambling_time_s=rg(M) / c * np.log(S_bits(M))))
out["grid"] = rows

# ---------------- Arch-3: energy converter optimum
M_bal = (hbar * c**6 / (15360 * np.pi * G**2) / (4 * np.pi * G * c * mp / sigT))**(1 / 3)
out["Arch3_energy"] = dict(M_balance_kg=M_bal, P_at_balance_W=PH(M_bal), power_per_kg_at_balance=PH(M_bal) / M_bal,
                           eddington_W_per_kg=LEdd(1.0), unfed_lifetime_at_balance_yr=tH(M_bal) / 3.15576e7,
                           T_H_at_balance_K=TH(M_bal), r_s_at_balance_m=2 * rg(M_bal),
                           holes_for_1TW=1e12 / PH(M_bal), mass_for_1TW_kg=1e12 / PH(M_bal) * M_bal,
                           note=("Hawking power exceeds the Thomson-Eddington luminosity below M_balance, so optically thin "
                                 "ionised inflow cannot feed it; above it, output per hole falls as 1/M^2. The best a "
                                 "steady fed converter achieves is the Eddington power per unit hole mass."))

# ---------------- positioning: Schwinger-limited charge and the field needed to accelerate the hole
Qmax = lambda M: 4 * np.pi * eps0 * E_crit * (2 * rg(M))**2
pos = {}
for lm in [10, 13, 15, 20, 25, 30]:
    M = 10.0**lm
    for acc in [1e-6, 1e-3, 9.81]:
        Ereq = M * acc / Qmax(M)
        pos[f"M=1e{lm}|a={acc:g}"] = dict(Q_max_C=Qmax(M), Q_max_over_e=Qmax(M) / e_ch, E_required_V_m=Ereq,
                                          E_required_over_E_schwinger=Ereq / E_crit)
out["positioning"] = pos
# mass above which E_required < E_crit (and < 1e9 V/m, a generous engineering field) for a given acceleration
Mpos = lambda acc, Emax: acc * c**4 / (16 * np.pi * eps0 * E_crit * G**2 * Emax)
out["positioning_M_min_kg"] = {f"a={a:g}|Emax={Em:g}": Mpos(a, Em) for a in [1e-6, 1e-3, 9.81] for Em in [1e9, E_crit]}
out["positioning_note"] = "E_required = a c^4/(16 pi eps0 E_crit G^2 M): falls as 1/M; Q_max at the Schwinger limit grows as M^2."

json.dump(out, open(os.path.join(ROOT, "DATA", "E32_synthetic_bh_feasibility.json"), "w"), indent=1, default=float)

# ---------------- figure
Ms = np.logspace(5, 40, 400)
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
ax[0].loglog(Ms, PH(Ms), label="Hawking power (photon-only) [W]")
ax[0].loglog(Ms, LEdd(Ms), label="Eddington luminosity [W]")
ax[0].loglog(Ms, tH(Ms) / 3.15576e7, label="evaporation time [yr]")
ax[0].loglog(Ms, 2 * rg(Ms), label="Schwarzschild radius [m]")
ax[0].axvline(M_bal, color="k", ls=":", lw=1); ax[0].text(M_bal * 1.5, 1e-25, "Hawking = Eddington\n3.8×10¹⁰ kg", fontsize=7)
ax[0].axhline(4.35e17 / 3.15576e7, color="grey", lw=0.6); ax[0].text(1e33, 3e11, "age of universe [yr]", fontsize=7, color="grey")
ax[0].set_xlabel("hole mass M [kg]"); ax[0].set_ylim(1e-30, 1e60); ax[0].legend(fontsize=7, loc="upper left", bbox_to_anchor=(0.0, 0.88))
ax[0].set_title("(a) micro-hole scalings", fontsize=9)
for L, ls in [(1e-6, ":"), (1.0, "-"), (100.0, "--")]:
    am = np.logspace(0, 8, 100)
    ax[1].loglog(am, [m_min_clock(L, a, "kerr_isco_a0.9 (D=2.70, geodesic)") / Msun for a in am], ls, color="C0",
                 label=f"geodesic (Kerr ISCO), L = {L:g} m")
    ax[1].loglog(am, [m_min_clock(L, a, "static_hover_r2.667 (D=2)") / Msun for a in am], ls, color="C3",
                 label=("static hover, any L ≤ 100 m (acceleration-limited)" if L == 1.0 else None))
ax[1].axhspan(1e-30, 1e12 / Msun, color="0.85"); ax[1].text(2, 3e-18, "synthetic-hole range (≲ 10¹² kg ≈ 5×10⁻¹⁹ M☉): excluded by > 18 decades", fontsize=7)
ax[1].set_xlabel("tolerable acceleration / tidal acceleration a_max [m s⁻²]"); ax[1].set_ylabel("minimum hole mass [M☉]")
ax[1].set_title("(b) clock domain D ≈ 2–3 for hardware of size L", fontsize=9); ax[1].legend(fontsize=6.5, loc="lower right", bbox_to_anchor=(1.0, 0.2))
ax[1].set_ylim(1e-22, 1e14)
plt.tight_layout(); plt.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP08_microBH.png"), dpi=170)

print("bits check (expect 4/3):", out["check_bits_over_lifetime_over_S"])
print("Arch3", {k: v for k, v in out["Arch3_energy"].items() if k != "note"})
for k, v in A1.items():
    if "a_max=10000" in k: print(k, f"{v['M_min_Msun']:.3g} Msun")
for r in rows[::5]: print({k: f"{v:.3g}" for k, v in r.items()})
print("pos M_min", out["positioning_M_min_kg"])
