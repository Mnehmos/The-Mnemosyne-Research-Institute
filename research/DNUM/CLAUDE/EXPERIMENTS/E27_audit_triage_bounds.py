"""
CLAUDE-DNUM E27 — first falsification bounds for the directions the research audit lists as neglected.
Each block is a cheap, exact or closed-form screen meant to kill or bound a direction before a division is staffed.

I1  DNUM-INFO  Landauer-Tolman invariance: irreversible bit operations per DISTANT second, for energy delivered from
    infinity at Killing rate P_inf to a static node at depth Gamma, with its sink at the Tolman-local temperature of a
    reservoir that is at T_inf at infinity.  Claim: N_dot <= P_inf / (k T_inf ln2), independent of depth.
I2  DNUM-SETI  Gravitational "temporal separation": maximum clock-rate ratio 1/Gamma for stable circular orbits vs spin.
I3  DNUM-ENERGY Hawking sources: T_H, photon-blackbody power floor, lifetime; Eddington feeding balance (Thomson
    opacity), giving the mass above which a steadily fed Hawking source is possible at all.
I4  DNUM-ARCH  Nested rings: Peters inspiral time of a stellar BH around Sgr A* / M87* vs radius; ring-count cap from
    E03 (m/M < 2.30/N^3).
I5  DNUM-ENERGY rotational stock: (M - M_irr)/M vs spin (upper bound on all Penrose/superradiant/BZ extraction).
Output: DATA/E27_audit_triage_bounds.json
"""
import json, os, platform
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, hbar, kB, sig = 6.67430e-11, 2.99792458e8, 1.054571817e-34, 1.380649e-23, 5.670374419e-8
Msun, yr = 1.98892e30, 3.15576e7
out = dict(experiment="E27", python=platform.python_version(), numpy=np.__version__)

# ---- I1 Landauer-Tolman ----
I1 = []
Tinf, Pinf = 3.0, 1.0e20
for r in [1e4, 100, 10, 6, 3, 2.1, 2.001]:
    Gam = np.sqrt(1 - 2 / r)                         # static observer: dtau/dt = g = sqrt(f)
    P_loc = Pinf / Gam ** 2                          # energy blueshift 1/Gam and clock 1/Gam
    T_sink = Tinf / Gam                              # Tolman
    n_loc = P_loc / (kB * T_sink * np.log(2))        # per local second
    n_dist = n_loc * Gam
    I1.append(dict(r=r, Gamma=Gam, bits_per_distant_s=n_dist, ratio_to_infinity=n_dist / (Pinf / (kB * Tinf * np.log(2)))))
# a node whose sink is colder than Tolman (e.g. radiating to the hole's sky) gains T_tolman/T_actual
out["I1_landauer_tolman"] = dict(rows=I1, statement="N_dot_distant <= P_inf/(k T_inf ln2) for any static depth when the sink is "
                                 "Tolman-equilibrated; gains require T_sink,loc < T_inf/Gamma (a sink colder than Tolman), i.e. the cold-sky mechanism of P01/Opatrny/Hsiao.")


# ---- I2 temporal separation ----
def r_isco(a):
    z1 = 1 + (1 - a * a) ** (1 / 3) * ((1 + a) ** (1 / 3) + (1 - a) ** (1 / 3)); z2 = np.sqrt(3 * a * a + z1 * z1)
    return 3 + z2 - np.sqrt((3 - z1) * (3 + z1 + 2 * z2))


def Gam_circ(r, a):
    x = np.sqrt(r); return x ** 1.5 * np.sqrt(x ** 3 - 3 * x + 2 * a) / (x ** 3 + a)


I2 = {str(a): dict(r_isco=r_isco(a), Gamma_isco=Gam_circ(r_isco(a), a), dilation_isco=1 / Gam_circ(r_isco(a), a))
      for a in [0.0, 0.5, 0.9, 0.99, 0.998, 0.9999, 0.999999]}
out["I2_temporal_separation"] = I2

# ---- I3 Hawking ----
I3 = []
kappa_T = 0.04  # m^2/kg, electron scattering for ionised H (Thomson); Klein-Nishina lowers it for T_H >> m_e c^2
for M in [1e7, 1e9, 1e11, 1e12, 1e15, 1e20]:
    TH = hbar * c ** 3 / (8 * np.pi * G * M * kB)
    P = hbar * c ** 6 / (15360 * np.pi * G ** 2 * M ** 2)   # photon-only geometric-optics floor (Page factors raise it)
    t = 5120 * np.pi * G ** 2 * M ** 3 / (hbar * c ** 4)
    LEdd = 4 * np.pi * G * M * c / kappa_T
    I3.append(dict(M_kg=M, r_s_m=2 * G * M / c ** 2, T_H_K=TH, kT_H_MeV=kB * TH / 1.602176634e-13, P_photon_W=P, lifetime_s=t,
                   lifetime_yr=t / yr, L_Edd_Thomson_W=LEdd, P_over_LEdd=P / LEdd))
M_bal = (hbar * c ** 5 * kappa_T / (61440 * np.pi ** 2 * G ** 3)) ** (1 / 3)
out["I3_hawking"] = dict(rows=I3, M_balance_kg=M_bal, P_at_balance_W=hbar * c ** 6 / (15360 * np.pi * G ** 2 * M_bal ** 2),
                         T_H_at_balance_K=hbar * c ** 3 / (8 * np.pi * G * M_bal * kB),
                         note="Below M_balance the Hawking output exceeds the Thomson Eddington luminosity, so radiation pressure blocks "
                              "steady spherical feeding of ionised gas; Klein-Nishina suppression at kT_H >> 0.5 MeV weakens this, and "
                              "non-photon species (Page 1976) raise P. Order-of-magnitude screen only.")

# ---- I4 nested rings ----
I4 = {}
for name, Mh in [("SgrA*", 4.3e6), ("M87*", 6.5e9)]:
    for m in [10.0, 1e3]:
        for rr in [10, 100, 1000, 1e4, 1e5]:
            M, mm = Mh * Msun, m * Msun; rg = G * M / c ** 2; a = rr * rg
            t = 5 / 256 * c ** 5 * a ** 4 / (G ** 3 * M * mm * (M + mm))
            mu = m / Mh; Nmax = (2.30 / mu) ** (1 / 3)
            I4[f"{name}|m{m:g}|r{rr:g}"] = dict(t_GW_yr=t / yr, period_d=2 * np.pi * np.sqrt(a ** 3 / (G * (M + mm))) / 86400,
                                              N_max_stable_ring=Nmax, ring_mass_fraction_at_Nmax=Nmax * mu)
out["I4_rings"] = I4

# ---- I5 rotational stock ----
I5 = {}
for a in [0.0, 0.5, 0.9, 0.99, 0.998, 1.0]:
    Mirr = np.sqrt((1 + np.sqrt(1 - a * a)) / 2)
    I5[str(a)] = dict(rot_fraction=1 - Mirr)
out["I5_rotational_stock"] = I5
json.dump(out, open(os.path.join(ROOT, "DATA", "E27_audit_triage_bounds.json"), "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "I4_rings"}, indent=1, default=str)[:6000])
for k, v in I4.items():
    print(k, {kk: f"{vv:.3g}" for kk, vv in v.items()})
