"""
CLAUDE-DNUM E24 — NEON CP05 sec. 2 and 5, V05-C; synthesis explorers; Directive 07 items 5-9 (H17-H21).
Closed forms only.  Every parameter that is an assumption is named; literature values are flagged as unaudited.

E24-A  OQ-03 accounting rules (NEON CP05 sec. 2) checked on an isotropic comoving emitter at the a* = 0.998 ISCO, where the
       photon 4-momentum rate is exactly P_loc u^mu per unit proper time.
E24-B  Synthesis explorers: thermal-capacity (M87*, Kerr 0.998), Sgr A* rotational reservoir, illustrative collected power,
       Kardashev index; T* range over NEON's own (m_g, Sigma_r) sweep.
E24-C  H19 anchoring: a collector that absorbs a radially directed beam of power P_int at distance d from mass M and holds
       station against it needs gravitating mass m = eta_mom P_int d^2 / (c G M)  (statite condition).  Per unit intercepted
       power this is d^2/(cGM) = x^2 G M / c^5 at d = x r_g.
E24-D  H17 (Kerr power + r=3 radiator) vs stellar baseline at matched DISTANT-clock useful power: break-even inequality.
E24-E  H21 toy leverage for Blandford-Znajek jets: P_BZ = (kappa/4 pi c) Phi^2 Omega_H^2 (Gaussian; kappa ~ 0.05) vs the
       energy to assemble the flux, E_B ~ Phi^2 * 32/(24 pi^2 r_g) (uniform field over a 2 r_g sphere threading pi r_g^2).
       Lambda(tau) = P_BZ tau / E_B.  Order of magnitude only.
E24-F  H20 cascade bound: Killing energy extracted from a stream of rest mass m, summed over any number of stages, is
       <= m c^2 (1 - E_final); with E_final >= Omega_H L_final for matter crossing the horizon (first law / area theorem).
Output: DATA/E24_h17_h21_bounds.json
"""
import json, os, sys, platform
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K

c, G, Msun, sig, AU, pc, yr = 299792458.0, 6.67430e-11, 1.98847e30, 5.670374419e-8, 1.495978707e11, 3.0856775814913673e16, 3.15576e7
a = 0.998
out = dict(experiment="E24", python=platform.python_version(), numpy=np.__version__)

# ---------------- A
ri = K.r_isco(a); e, l = K.circular_E_L(ri, a); Om = K.omega_circular(ri, a); Gam = K.clock_rate_circular(ri, a)
P = 1.0                                   # local power, per unit proper time
Edot_inf, Ldot_inf = e * Gam * P, l * Gam * P          # per unit distant time (photon 4-momentum rate P u^mu)
A = dict(r_isco=ri, e=e, l=l, Omega=Om, Gamma=Gam, inv_Gamma=1 / Gam,
         P_loc_for_1e26W_distant=1e26 / Gam,
         Edot_inf_exact=Edot_inf, Ldot_inf_exact=Ldot_inf,
         helical_check_per_proper_time=(e - Om * l) * P - Gam * P,
         NEON_rule2_external=Gam * P + Om * Ldot_inf,          # NEON: P_supply,inf = Gamma P_loc + Omega Ldot
         corrected_rule2_external=Gam ** 2 * P + Om * Ldot_inf,
         NEON_rule2_onboard=e * Gam * P,
         note="NEON's two supply expressions must agree for this emitter; they do only with Gamma^2 P_loc (or with all rates per "
              "proper time). With Ldot per distant time the first term is too large by 1/Gamma = 10.79.")
out["A"] = A

# ---------------- B
def lio(Mkg, T, coeff):
    rg = G * Mkg / c ** 2
    return coeff * np.pi * sig * T ** 4 * rg ** 2
M87 = 6.5e9 * Msun
B = dict(M87_schw_108pi_W=lio(M87, 300, 108), M87_kerr_95p83pi_W=lio(M87, 300, 95.8304),
         M87_kerr_1pct_W=0.01 * lio(M87, 300, 95.8304), earths_20TW=0.01 * lio(M87, 300, 95.8304) / 2e13,
         typeII_1e26=0.01 * lio(M87, 300, 95.8304) / 1e26)
MS = 4.3e6 * Msun
Erot = MS * c ** 2 * (1 - K.irreducible_mass(a))
LEdd = 1.26e31 * 4.3e6                                  # W (electron scattering, hydrogen); 1.26e38 erg/s per Msun
Pcol = 0.01 * LEdd * 0.10
B.update(SgrA_Erot_J=Erot, SgrA_Erot_over_Mc2=1 - K.irreducible_mass(a), LEdd_W=LEdd, collected_W=Pcol,
         typeII=Pcol / 1e26, kardashev=(np.log10(Pcol) - 6) / 10,
         spin_down_time_at_collected_power_yr=Erot / Pcol / yr,
         note_mixing="the explorer's collected power is an accretion-luminosity scenario; it neither draws on nor is bounded by Erot")
Tstar = lambda Sr, mg, eps=0.9: (3 * Sr / (eps * mg * sig)) ** 0.25
B["Tstar_range_NEON_sweep_K"] = [Tstar(0.1, 10.0), Tstar(10.0, 1e-4)]
B["Tstar_300_1000K_requires_mg_over_Sr"] = [3 / (0.9 * sig * 1000 ** 4), 3 / (0.9 * sig * 300 ** 4)]   # kg/W per (kg/m^2)
out["B"] = B

# ---------------- C anchoring
Cc = {}
for lab, Mk, d in [("Sun@1AU", Msun, AU), ("SgrA*@1pc", MS, pc), ("SgrA*@1e3rg", MS, 1e3 * G * MS / c ** 2),
                   ("M87*@1pc", M87, pc), ("M87*@1kpc", M87, 1e3 * pc), ("M87*@1e3rg", M87, 1e3 * G * M87 / c ** 2)]:
    Cc[lab] = dict(kg_per_W_intercepted=d ** 2 / (c * G * Mk), d_over_rg=d / (G * Mk / c ** 2))
Cc["formula"] = "m/P_int = eta_mom d^2/(c G M) = eta_mom x^2 G M / c^5 at d = x r_g"
Cc["equal_to_Sun_at_1AU_requires_d"] = "d = 1 AU * sqrt(M/Msun): Sgr A* 2.07e3 AU (0.0101 pc); M87* 8.1e4 AU (0.39 pc)"
Cc["M87_jet_power_literature_W"] = "1e36-1e37 (kinetic, order of magnitude; not audited)"
for lab, Mk in [("SgrA*", MS), ("M87*", M87)]:
    Cc[f"{lab}_d_equal_Sun1AU_pc"] = AU * np.sqrt(Mk / Msun) / pc
out["C"] = Cc

# ---------------- D Kerr-powered r=3 node vs stellar baseline (mass per W of distant-clock useful power)
r3 = 3.0; Gam3 = K.clock_rate_circular(r3, a)
def node_mass(mg, Sr, T, Gam_, eps=0.9):
    # hardware rated for P_loc = P/Gam; radiator rejects P_loc at T (one-sided, ambient negligible)
    return (mg + Sr / (eps * sig * T ** 4)) / Gam_
grid = {}
for mg_star in [1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0]:
    for Sr in [0.1, 1.0, 10.0]:
        T = Tstar(Sr, mg_star)
        M_star = node_mass(mg_star, Sr, T, 1.0)
        # break-even BH power-system specific mass: node_mass(mg_bh, Sr, T, Gam3) = M_star
        mg_bh_break = M_star * Gam3 - Sr / (0.9 * sig * T ** 4)
        grid[f"{mg_star:g}|{Sr:g}"] = dict(T_star=T, mass_per_W_star=M_star, mg_BH_breakeven=mg_bh_break,
                                          ratio_required=mg_bh_break / mg_star)
out["D"] = dict(Gamma_r3=Gam3, inv_Gamma_r3=1 / Gam3, grid=grid,
                rule="A Kerr-powered node at r = 3 r_g beats the stellar node at matched distant-clock power only if its power "
                     "system is lighter per local watt by more than the factor Gamma(3) = %.3f, after the radiator term" % Gam3)

# ---------------- E leverage toy
wH = K.horizon_angular_velocity(a)              # in c / r_g
kappa = 0.05
Lam_per_tg = kappa * wH ** 2 / (4 * np.pi) / (32 / (24 * np.pi ** 2))   # Lambda per (c tau / r_g)
E = dict(omega_H=wH, kappa=kappa, Lambda_per_tg=Lam_per_tg, tau_for_Lambda_1_tg=1 / Lam_per_tg,
         tg_SgrA_s=G * MS / c ** 3, tg_M87_s=G * M87 / c ** 3,
         MAD_efficiency_phi50=kappa / (4 * np.pi) * 50 ** 2 * wH ** 2,
         caveats="flux must be advected by accretion; MAD saturation (phi ~ 50) caps authority; energy to assemble the flux "
                 "is a lower bound on control cost; dissipation, reconnection and delays not modelled")
out["E"] = E

# ---------------- F cascade bound
eI = K.circular_E_L(ri, a)[0]
F = dict(max_fraction_disposal_at_ISCO=1 - eI, Schwarzschild_ISCO=1 - np.sqrt(8 / 9),
         statement="sum over stages of extracted Killing energy <= m c^2 (1 - E_final); feedstock removed from the stream reduces m; "
                   "momentum exchange only moves energy and angular momentum between stages; heat disposed into the hole is not also work")
out["F"] = F
json.dump(out, open(os.path.join(ROOT, "DATA", "E24_h17_h21_bounds.json"), "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
