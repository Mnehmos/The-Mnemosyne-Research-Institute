"""
CLAUDE-DNUM dimensional / unit-conversion audit (Directive 04, item 2).

Every inherited headline number is recomputed here as a pint Quantity from SI constants, so
a wrong exponent or a missing conversion fails loudly. A dimensionally invalid expression raises
pint.DimensionalityError. TESTS/test_units.py pins the values.
Nothing here is fitted. Every input is a stated assumption of the claim being audited.
"""
import math
import pint

u = pint.UnitRegistry()
Q_ = u.Quantity

# ---- constants (CODATA 2018 / IAU 2015 nominal) ----------------------------------------------
G = Q_(6.67430e-11, "m^3 kg^-1 s^-2")
c = Q_(299792458.0, "m/s")
sigma_SB = Q_(5.670374419e-8, "W m^-2 K^-4")
k_B = Q_(1.380649e-23, "J/K")
h = Q_(6.62607015e-34, "J s")
m_p = Q_(1.67262192369e-27, "kg")
sigma_T = Q_(6.6524587321e-29, "m^2")
M_sun = Q_(1.98847e30, "kg")             # value used by the synthesis; IAU GM_sun/G = 1.98841e30
yr = Q_(365.25 * 86400.0, "s")           # Julian year, 31,557,600 s (the synthesis uses the same)
u.define("Msun = 1.98847e30 kg")
u.define("julian_year = 31557600 s")


def r_g(M):
    return (G * M / c ** 2).to("m")


def ballast(P=Q_(1e26, "W"), dh=Q_(1e6, "J/kg")):
    mdot = (P / dh).to("kg/s")
    return dict(mdot_kg_s=mdot, mdot_Msun_yr=mdot.to("Msun/julian_year"))


def eddington_mdot(M, eff=0.1):
    L = (4 * math.pi * G * M * m_p * c / sigma_T).to("W")
    return dict(L_edd=L, mdot=(L / (eff * c ** 2)).to("Msun/julian_year"))


def liouville_ceiling_schw(M, T, g2=1.0):
    """P_rest <= (sigma T^4/pi) g^2 G_inf with G_inf = 108 pi^2 r_g^2 (CLAUDE-DNUM CL-03)."""
    return (sigma_SB * T ** 4 / math.pi * g2 * 108 * math.pi ** 2 * r_g(M) ** 2).to("W")


def critical_mass_schw(P, T, M_ref=Q_(4e6, "Msun")):
    """Smallest M whose Schwarzschild Liouville ceiling at temperature T reaches P (ceiling scales as M^2)."""
    return (M_ref * (P / liouville_ceiling_schw(M_ref, T)) ** 0.5).to("Msun")


def temperature_for(P, M):
    return ((P / liouville_ceiling_schw(M, Q_(1.0, "K"))) ** 0.25).magnitude * u.K


def wien_peak_nu(T):
    return (2.821439372 * k_B * T / h).to("Hz")


def kardashev_power(K):
    """Sagan interpolation K = (log10 P[W] - 6)/10."""
    return Q_(10 ** (10 * K + 6), "W")


def audit():
    out = {}
    b = ballast()
    out["ballast_mdot_kg_s"] = b["mdot_kg_s"]
    out["ballast_Msun_per_yr"] = b["mdot_Msun_yr"]
    # the synthesis's claimed value, rebuilt with its own stated numbers: 1e20 * 31,557,600 / 1.98847e30
    out["synthesis_formula_evaluated"] = Q_(1e20 * 31557600 / 1.98847e30, "Msun/julian_year")
    hosts = {"SgrA*": 4e6, "M87*": 6.5e9, "1e11 Msun": 1e11}
    out["eddington"] = {}
    for k, m in hosts.items():
        e = eddington_mdot(Q_(m, "Msun"))
        out["eddington"][k] = dict(mdot_edd_Msun_yr=e["mdot"],
                                   ballast_over_edd=(b["mdot_Msun_yr"] / e["mdot"]).to("dimensionless"))
    out["ballast_over_SgrA_supply_1e-8"] = (b["mdot_Msun_yr"] / Q_(1e-8, "Msun/julian_year")).to("")
    # NEON CP02 "viable up to K ~ 2.6" for a 1e11 Msun host
    P26 = kardashev_power(2.6)
    out["K2.6_power_W"] = P26
    out["K2.6_ballast_over_edd_1e11"] = (ballast(P26)["mdot_Msun_yr"] / eddington_mdot(Q_(1e11, "Msun"))["mdot"]).to("")
    # Liouville ceilings and critical mass (CL-03)
    T300 = Q_(300.0, "K")
    out["ceiling_SgrA_300K_W"] = liouville_ceiling_schw(Q_(4e6, "Msun"), T300)
    out["ceiling_M87_300K_W"] = liouville_ceiling_schw(Q_(6.5e9, "Msun"), T300)
    out["Mcrit_1e26W_300K_Msun"] = critical_mass_schw(Q_(1e26, "W"), T300)
    out["T_needed_SgrA_1e26W_K"] = temperature_for(Q_(1e26, "W"), Q_(4e6, "Msun"))
    # NEON CP01 theorem-1 arithmetic: F_cap = eps sigma T^4 sin^2 14deg, A = 2 pi r_g^2
    Fcap = (0.9 * sigma_SB * T300 ** 4 * math.sin(math.radians(14)) ** 2).to("W/m^2")
    cap_sgr = (Fcap * 2 * math.pi * r_g(Q_(4e6, "Msun")) ** 2).to("W")
    out["neon_cp01_Fcap_W_m2"] = Fcap
    out["neon_cp01_capacity_SgrA_W"] = cap_sgr
    out["neon_cp01_Mcrit_Msun"] = (Q_(4e6, "Msun") * (Q_(1e26, "W") / cap_sgr) ** 0.5).to("Msun")
    # observable arithmetic (NEON CP02 sec. 5)
    nu = wien_peak_nu(T300)
    out["wien_peak_300K_Hz"] = nu
    out["wien_peak_300K_eV"] = (h * nu).to("eV")
    out["mean_gain_times_peak_eV"] = (1140.0 * h * nu).to("eV")
    out["escaping_power_rain_W"] = (1.18e-9 * Q_(1e26, "W")).to("W")
    # 0.5 AU thermal arithmetic (NEON CP02 sec. 6)
    S = Q_(4 * 1361.0, "W/m^2"); A_r = Q_(1447.0, "m^2")
    out["Qsol0_W"] = (0.02 * 0.15 * S * A_r).to("W")
    out["Qsol_fault_W"] = (0.40 * 0.15 * S * A_r).to("W")
    Tr0 = (((Q_(1e6, "W") + out["Qsol0_W"]) / (0.90 * sigma_SB * A_r)) ** 0.25).to("K")
    out["Tr0_K"] = Tr0
    out["Te0_K"] = (Tr0 + Q_(1e6, "W") / Q_(3.5e4, "W/K")).to("K")
    out["Tr_eq_fault_60pct_K"] = (((0.6 * Q_(1e6, "W") + out["Qsol_fault_W"]) / (0.78 * sigma_SB * A_r)) ** 0.25).to("K")
    return out


def as_floats(d):
    if isinstance(d, dict):
        return {k: as_floats(v) for k, v in d.items()}
    if hasattr(d, "magnitude"):
        return dict(value=float(d.magnitude), unit=str(d.units))
    return d
