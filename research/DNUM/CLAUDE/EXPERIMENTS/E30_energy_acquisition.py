"""
CLAUDE-DNUM E30 — Directive 12 items 6 and 10: physically accessible energy per unit mass and power per unit mass for
stellar fusion, black-hole accretion, rotational extraction and neutron-star spin-down. Only exact or textbook closed
forms are computed; literature inputs are labelled 'lit' and NOT independently verified here.
No costs are invented; item 10 is answered with break-even ratios.
Output: DATA/E30_energy_acquisition.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, Msun, Lsun, yr = 6.67430e-11, 2.99792458e8, 1.98892e30, 3.828e26, 3.15576e7
sigT, mp, u_amu = 6.6524587e-29, 1.67262192e-27, 1.66053907e-27
out = dict(experiment="E30", python=platform.python_version(), numpy=np.__version__)

def r_isco(a):
    z1 = 1 + (1 - a*a)**(1/3)*((1 + a)**(1/3) + (1 - a)**(1/3)); z2 = np.sqrt(3*a*a + z1*z1)
    return 3 + z2 - np.sqrt((3 - z1)*(3 + z1 + 2*z2))
def E_circ(r, a):
    x = np.sqrt(r); return (x**3 - 2*x + a)/(x**1.5*np.sqrt(x**3 - 3*x + 2*a))
frot = lambda a: 1 - np.sqrt((1 + np.sqrt(1 - a*a))/2)
eta = {str(a): 1 - E_circ(r_isco(a), a) for a in [0.0, 0.5, 0.9, 0.998]}
fus_HHe = (4*1.00782503 - 4.00260325)/(4*1.00782503)
fus_HFe = (56*1.00782503 - 55.9349363)/(56*1.00782503)
LEdd_per_kg = 4*np.pi*G*c*mp/sigT
t_salp = sigT*c/(4*np.pi*G*mp)
I_ns, P_ns, M_ns = 1e38, 1.396e-3, 1.4                      # lit: I ~ 1e38 kg m^2; fastest known pulsar 716 Hz
E_ns = 0.5*I_ns*(2*np.pi/P_ns)**2
out["stocks_fraction_of_Mc2"] = {
    "fusion_H_to_He (exact, atomic masses)": fus_HHe, "fusion_H_to_Fe56 (exact)": fus_HFe,
    "Sun_main_sequence_output (lit: L_sun x 10 Gyr)": Lsun*1e10*yr/(Msun*c**2),
    "BH_rotational a=0.5/0.9/0.998/1": [frot(0.5), frot(0.9), frot(0.998), frot(1.0)],
    "NS_rotational_1.4Msun_P=1.396ms (lit I)": E_ns/(M_ns*Msun*c**2)}
out["per_unit_fuel"] = {"accretion_NT_eta": eta, "accretion_vs_H_He_fusion": {k: v/fus_HHe for k, v in eta.items()},
                        "Penrose_single_particle_max (PA, (sqrt2-1)/2)": (np.sqrt(2) - 1)/2}
out["power_per_kg_central_mass"] = {"Sun_W_per_kg": Lsun/Msun, "Eddington_W_per_kg (Thomson, H)": LEdd_per_kg,
                                    "Eddington_over_Sun": LEdd_per_kg/(Lsun/Msun)}
out["fuel_supply"] = {"Salpeter_time_yr_eta0.1": t_salp*0.1/0.9/yr, "Salpeter_time_yr_eta0.32": t_salp*eta["0.998"]/(1 - eta["0.998"])/yr,
                      "Mdot_Edd_per_Msun_Msun_per_yr_eta0.1": LEdd_per_kg*Msun/(0.1*c**2)/Msun*yr}
E87 = frot(0.9)*6.5e9*Msun*c**2
out["spin_down"] = {"M87_Erot_a0.9_J": E87, "t_spin_at_1e37W_yr (lit jet power ~1e37 W)": E87/1e37/yr,
                    "SgrA_Erot_a0.998_J": frot(0.998)*4.3e6*Msun*c**2}
out["breakeven"] = ("BH accretion infrastructure beats fusion-fed stellar infrastructure on energy per unit fuel by eta/0.0071 = "
                    f"{eta['0.0']/fus_HHe:.1f}x (a=0) to {eta['0.998']/fus_HHe:.1f}x (a=0.998). On power per unit central mass both are capped near "
                    f"Eddington ({LEdd_per_kg:.2f} W/kg); the Sun runs at {Lsun/Msun:.2e} W/kg. A BH system therefore wins if "
                    "(fuel delivered x eta) per unit infrastructure mass exceeds the stellar collector's L_star per unit infrastructure mass; "
                    "the binding constraints are fuel supply and collector access, not the hole.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E30_energy_acquisition.json"), "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
