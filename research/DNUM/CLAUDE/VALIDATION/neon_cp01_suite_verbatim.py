"""
NEON-DNUM Checkpoint 01 — Analytical & Dynamical Verification Suite
Status: UNEXECUTED — Prepared for Claude Code computational verification.
Verifies:
  1. Kerr prograde ISCO radius, orbital clock rate (d_tau/dt), and vacuum polar exclusion.
  2. Étendue-limited aperture entropy throughput & Ultramassive BH critical mass theorem.
  3. Relativistic Compton amplification factor breaking cold-infall containment.
  4. Dual-loop 0.5 AU autonomous thermal demonstrator compound-fault ODE integration.
"""

import numpy as np
from scipy.integrate import solve_ivp

# --- 1. EXACT KERR GEOMETRY & BLIND ZONES ---
def verify_kerr_isco(a_star=0.998):
    z1 = 1.0 + (1.0 - a_star**2)**(1.0/3.0) * ((1.0 + a_star)**(1.0/3.0) + (1.0 - a_star)**(1.0/3.0))
    z2 = np.sqrt(3.0 * a_star**2 + z1**2)
    r_isco = 3.0 + z2 - np.sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2))
    # Proper-to-distant clock rate d_tau / dt for circular equatorial prograde orbit
    num = np.sqrt(r_isco) * np.sqrt(r_isco**2 - 3.0 * r_isco + 2.0 * a_star * np.sqrt(r_isco))
    den = r_isco**1.5 + a_star
    clock_rate = num / den
    return r_isco, clock_rate

# --- 2. APERTURE ÉTENDUE & UMBH CRITICAL MASS ---
def verify_aperture_scaling(Q_cold_target=1e26, T_c=300.0, T_rad=300.0, psi_deg=14.0, eps=0.9, eta_hp=0.75):
    sigma_sb = 5.670374419e-8
    G = 6.67430e-11
    c = 2.99792458e8
    M_sun = 1.98847e30
    
    sin2_psi = np.sin(np.radians(psi_deg))**2
    pump_factor = 1.0 + (1.0 / eta_hp) * max(0.0, (T_rad / T_c - 1.0))
    flux_cap = eps * sigma_sb * (T_rad**4) * sin2_psi / pump_factor
    
    # Available area A_avail = 2 * pi * r_g^2 (for dimensionless geometric factor G*delta = 1)
    A_req = Q_cold_target / flux_cap
    r_g_crit = np.sqrt(A_req / (2.0 * np.pi))
    M_crit_solar = (r_g_crit * c**2 / G) / M_sun
    
    masses = {"Sgr A*": 4e6, "M87*": 6.5e9, "Phoenix UMBH": 1e11}
    capacities = {}
    for name, m_sol in masses.items():
        r_g = G * (m_sol * M_sun) / c**2
        A_avail = 2.0 * np.pi * r_g**2
        capacities[name] = A_avail * flux_cap
    return flux_cap, M_crit_solar, capacities

# --- 3. RELATIVISTIC COMPTONIZATION FALSIFICATION CHECK ---
def verify_compton_break(T_e_kelvin=5e10, tau_es=1e-4, f_cold_escape=1.505e-10):
    k_B = 1.380649e-23
    m_e = 9.1093837e-31
    c = 2.99792458e8
    theta_e = (k_B * T_e_kelvin) / (m_e * c**2)
    amp_factor = 1.0 + 4.0 * theta_e + 16.0 * theta_e**2
    # Approximate energy-weighted escape boost when scattered fraction experiences single hot scattering
    y_rel = max(tau_es, tau_es**2) * (4.0 * theta_e + 16.0 * theta_e**2)
    effective_escape = f_cold_escape * (1.0 + y_rel / tau_es)
    return theta_e, amp_factor, effective_escape

# --- 4. 0.5 AU DUAL-LOOP COMPOUND THERMAL FAULT SIMULATION ---
def simulate_05au_fault(guard_mode=True):
    # Lumped-node thermal model (Electronics node T_e, Radiator node T_r)
    C_e = 1.8e6   # J/K electronics thermal capacitance
    C_r = 1.2e6   # J/K radiator thermal capacitance
    P_nom = 1.0e6 # 1 MW nominal compute dissipation
    A_r = 1447.0  # m^2 radiator area at 0.5 AU
    sigma_sb = 5.670374419e-8
    S_05au = 1361.0 * 4.0 # 5444 W/m^2 solar flux at 0.5 AU
    alpha_sun = 0.15      # solar absorptivity
    
    def rhs(t, y):
        T_e, T_r = y
        in_fault = (3600.0 <= t <= 4500.0) # 15-min fault starting at t=60 min
        if in_fault:
            # Compound fault: pump A fails (50% conductance), contact degrades, 40% solar projection, lower emissivity
            if guard_mode and t >= 3630.0: # 30 s autonomous response
                P_elec = 0.72 * P_nom        # autonomous load shed
                G_link = 2.2e4               # backup pump boost (W/K)
            else:
                P_elec = P_nom
                G_link = 1.4e4               # degraded conductance (W/K)
            eps_r = 0.78
            Q_solar = 0.40 * alpha_sun * S_05au * A_r
        else:
            P_elec = P_nom
            G_link = 3.5e4
            eps_r = 0.90
            Q_solar = 0.02 * alpha_sun * S_05au * A_r # normal baffle leakage
            
        Q_transfer = G_link * (T_e - T_r)
        Q_rad = eps_r * sigma_sb * A_r * (T_r**4 - 3.0**4)
        dTe = (P_elec - Q_transfer) / C_e
        dTr = (Q_transfer + Q_solar - Q_rad) / C_r
        return [dTe, dTr]

    sol = solve_ivp(rhs, [0, 7200], [380.5, 351.9], max_step=1.0)
    peak_Te = np.max(sol.y[0])
    time_over_390 = np.sum(sol.y[0] > 390.0) # approx seconds with max_step=1.0
    return peak_Te, time_over_390

if __name__ == "__main__":
    r_isco, clock = verify_kerr_isco()
    flux, m_crit, caps = verify_aperture_scaling()
    theta_e, amp, f_hot = verify_compton_break()
    peak_no_guard, over_no_guard = simulate_05au_fault(guard_mode=False)
    peak_guard, over_guard = simulate_05au_fault(guard_mode=True)
    
    print(f"1. Kerr a*=0.998 ISCO: {r_isco:.6f} r_g | Clock rate: {clock:.6f}")
    print(f"2. 300 K Collimator Flux: {flux:.2f} W/m^2 | Critical Mass for 1e26 W: {m_crit:.2e} M_sun")
    for k, v in caps.items():
        print(f"   - {k} 300 K Capacity: {v:.2e} W")
    print(f"3. Hot Plasma (5e10 K): Theta_e={theta_e:.2f} | Single-Scatter Amp={amp:.1f}x | Escaping Killing Fraction~{f_hot:.2e}")
    print(f"4. 0.5 AU Fault Peak T_e: No Guard={peak_no_guard:.2f} K ({over_no_guard}s >390K) | 30s Guard={peak_guard:.2f} K ({over_guard}s >390K)")
