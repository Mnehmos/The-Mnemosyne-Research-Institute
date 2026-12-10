"""
CLAUDE-DNUM E300 — radiative architectures: dimensional engineering requirements (CP40; registered in
CLAUDE/VALIDATION/CP40_preregistration.md, commit fc7c8f1, before this run). Constants: CODATA 2018 values as recalled
(exact SI-defined: c, h, k_B; σ_SB and a_rad derived; G recalled), solar/Earth values recalled. Not a hypothesis test.
Architectures: (1) planetary heat rejection, (2) directional orbital radiators, (3) black-hole horizon capture, (4) radiation
confinement in a supported shell (uses E296). Feasibility rule fixed in the pre-registration:
  conventional iff T ≤ 2000 K, tensile stress ≤ 5 GPa at a stated thickness, areal density ≥ 0.1 kg/m², no object outside industry.
Output: DATA/E300_radiative_architectures.json
"""
import json, os, math, sys, time
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
c = 299792458.0; h = 6.62607015e-34; hbar = h / (2 * math.pi); kB = 1.380649e-23; G = 6.67430e-11
sSB = 2 * math.pi**5 * kB**4 / (15 * h**3 * c**2); arad = 4 * sSB / c
Msun = 1.98847e30; Rearth = 6.371e6; S_sun = 1361.0; albedo = 0.30; Tcmb = 2.7255
Q = {"1 GW": 1e9, "1 TW": 1e12, "100 TW": 1e14}


def p_rad(T): return 4 * sSB * T**4 / (3 * c)


if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E300", constants=dict(c=c, hbar=hbar, kB=kB, G=G, sigma_SB=sSB, a_rad=arad))
    # checks
    princ = {300: 0.000002, 1000: 0.000252, 10000: 2.52, 100000: 25219}
    chk = {str(T): dict(ours=p_rad(T), principal=v, rel=abs(p_rad(T) / v - 1)) for T, v in princ.items()}
    out["check_pressure_table"] = chk
    out["check_pressure_pass"] = bool(all(r["rel"] < 0.01 for T, r in chk.items() if T != "300"))   # 300 K row printed to 1 s.f. by the principal
    out["check_pressure_300K_note"] = "principal gives 0.000002 Pa (1 s.f.); exact 2.04e-6 Pa"
    out["check_a_eq_4sigma_over_c"] = abs(arad - 4 * sSB / c) / arad
    TH = lambda M: hbar * c**3 / (8 * math.pi * G * M * kB)
    out["check_TH_sun"] = dict(T_H=TH(Msun), recalled=6.2e-8, rel=abs(TH(Msun) / 6.2e-8 - 1)); out["checks_pass"] = bool(out["check_pressure_pass"] and out["check_TH_sun"]["rel"] < 0.02)

    # (1) planetary heat rejection (zero-dimensional energy balance, no feedbacks; sensitivity λ ≈ 0.8 K per W/m², recalled, labelled)
    Pabs = S_sun * (1 - albedo) * math.pi * Rearth**2; Te = (Pabs / (4 * math.pi * Rearth**2 * sSB))**0.25
    p1 = {}
    for k, q in Q.items():
        forcing = q / (4 * math.pi * Rearth**2)
        p1[k] = dict(dT_eff_K=Te * q / (4 * Pabs), forcing_W_m2=forcing, dT_surface_with_lambda08_K=0.8 * forcing,
                     albedo_offset_needed=q / (S_sun / 4 * 4 * math.pi * Rearth**2), fraction_of_absorbed_solar=q / Pabs)
    out["A1_planet"] = dict(P_abs_W=Pabs, T_eff_K=Te, rows=p1, class_="conventional (heat is rejected by the planet's own 255 K emission; requirement is a reflectivity/albedo budget)")

    # (2) orbital radiators: net flux εσ(T⁴ − T_sink⁴), two-sided unless directional; ε = 0.9; areal density 1–5 kg/m² (recalled practice)
    p2 = {}
    for k, q in Q.items():
        for T in (300.0, 600.0, 1000.0, 1500.0):
            flux = 0.9 * sSB * (T**4 - Tcmb**4)
            A2 = q / (2 * flux); A1 = q / flux
            p2[f"{k}|{T:.0f}K"] = dict(area_two_sided_m2=A2, area_directional_m2=A1, mass_1_to_5_kg_m2=[A2 * 1, A2 * 5],
                                         directional_thrust_N=q / c, side_length_two_sided_km=math.sqrt(A2) / 1e3)
    out["A2_orbital"] = dict(rows=p2, note="directional (one-sided) emission costs 2× area and produces photon thrust Q/c (3.34 kN per TW) that must be cancelled or used",
                             class_="conventional for T ≤ 1500 K (area and mass scale linearly with Q)")

    # (3) black-hole horizon capture: capture cross-section 27πG²M²/c⁴ (geometric optics); radiance (étendue) limit: delivering Q into
    # area A_cap needs a source of at least T_min = (Q/(σ A_cap))^{1/4}; Hawking emission negligible iff T_H < T_cmb.
    Mmin = hbar * c**3 / (8 * math.pi * G * kB * Tcmb); p3 = {}
    for name, M in (("1e12 kg", 1e12), ("M_min(T_H=T_cmb)", Mmin), ("1e-6 M_sun", 1e-6 * Msun), ("1 M_sun", Msun), ("10 M_sun", 10 * Msun)):
        rs = 2 * G * M / c**2; Acap = 27 * math.pi * (G * M / c**2)**2
        rr = dict(M_kg=M, r_s_m=rs, A_capture_m2=Acap, T_H_K=TH(M), hawking_power_W=hbar * c**6 / (15360 * math.pi * G**2 * M**2))
        for k, q in Q.items(): rr[f"T_min_source_{k}"] = (q / (sSB * Acap))**0.25
        rr["accretion_mass_rate_kg_s_per_TW"] = 1e12 / c**2; p3[name] = rr
    out["A3_black_hole"] = dict(M_min_for_TH_below_CMB_kg=Mmin, rows=p3,
                                carnot_gain_vs_deep_space_at_300K=(Tcmb - TH(Msun)) / 300.0,
                                class_="speculative gravitational: needs a black hole (none within reach); the sink advantage over the 2.7 K sky is ≤ 0.9 % of Carnot efficiency at 300 K")

    # (4) radiation confinement in a supported shell: p = 4σT⁴/3c, wall stress pR/(2h), stored energy aT⁴V, absorbed flux εσT⁴ must be
    # rejected by the wall (limit 1e7 W/m², recalled order of the best steady heat-flux handling), leak lifetime 4R/(3εc) (E296g).
    p4 = {}
    for T in (1e3, 1e4, 3e4, 1e5):
        for R in (1.0, 100.0, 1e4):
            for eps in (1e-3, 1e-5):
                pr = p_rad(T); Erad = arad * T**4 * 4 / 3 * math.pi * R**3; absorbed = eps * sSB * T**4
                p4[f"T={T:.0e}|R={R:.0e}|eps={eps:.0e}"] = dict(p_Pa=pr, tension_N_m=pr * R / 2, stress_1cm_Pa=pr * R / (2 * 0.01), E_rad_J=Erad,
                                                                 absorbed_flux_W_m2=absorbed, leak_power_W=absorbed * 4 * math.pi * R**2,
                                                                 leak_lifetime_s=4 * R / (3 * eps * c), wall_cooling_feasible=bool(absorbed <= 1e7))
    Tmax = {f"{eps:.0e}": (1e7 / (eps * sSB))**0.25 for eps in (1e-3, 1e-5)}
    out["A4_shell"] = dict(rows=p4, T_max_cooling_limited_K=Tmax, p_at_T_max_Pa={k: p_rad(v) for k, v in Tmax.items()})
    # gravitational confinement / gravitating shell scale from E296 (dimensionless x = R√(Gρ/c⁴)): physical radius for a given radiation T
    e296 = json.load(open(os.path.join(ROOT, "DATA", "E296_gr_radiation_shell.json")))
    eng = e296["E296e_engineered"]; grav = []
    for T in (1e4, 1e5, 1e7):
        rho_geom = G * arad * T**4 / c**4                      # m^-2
        for r in eng:
            grav.append(dict(T_K=T, x=r["x"], R_m=r["x"] / math.sqrt(rho_geom), R_ly=r["x"] / math.sqrt(rho_geom) / 9.4607e15,
                             zero_tension_compactness=(r["zero_tension"] or {}).get("compact")))
    out["A4_gravitating_scale"] = grav
    # membrane equilibrium with compactness 0.01 (E296 lower branch): σ_b where 2M/R ≈ 0.01, then σ_phys = σ_b√(ρ c⁴/G)… report R
    low = [z for z in e296["family"] if z["compact"] < 0.3]
    zc = min(low, key=lambda z: abs(z["compact"] - 0.01))
    memb = []
    for T in (1e4, 1e5, 1e7):
        rho_geom = G * arad * T**4 / c**4; R = zc["R"] / math.sqrt(rho_geom); sig_geom = zc["sigma"] * math.sqrt(rho_geom)
        memb.append(dict(T_K=T, R_m=R, tension_N_m=sig_geom * c**4 / G, compactness=zc["compact"]))
    out["A4_membrane_compactness_0p01"] = memb
    out["A4_class"] = "conventional only as a weak (≤ kPa) radiation-pressure vessel with active wall cooling; gravitating radiation shells need light-year scales and are speculative"

    # feasibility table
    out["feasibility"] = [
        dict(arch="1 planetary heat rejection", requirement="albedo offset ≈ 5.7e-6 per TW (no feedbacks)", cls="conventional"),
        dict(arch="2 directional orbital radiators", requirement=f"two-sided area per TW: {p2['1 TW|1000K']['area_two_sided_m2']/1e6:.1f} km² at 1000 K, {p2['1 TW|300K']['area_two_sided_m2']/1e6:.0f} km² at 300 K; one-sided doubles it and gives 3.3 kN/TW thrust", cls="conventional"),
        dict(arch="3 black-hole horizon capture", requirement="M ≥ 4.5e22 kg for T_H < T_cmb; source ≥ T_min by radiance limit; a black hole", cls="speculative gravitational"),
        dict(arch="4 radiation-supported shell", requirement=f"T ≤ {Tmax['1e-05']:.2g} K at ε = 1e-5 (wall cooling 1e7 W/m²) ⇒ p ≤ {p_rad(Tmax['1e-05']):.2g} Pa; a membrane shell with 2M/R ≈ 0.01 at 1e5 K has R ≈ {memb[1]['R_m']/9.4607e15:.0f} ly", cls="speculative (gravitating); conventional only as weak vessel")]
    out["wall_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ROOT, "DATA", "E300_radiative_architectures.json"), "w"), indent=1)
    print(json.dumps({k: out[k] for k in ("check_pressure_table", "checks_pass", "check_TH_sun")}, indent=0))
    print("Mmin", Mmin, "Tmax", Tmax, out["A4_membrane_compactness_0p01"], flush=True)
    print({k: (round(v["T_min_source_1 TW"], 1), v["A_capture_m2"]) for k, v in p3.items()})
    print({k: v for k, v in p2.items() if "1 TW" in k})
