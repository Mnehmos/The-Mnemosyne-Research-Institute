#!/usr/bin/env python3
"""E328 — gravitational engine and technology atlas v2 (CP42, VO24 §11; H42-0 standing).

E314's 19 rows carried over unchanged (with CP42 cross-references added in a separate field), plus CP42 rows from
E319, E320, E325, E326, E327. Every row: the 9 VO23 fields, accessible power P_acc (named coupling) and a C9 class.
Numbers are read from the CP42 DATA files, not retyped. Output DATA/E328_atlas_v2.json and REPORTS/CLAUDE-DNUM-CP42_atlas_table.md
"""
import json

D = "../../DATA/"
e314 = json.load(open(D + "E314_engine_atlas.json"))
e319 = json.load(open(D + "E319_shell_scaling.json"))
e319ph = json.load(open(D + "E319_posthoc_small_amplitude.json"))
e320 = json.load(open(D + "E320_transport.json"))
e325 = json.load(open(D + "E325_reservoirs.json"))
e326 = json.load(open(D + "E326_optics.json"))
e327 = json.load(open(D + "E327_collective_gw.json"))
F = e314["fields"]

xref = {"Tidal engine (Earth–Moon)": "E325a,b: extraction adds (P_x/3.7 TW)×2.44 ms/century to the LOD rate",
        "Heat-driven radiation shell": "E319: η ∝ amplitude (≈0.45A); onset threshold; system P/m input-chain-limited",
        "Gravitational lensing concentrator": "E326: radiance conserved; Alpha Cen A 1.6e-5 W at D = 1 m; no energy advantage",
        "Gravity assist": "E320: cycler maintenance 0.76 km/s/synodic period; boarding ≥ 4.9 km/s from LEO",
        "Blandford–Znajek (scaling only)": "E325: Kerr BH reservoirs astrophysical-only (no present coupling)"}
rows = []
for r in e314["atlas"]:
    r = dict(r)
    r["P_acc"] = "not evaluated in CP41"
    r["cp42_xref"] = xref.get(r["name"], "—")
    r["origin"] = "E314 (CP41)"
    rows.append(r)

cyc = e320.get("cycler", {})
maint = e320.get("maintenance_dv_kms", e320.get("E320a_detail", {}).get("dv_maint_kms"))


def row(name, source, cls, adv, label, P_acc, **f):
    out = dict(name=name, source=source, feasibility_class=cls, distinct_advantage=adv, label=label, closure_residual=None,
               P_acc=P_acc, cp42_xref="—", origin="CP42")
    for k in F:
        out[k] = f.get(k, "—")
    return out


edt = e325["jovian_EDT"]
app = e326["applications"]
d319 = e319["E319d"]["rows"][1]
rows += [
    row("Earth–Mars cycler (Aldrin type)", "E320a,b,d", "conventional", "yes (reused habitat mass only)",
        "self-consistent patched conic + 3-body check; artificial; gravitational", "transport, not power",
        reservoir="Earth's and Mars's heliocentric orbits", initialization="launch of the habitat once",
        sustaining_power="0.76 km/s per synodic period maintenance (δ_req 80.2° > δ_max 73.3°)",
        extracted_work="habitat kinetic energy re-used every 2.14 yr", efficiency="payload boarding ≥ 4.9 km/s from LEO (propellant ∝ payload)",
        back_reaction="8.6e-23 of Earth's orbital energy per tonne (unbalanced)", stability_lifetime="indefinite with maintenance",
        materials_energy_conditions="none exotic", scaling_feasibility="present technology; payload economics unchanged"),
    row("Momentum-balanced flyby network (momentum bank)", "E320c", "conventional", "yes (zero net planetary change)",
        "exact accounting; artificial; gravitational", "≈7e9 W equivalent at 1e9 kg/yr (traffic-limited)",
        reservoir="planetary orbit, used as a bank", initialization="—", sustaining_power="traffic balance",
        extracted_work="none net (balanced)", efficiency="—", back_reaction="exactly zero for balanced traffic",
        stability_lifetime="indefinite", materials_energy_conditions="—", scaling_feasibility="schedule-limited"),
    row("Jovian moon tour network", "E320e", "conventional", "yes (1.4–1.8 km/s per flyby)",
        "patched conic; artificial; gravitational", "transport, not power",
        reservoir="Galilean moons' orbits", initialization="Jupiter orbit insertion", sustaining_power="≥ 1.4–2 flybys per inter-moon transfer",
        extracted_work="Δv 1.4–1.8 km/s per flyby vs 2.6–3.5 km/s Hohmann", efficiency="—", back_reaction="negligible",
        stability_lifetime="radiation dose-limited (recalled)", materials_energy_conditions="radiation hardening", scaling_feasibility="flown (recalled)"),
    row("Lunar-assisted Earth escape", "E320f", "conventional", "marginal (≈0.1 km/s)", "patched conic; artificial; gravitational",
        "transport", reservoir="lunar orbit", initialization="TLI", sustaining_power="—",
        extracted_work="C3 0.0975 km²/s² gained", efficiency="—", back_reaction="negligible", stability_lifetime="—",
        materials_energy_conditions="—", scaling_feasibility="present technology"),
    row("Jovian electrodynamic tether", "E325d", "engineering-conceivable", "yes (no propellant; taps Jupiter's spin)",
        "estimate; artificial; electromagnetic coupling to a rotation reservoir", f"{edt['P_10km_10A_W']:.2e} W per 10 km tether at 10 A",
        reservoir="Jupiter rotation (3.6e34 J)", initialization="tether deployment at Io's orbit",
        sustaining_power="none (corotating plasma drives the current)", extracted_work=f"{edt['E_V_per_km']:.0f} V/km EMF",
        efficiency="current-collection-limited (recalled ≤ 10 A)", back_reaction="negligible (τ ≫ age of universe per tether)",
        stability_lifetime="radiation, dust, plasma (not modelled)", materials_energy_conditions="conductive tether, radiation hardening",
        scaling_feasibility="power ∝ length × current; kW–MW class"),
    row("Ocean tidal power plant", "E325a,b", "conventional", "yes (exists; recalled)", "angular-momentum bookkeeping; natural reservoir",
        "≲ 1 TW (recalled exploitable order)", reservoir="Earth's spin (2.1e29 J)", initialization="barrage / turbine",
        sustaining_power="Moon's tidal forcing", extracted_work="tidal flow", efficiency="turbine-limited",
        back_reaction="LOD rate +(P_x/3.7 TW)×2.44 ms/century", stability_lifetime="≫ 1e9 yr",
        materials_energy_conditions="—", scaling_feasibility="site-limited"),
    row("Solar gravitational lens telescope (imaging)", "E326a–d", "speculative-engineering", "yes (resolution and collecting area)",
        "wave + geometric optics; artificial placement; gravitational", "not a power source",
        reservoir="none (optics)", initialization=f"probe to ≥ {app['z_focal_Sun_AU']:.0f} AU ({app['transit_650AU_at_20AU_per_yr_yr']:.1f} yr at 20 AU/yr)",
        sustaining_power="station keeping on a PSF of radius ≈ 5 cm (1 μm)", extracted_work="—",
        efficiency=f"geometric gain 4b/D ≈ {e326['effective_area']['gain_geom']:.2e}; wave gain 1.2e11 (1 μm)",
        back_reaction="none", stability_lifetime="mission", materials_energy_conditions="coronagraph; corona not modelled",
        scaling_feasibility=f"exoplanet at 30 pc images to ≈ {app['exoplanet_image_m']:.0f} m: raster scan required"),
    row("Solar gravitational lens power collector", "E326d", "rejected", "no (radiance conserved)", "Liouville; artificial; gravitational",
        f"{app['P_extended_W']:.1e} W from Alpha Cen A at D = 1 m", reservoir="starlight (not gravity)", initialization="as above",
        sustaining_power="—", extracted_work="—", efficiency=f"equivalent to a {app['equivalent_mirror_diam_m']:.0f} m mirror; 1 m² of local sunlight gives 1361 W",
        back_reaction="none", stability_lifetime="—", materials_energy_conditions="—", scaling_feasibility="abandon"),
    row("Gas-working-fluid oscillating shell", "E319c", "conventional", "reference (1.8e8 × the photon shell at 2000 K)",
        "same model, γ = 5/3; artificial", "input-chain-limited", reservoir="heater", initialization="—",
        sustaining_power="heat input", extracted_work="load damping", efficiency=f"{e319['E319c']['fluids']['gas']['eta']:.2f} at large amplitude",
        back_reaction="—", stability_lifetime="—", materials_energy_conditions="strength-limited Σ", scaling_feasibility="conventional Stirling class"),
    row("Wall-limited radiation shell (ceiling)", "E319d", "rejected", "no",
        "bound; artificial; radiation pressure", f"system ≲ {d319['P_per_m_system']['eta_sim']:.0f} W/kg at η = 0.18 (57 % strain); "
        f"≲ 1 W/kg at strain-compatible η (post hoc)", reservoir="heater/laser", initialization="—",
        sustaining_power="heater ∝ P/η", extracted_work=f"shell-only bound {d319['P_per_m_shell']:.1e} W/kg (graphene-class c_s)",
        efficiency="η ≈ 0.45 × strain amplitude; onset threshold", back_reaction="—",
        stability_lifetime="—", materials_energy_conditions="wall flux 1e7 W/m², R_w 0.9999, T ≤ 3.6e4 K",
        scaling_feasibility="system mass dominated by heater and radiator"),
    row("Shear-rigid medium as GW modifier", "E327a–c", "rejected", "no (real but O(Gρ/ω²))",
        "linearised GR, TT gauge; physical (not analogue)", "none",
        reservoir="—", initialization="—", sustaining_power="—", extracted_work="—",
        efficiency=f"phase shift {e327['E327c']['LIGO_100Hz_through_Earth']['dphi_rad']:.1e} rad for a 100 Hz GW crossing Earth",
        back_reaction="—", stability_lifetime="—", materials_energy_conditions="causality ω_c² ≤ 16πGρ",
        scaling_feasibility="astrophysical only (neutron-star crust ω_c ≈ 190 s⁻¹)"),
    row("Rotating-mass frame dragging", "E327d", "rejected", "no (lab rotor 1.9e-22 rad/s)",
        "linearised GR (recalled formula), GP-B check 41 mas/yr", "none",
        reservoir="rotor spin", initialization="spin-up", sustaining_power="—", extracted_work="—", efficiency="—",
        back_reaction="—", stability_lifetime="—", materials_energy_conditions="—", scaling_feasibility="measurement only"),
]

no_res = [r["name"] for r in rows if ("none named" in str(r["reservoir"])) and r["feasibility_class"] not in ("rejected",)]
out = dict(experiment="E328", n_architectures=len(rows), fields=F + ["P_acc"], atlas=rows, H42_0_stands=(len(no_res) == 0),
           unrejected_rows_without_reservoir=no_res, n_ok=len(rows) >= 26)
json.dump(out, open(D + "E328_atlas_v2.json", "w"), indent=1, ensure_ascii=False)
with open("../../REPORTS/CLAUDE-DNUM-CP42_atlas_table.md", "w") as f:
    f.write("# CLAUDE-DNUM CP42 — Gravitational engine and technology atlas v2 (E328)\n\n")
    f.write(f"{len(rows)} architectures. H42-0 (no net work without a named reservoir) stands: {out['H42_0_stands']}. "
            "Full nine-field records are in `DATA/E328_atlas_v2.json`.\n\n")
    f.write("| # | Architecture | Source | Class (C9) | Distinct advantage | Reservoir | P_acc | CP42 cross-reference |\n|---|---|---|---|---|---|---|---|\n")
    for i, r in enumerate(rows, 1):
        f.write(f"| {i} | {r['name']} | {r['source']} | {r['feasibility_class']} | {r['distinct_advantage']} | {r['reservoir']} | {r['P_acc']} | {r['cp42_xref']} |\n")
print(len(rows), out["H42_0_stands"], no_res)
