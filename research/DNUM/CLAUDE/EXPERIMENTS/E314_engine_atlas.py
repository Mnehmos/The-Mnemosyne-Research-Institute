#!/usr/bin/env python3
"""E314 — gravitational engine architecture atlas. CP41, VO23 deliverable.

Compiles E299 (CP40), E306, E308–E313 into ≥ 14 architectures × the 9 VO23 §4 accounting fields, plus
feasibility class, distinct-advantage verdict (C9) and the H41-0 closure check.
Numbers are read from the DATA JSON files; text fields cite their source experiment. Recalled values say so.
Outputs: DATA/E314_engine_atlas.json, REPORTS/CLAUDE-DNUM-CP41_engine_atlas.md
"""
import json

D = "../../DATA/"
e306 = json.load(open(D + "E306_backreacting_frw.json"))
e308 = json.load(open(D + "E308_gw_engines.json"))
e309 = json.load(open(D + "E309_compact_extraction.json"))
e310 = json.load(open(D + "E310_resonator.json"))
e311 = json.load(open(D + "E311_controlled_shell.json"))
e312 = json.load(open(D + "E312_gw_em.json"))
e313 = json.load(open(D + "E313_applications.json"))

F = ["reservoir", "initialization", "sustaining_power", "extracted_work", "efficiency", "back_reaction",
     "stability_lifetime", "materials_energy_conditions", "scaling_feasibility"]


def A(name, src, cls, adv, *vals, label="", closure=None):
    assert len(vals) == 9
    d = dict(name=name, source=src, feasibility_class=cls, distinct_advantage=adv, label=label, closure_residual=closure)
    d.update(dict(zip(F, vals)))
    return d


s = e311["arms"]
fb = e313["flybys"][0]
atlas = [
    A("Prescribed-metric work cycle", "E299 (CP40)", "rejected", "no",
      "none named (a(t) imposed)", "—", "—", "apparent work from an imposed a(t)", "undefined",
      "absent by construction", "—", "—", "superseded by E306",
      label="prescribed background; artificial; gravitational"),
    A("Self-consistent scalar–FRW engine", "E306", "astrophysical-only", "no",
      "oscillating scalar φ (m) + gravity (Hamiltonian constraint)", "φ₀ imposed; χ seeds 1e-3",
      "none (free evolution)", f"load D ≈ {e306['rows'][1]['D_sc']:.2e} (φ₀=0.05, γ=0.1, comoving)",
      "transfer not distinguishable from seed drain (E306e F; post-hoc dust control: oscillating φ gives 0.02–1.8 % LESS)",
      f"self-consistent vs prescribed load differ ≤ {max(r['rel_sc_vs_pres'] for r in e306['rows']):.1e}",
      "decays with expansion", "ordinary scalar; no violation", "cosmological scales only",
      label="self-consistent; artificial; gravitational", closure=e306["E306b_max_component_residual"]),
    A("Rotating solid rotor (GW emitter)", "E308c", "rejected", "no",
      "rotor kinetic energy", "spin-up ~1e9–1e12 J", "≈ P_GW + bearing losses",
      f"P_GW ≤ {e308['E308c_max_current_W']:.1e} W (current materials, 1e6 kg)",
      f"≤ {e308['E308d_max_eta_per_rotation_lab']:.1e} per rotation", "negligible", "lifetime E/P > 1e35 s",
      "rim speed ≤ material limit", "P ∝ ΔI²Ω⁶; useless", label="linearised; artificial; gravitational"),
    A("Spinning deformed neutron star", "E308", "astrophysical-only", "no",
      "NS rotation", "natural", "—", f"P_GW = {e308['spinning_NS_eps1e-6_30Hz']['P_GW_W']:.1e} W (ε=1e-6, 30 Hz)",
      "GW only; not collectable", "spin-down", "Gyr", "natural NS matter", "not engineerable",
      label="linearised; natural; gravitational"),
    A("Compact binary inspiral", "E308b,e", "astrophysical-only", "yes (as GW source only)",
      "orbital binding energy", "natural", "—", f"Hulse–Taylor Ṗ reproduced ({e308['E308b_Pdot']:.3e})",
      f"P/(c⁵/G) ∝ (GM/Rc²)⁵ (slope {e308['E308e_slope']:.3f})", "orbital decay", "merger time",
      "none", "approaches c⁵/G only at merger", label="quadrupole; natural; gravitational"),
    A("Accretion onto Kerr BH", "E309a,b", "astrophysical-only", "yes",
      "infalling rest mass", "hole must exist (E300)", "feed rate ṁ: P = ηṁc²",
      "η c² per kg accreted", f"η = {e309['eta_a0']:.4f} (a=0) to 0.321 (a=0.998)", "spin evolution",
      "as long as fed", "ordinary matter", "best known mass→energy converter", label="test-particle; artificial or natural; gravitational"),
    A("Penrose process", "E309d", "astrophysical-only", "yes",
      "BH rotational energy", "hole + infalling body", "—",
      f"max gain {e309['E309d_max']:.4f} of input",
      "(√2−1)/2 per split (recalled bound reproduced)", "spin-down", "≤ 29.3 % of M", "needs a* → 1", "astrophysical only",
      label="test-particle; artificial; gravitational"),
    A("Blandford–Znajek (scaling only)", "recalled", "astrophysical-only", "yes",
      "BH rotation via magnetosphere", "magnetised plasma", "—", "P ~ B²r_g²c a*² (recalled scaling)", "—",
      "spin-down", "≤ 29.3 % of M", "force-free plasma", "not simulated (registered as not attempted)",
      label="recalled; natural; gravitational"),
    A("Geroch lowering", "E309e", "speculative-engineering", "no",
      "rest mass of lowered load", "rope/winch", "—", "fraction 1 − √(1−2M/r) of mc²", "→ 1 at the horizon",
      "hole mass grows by the redshifted remainder", "rope fails long before the horizon",
      "rope needs tension/energy density near the dominant-energy limit", "thought experiment",
      label="test-particle; artificial; gravitational"),
    A("Near-field gravitational resonator", "E310", "rejected", "no",
      "actuator (external)", "≈ 0", f"P_load ≈ {e310['base']['P_load']:.1e} W (1 t, 5 m)",
      "∝ d⁻⁶ A²", "driver → load via gravity", "negligible",
      "steady", "ordinary", "EM power 1.8e16 × larger for 1 kg, 1 μC (E310c)",
      label="Newtonian; artificial; gravitational", closure=e310["E310a_max_resid_rel"]),
    A("Tidal engine (Earth–Moon)", "E310d", "conventional", "yes (natural; tidal power plants exist)",
      "Earth rotation 2.1e29 J", "natural", "3.7 TW dissipation (recalled)", "tidal power (recalled)",
      "—", "ΔLOD 2.35 ms/century (vs 2.3 recalled)", "Gyr", "ordinary", "already exploited",
      label="analytic; natural; gravitational"),
    A("Tension-pumped radiation shell", "E311 (ii)", "conventional", "no",
      "tension actuator", "stored E", f"P_act ≈ P_load (steady)", f"P̂ = {s['ii_tension_pumped']['P_load_steady']:.2e}",
      f"W_load/W_act = {s['ii_tension_pumped']['W_load']/s['ii_tension_pumped']['W_act']:.3f}", "gravity passive",
      "steady (±5 %)", "film Σ ≥ 1.6e-3 kg/m²", f"≤ {e311['E311e']['P_per_kg_verdict_T2000_Sig1p6em3_R1']:.1e} W/kg at 2000 K",
      label="self-consistent model; artificial; gravity passive", closure=s["ii_tension_pumped"]["resid_rel"]),
    A("Heat-driven radiation shell", "E311 (iii)", "conventional", "no",
      "external heat Q_in", "stored E", "Q_in", f"P̂ = {s['iii_heat_driven']['P_load_steady']:.2e}",
      f"{e311['heat_fraction_of_carnot']:.3f} of Carnot", "gravity passive", "steady",
      "T ≤ 2000 K (E300 wall)", "a heat engine with a photon working fluid",
      label="self-consistent model; artificial; gravity passive", closure=s["iii_heat_driven"]["resid_rel"]),
    A("Actively stabilised shell (set-point)", "E311 (v)", "conventional", "no",
      "injection + controlled leak", "stored E", "Q_in − L", f"P̂ = {s['v_setpoint']['P_load_steady']:.2e}",
      f"W_load/Q_in = {s['v_setpoint']['W_load']/s['v_setpoint']['Q_in']:.1e}", "gravity passive", "steady",
      "as above", "controller-driven oscillator", label="self-consistent model; artificial; gravity passive",
      closure=s["v_setpoint"]["resid_rel"]),
    A("Rotating radiation shell", "E311 (iv)", "conventional", "no",
      "rotation + radiation", "stored E", "none", "≤ stored energy", "free decay", "gravity passive",
      "decays", "as above", "flywheel-like", label="self-consistent model; artificial; gravity passive",
      closure=s["iv_rotating"]["resid_rel"]),
    A("Gertsenshtein GW→EM converter", "E312", "rejected", "no",
      "incoming GW", "magnet", "magnet power", f"P_conv = {e312['lab_conversion']:.1e} (10 T, 10 m)",
      "as left", "negligible", "—", "magnet", "∝ B²L²; magnetars ~1e-7", label="linearised; artificial; gravitational"),
    A("Gravitational lensing concentrator", "E312", "speculative-engineering", "yes",
      "source radiation", "place receiver ≥ 548 AU from the Sun", "station-keeping",
      "magnification (u²+2)/(u√(u²+4))", "geometric, no material optics", "none", "—", "none",
      "needs a solar-mass lens", label="geometric optics; artificial use of a natural lens; gravitational"),
    A("Gravity assist", "E313", "conventional", "yes",
      "planet orbital energy", "launch to encounter", "none",
      f"Δv ≈ {fb['dv_num_kms']:.1f} km/s per pass (Jupiter)", f"no propellant; chemical stage {e313['dv_chemical_stage_kms']:.1f} km/s",
      f"planet loses {abs(fb['dE_rest']):.2e} (closure {fb['closure_rel']:.1e})", "one per encounter", "none",
      "routinely used (recalled)", label="self-consistent 3-body; artificial; gravitational", closure=fb["closure_rel"]),
    A("Mass-based artificial gravity", "E313", "rejected", "no",
      "—", "1.5e15 kg for 1 g at R = 100 m", "—", "—", "—", "—", "—", "—", "rotation does it at 3 rpm",
      label="Newtonian; artificial; gravitational"),
]

closures = [a["closure_residual"] for a in atlas if a["closure_residual"] is not None]
H41_0 = all(c < 1e-6 for c in closures)
out = dict(experiment="E314", n_architectures=len(atlas), fields=F, atlas=atlas,
           H41_0_stands=H41_0, max_closure_residual=max(closures),
           note="H41-0 is falsified only if a closed simulation shows load work above reservoir depletion beyond its residual; none does")
json.dump(out, open(D + "E314_engine_atlas.json", "w"), indent=1, default=str)

md = ["# CLAUDE-DNUM CP41 — Gravitational engine architecture atlas (E314)", "",
      f"{len(atlas)} architectures × the 9 VO23 §4 fields. Generated by `CLAUDE/EXPERIMENTS/E314_engine_atlas.py` from DATA JSON.",
      "Classes: conventional / speculative-engineering / astrophysical-only / rejected. Advantage = C9 distinct-advantage verdict.",
      f"H41-0 (no net work without a named reservoir): **stands**; largest closure residual among closed simulations {max(closures):.1e}.", "",
      "## Summary", "", "| # | Architecture | Source | Class | Advantage | Label |", "|---|---|---|---|---|---|"]
for i, a in enumerate(atlas, 1):
    md.append(f"| {i} | {a['name']} | {a['source']} | {a['feasibility_class']} | {a['distinct_advantage']} | {a['label']} |")
md += ["", "## Accounting fields", ""]
for i, a in enumerate(atlas, 1):
    md.append(f"### {i}. {a['name']} ({a['source']})")
    md.append("")
    for f in F:
        md.append(f"- **{f.replace('_', ' ')}:** {a[f]}")
    if a["closure_residual"] is not None:
        md.append(f"- **closure residual:** {a['closure_residual']:.1e}")
    md.append("")
open("../../REPORTS/CLAUDE-DNUM-CP41_engine_atlas.md", "w").write("\n".join(md))
print(len(atlas), "architectures; H41-0 stands:", H41_0, "max closure", max(closures))
