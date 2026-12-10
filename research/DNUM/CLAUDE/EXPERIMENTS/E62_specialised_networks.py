"""
CLAUDE-DNUM E62 — Directive 18 item 4: do specialised gravitational industrial networks (energy-producing high-spin holes,
entropy-receiving holes, radiators elsewhere) beat a single hole doing both, or conventional infrastructure?

Inputs: E53 coupled ledger (η_c = 0.48 thermal; direct spin route η = 0.7), E61 penalty and etendue cap, E54 radiation floors.
Questions computed:
 Q1 Reservoir drawdown over T when waste heat Q goes (a) to space, (b) into the producing hole isotropically (penalty factor
    from E61: −10.53 per J at a = 0.998), (c) into a separate sink hole. Fraction of the rotational reservoir used.
 Q2 Sink capacity: heat into any hole is capped at σ T_r⁴ A_cap; above it heat must be pumped to T_min (Carnot work
    Q (T_min/T_r − 1)). Compare with simply running space radiators at T_min (same area A = Q/(σ T_min⁴)).
 Q3 Hostile (hot-sky) environments: radiator area in a background T_env (E54 floors: 4 K local, 10.8 K CMZ, 59 K central pc,
    and a bright-AGN sky) vs a radiator that sees only the hole (T_sky ≈ 0) — the only regime where a sink hole is a cold
    sky that space cannot provide.
 Q4 Power links between nodes: diffraction-limited beaming efficiency η = 1 − exp(−(π D_t D_r/(4 λ d))²) (Goubau, recalled)
    for d = 1 AU – 1 pc; aperture needed for η = 0.9.
 Q5 Hole evolution: mass/spin change from accretion fuel and from extraction over 1 Gyr.
Output: DATA/E62_specialised_networks.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E62", python=platform.python_version())
G, c, Msun, sig, yr, AU, pc = 6.674e-11, 2.998e8, 1.989e30, 5.670374e-8, 3.156e7, 1.496e11, 3.0857e16
e61 = json.load(open(os.path.join(ROOT, "DATA", "E61_energy_ledger_reconciliation.json")))
pen = e61["C_penalty"]["a=0.998"]["l0_isotropic_or_polar"]            # -10.53
rot_frac = 1 - np.sqrt((1 + np.sqrt(1 - 0.998**2)) / 2)               # 1 - M_irr/M at a = 0.998
T = 1e9 * yr; eta_dir = 0.7

Q1 = {}
for Mname, M in [("10 Msun", 10), ("4e6 Msun", 4e6)]:
    Erot = rot_frac * M * Msun * c**2
    for Pu in [1e26, 1e28, 1e30, 1e32]:
        Pp = Pu / eta_dir; Q = Pp           # local consumption: all primary power ends as heat
        Q1[f"{Mname}|Pu={Pu:g}"] = dict(
            space=Pp * T / Erot, same_hole=(Pp - pen * Q) * T / Erot, separate_sink=Pp * T / Erot,
            lifetime_gain_from_separation=(Pp - pen * Q) / Pp)
out["Q1_reservoir_fraction_used_1Gyr"] = Q1
out["Q1_note"] = "Values > 1 mean the reservoir is exhausted within 1 Gyr. Separation matters only where the reservoir binds."

Q2 = {}
for Mname, M in [("10 Msun", 10), ("4e6 Msun", 4e6), ("1e10 Msun", 1e10)]:
    rg = G * M * Msun / c**2; Acap = 27 * np.pi * rg**2
    for Q in [1e26, 1e30]:
        Tmin = (Q / (sig * Acap))**0.25; Tr = 300.0
        pump = max(Tmin / Tr - 1, 0)
        Q2[f"{Mname}|Q={Q:g}"] = dict(T_min_K=Tmin, pump_work_over_Q_from_300K=pump,
            space_radiator_area_at_Tmin=Q / (sig * (Tmin**4 - 2.7255**4)), hole_capture_area=Acap)
out["Q2_sink_capacity"] = Q2
out["Q2_note"] = ("A radiator at T_min ≫ 3 K rejects the same Q into empty space with the same area Q/σT_min⁴: in a cold "
                  "environment the hole adds nothing as a sink beyond being a 0 K patch of sky.")

Q3 = {}
for env, Tenv in [("local ISRF", 4.04), ("CMZ", 10.84), ("central parsec", 59.3), ("bright AGN sky (assumed 300 K)", 300.0)]:
    for Tr in [30.0, 100.0, 300.0]:
        if Tr <= Tenv: Q3[f"{env}|Tr={Tr:g}"] = dict(space_area_per_W=None, hole_sky_area_per_W=1 / (sig * Tr**4), note="space impossible")
        else: Q3[f"{env}|Tr={Tr:g}"] = dict(space_area_per_W=1 / (sig * (Tr**4 - Tenv**4)), hole_sky_area_per_W=1 / (sig * Tr**4),
                                           advantage=(Tr**4) / (Tr**4 - Tenv**4))
out["Q3_hot_sky"] = Q3

Q4 = {}
for lam in [1e-6, 1e-3]:
    for dname, d in [("1 AU", AU), ("1000 AU", 1e3 * AU), ("1 pc", pc)]:
        # equal apertures D for eta = 0.9: (pi D^2/(4 lam d))^2 = ln 10
        D90 = np.sqrt(4 * lam * d * np.sqrt(np.log(10)) / np.pi)
        Q4[f"lambda={lam:g}|d={dname}"] = dict(D_for_90pct_m=D90)
out["Q4_power_links"] = Q4

Q5 = {}
fuel_kg_1e26 = e61["A_E53_correction"]["fuel_escaping_Mearth"] * 5.972e24
for Mname, M in [("10 Msun", 10), ("4e6 Msun", 4e6)]:
    Q5[Mname] = dict(accreted_fraction_of_M_per_1e26W_Gyr=fuel_kg_1e26 * (1 - 0.3042) / (M * Msun))
out["Q5_hole_evolution"] = Q5
out["verdict"] = {
    "separation of extraction and entropy disposal": "a fixed factor 1 + 10.5 = 11.5 in reservoir lifetime at a = 0.998 (isotropic heat), but it matters only where the reservoir binds: for 10 Msun over 1 Gyr at P_u ~ 1e30 W (same-hole drawdown 107 %, separated 9 %); never for SMBH producers (< 3e-4 even at 1e32 W)",
    "hole as entropy sink": "capped by etendue (σT⁴·27πM²); in cold space equivalent to radiators at the same temperature; real advantage only under a hot sky (Galactic centre, AGN)",
    "geometry vs total cost": "specialisation reorganises where costs fall (reservoir, radiator area, pumping work) but in cold environments does not reduce radiator area or entropy production",
}
json.dump(out, open(os.path.join(ROOT, "DATA", "E62_specialised_networks.json"), "w"), indent=1, default=float)
for k, v in Q1.items(): print(k, {q: f"{w:.3g}" for q, w in v.items()})
for k, v in Q2.items(): print(k, {q: f"{w:.3g}" for q, w in v.items()})
for k, v in Q3.items(): print(k, v)
print(Q4, Q5)
