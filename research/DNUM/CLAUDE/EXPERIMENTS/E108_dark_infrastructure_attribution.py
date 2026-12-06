"""
CLAUDE-DNUM E108 — dark gravitational infrastructure and attribution (Verification Order 06 item 7; OQ-95).
A  Galactic case: Sgr A* (4.3e6 Msun) — the only Milky Way host — cannot hide 1e26 W at 300 K (6.3 % of the Class I capacity);
   the temperature it would need, and the static-DEC bonus (E102).
B  Occultation: the Event Horizon Telescope has imaged 1.3 mm ring emission from M87* and Sgr A* (memory-level; sources not
   recovered in-session). A closed enclosure opaque at 1.3 mm, at ANY radius, would hide the ring; therefore neither imaged host
   carries a complete mm-opaque enclosure. Partial coverage f would occult a fraction ~f of the ring (not quantified here).
C  Secular evolution: deposited 1e26 W adds 1.1e9 kg/s; natural RIAF inflow at Sgr A* (order 1e-9 .. 1e-7 Msun/yr, memory level)
   is 5 to 7 orders larger: secular mass change is not an attribution channel. Spin-down per E107.
D  Lensing: enclosure/swarm masses (E106) are ~1e-10 .. 1e-6 of the host: no lensing signature.
E  Extragalactic contrast: 1e26 W versus host-galaxy luminosities (1e36 .. 1e38 W): galaxy-integrated infrared-excess searches
   cannot see a Kardashev-II industry at all, hidden or not (escape is automatic at that scale).
F  Competing hypotheses for a starved nucleus: natural (outflows, low Bondi capture, RIAF advection) vs engineered suppression.
   A likelihood-ratio needs population data (Eddington-ratio distributions at fixed host mass and environment) that were not
   recovered; the observable that would discriminate is a deficit relative to a *calibrated* Bondi-to-luminosity relation.
G  Illustrative population fraction (placeholder distributions, not data): fraction of hosts massive enough for full hiding at
   300 K / 1000 K, and starved below the allowed Eddington ratio of E98.
Output: DATA/E108_dark_infrastructure_attribution.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G = 6.67430e-11; c = 2.99792458e8; SB = 5.670374419e-8; Msun = 1.98892e30; yr = 3.15576e7
out = dict(experiment="E108", python=platform.python_version())
rg = lambda M: G * M * Msun / c**2
cap = lambda M, T: 108 * np.pi * SB * T**4 * rg(M)**2
MS = 4.3e6
T_need = (1e26 / (108 * np.pi * SB * rg(MS)**2))**0.25
out["A_galactic"] = dict(fraction_300K=cap(MS, 300) / 1e26, T_needed_full_hiding_K=T_need,
                         T_needed_static_DEC_two_sided_K=T_need * (108 / 142)**0.25)
out["B_occultation"] = dict(statement="neither M87* nor Sgr A* hosts a complete enclosure opaque at 1.3 mm (ring emission imaged); "
                            "an enclosure transparent at mm but opaque in the thermal infrared is not excluded by this argument",
                            source_status="EHT results recalled from memory; papers not recovered in-session")
nat = {f"{m:g} Msun/yr": m * Msun / yr for m in (1e-9, 1e-8, 1e-7)}
out["C_secular"] = dict(industrial_kg_s=1e26 / c**2, natural_inflow_kg_s=nat, ratio={k: 1e26 / c**2 / v for k, v in nat.items()})
out["D_lensing"] = dict(swarm_mass_over_host="~1e-10..1e-6 (E106 manufactured masses / host)", verdict="no lensing signature")
out["E_contrast"] = {f"galaxy {Lg:g} W": 1e26 / Lg for Lg in (1e36, 1e37, 1e38)}
# G: illustrative population (placeholders)
rng = np.random.default_rng(108)
n = 200000
logM = rng.normal(7.5, 1.0, n)            # placeholder local SMBH mass distribution
loglam = rng.normal(-6.0, 1.5, n)         # placeholder Eddington-ratio distribution
M = 10**logM
res = {}
for T in (300.0, 1000.0):
    Mmin = c**2 / G * np.sqrt(1e26 / (108 * np.pi * SB * T**4)) / Msun
    heavy = M >= Mmin
    lam_max = 0.05 * cap(M, T) / (1.26e31 * M)          # host may use <= 5 % of capacity
    starved = 10**loglam <= lam_max
    res[f"T={T:g}"] = dict(M_min=Mmin, frac_heavy=float(heavy.mean()), frac_heavy_and_starved=float((heavy & starved).mean()),
                           median_lam_max_heavy=float(np.median(lam_max[heavy])) if heavy.any() else None)
out["G_population_illustrative"] = dict(rows=res, caveat="placeholder log-normal distributions (mean 10^7.5 Msun, sigma 1 dex; "
                                        "Eddington ratio 10^-6, sigma 1.5 dex) — NOT survey data; recover real BHMF/ERDF before use")
out["verdict"] = ("Physical concealment and attribution separate cleanly: (i) the Milky Way's only host cannot hide a 1e26 W industry at "
                  "300 K and is not mm-opaquely enclosed; (ii) secular mass change and lensing are unobservable; (iii) in other galaxies "
                  "a Kardashev-II industry is below galaxy-integrated search sensitivity whether hidden or not, so 'escape' is automatic "
                  "and concealment is not required to explain non-detection. Attribution of a starved nucleus to engineering needs a "
                  "calibrated natural baseline that is not available.")
print(json.dumps(out, indent=1, default=float)[:2500])
json.dump(out, open(os.path.join(ROOT, "DATA", "E108_dark_infrastructure_attribution.json"), "w"), indent=1, default=float)
