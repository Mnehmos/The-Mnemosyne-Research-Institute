"""
CLAUDE-DNUM E97 — replacement-adjusted industrial lifecycle optimizer (Verification Order 05 item 4; PR05.3).

Reuses the E89 architecture model (evaluate(), OPTS, RANGES are executed from E89's source, unchanged) and adds:
  * per-draw lifecycle totals over L = 1 Gyr (no summing of medians):
      acquired fuel, natural consumption, manufactured mass, gross replacement, recycled, net replacement, host mass;
      TOTAL = acquired + net replacement + manufactured (+ maintenance-energy fuel, below). Natural consumption and host mass are
      reported separately (they are not manufactured or acquired).
  * repairability r (fraction of failures repaired in place at 10 % of the part mass): gross replacement x (1 - 0.9 r);
  * degradation: Weibull failure times with shape k in [1, 4]; renewal rate = 1/(tau Gamma(1 + 1/k));
  * recycling/maintenance energy e_rec in [1e7, 1e9] J/kg on recycled mass, supplied by the architecture's own primary source
    (converted to extra acquired fuel with the draw's specific acquired-fuel-per-joule);
  * correlated uncertainties: a Gaussian copula ('technology level', rho = 0.6) couples hardware W/kg, areal densities, lifetimes and
    recycling; the independent case is run for comparison;
  * durability vs conversion: per draw, the relative TOTAL change for +10 % lifetimes vs +10 % conversion efficiency.
Each draw takes, for each architecture, the E89 option that minimises TOTAL.
Output: DATA/E97_replacement_adjusted_lifecycle.json
"""
import json, os, platform, math
import numpy as np
from scipy.stats import norm
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
src = open(os.path.join(ROOT, "CLAUDE", "EXPERIMENTS", "E89_industrial_optimizer_audit.py")).read()
ns = {"__file__": os.path.join(ROOT, "CLAUDE", "EXPERIMENTS", "E89_industrial_optimizer_audit.py")}
exec(src[:src.index("rng = np.random.default_rng(89)")], ns)
evaluate, OPTS, RANGES, Mearth, yr, life = ns["evaluate"], ns["OPTS"], ns["RANGES"], ns["Mearth"], ns["yr"], ns["life"]
EXTRA = dict(repairability=(0.0, 0.9), weibull_k=(1.0, 4.0), e_rec_J_kg=(1e7, 1e9))
TECH = ["hw_W_kg", "radiator_kg_m2", "collector_kg_m2", "infra_life_yr", "hw_life_yr", "unrecycled_fraction", "reactor_W_kg"]
SIGN = dict(hw_W_kg=1, radiator_kg_m2=-1, collector_kg_m2=-1, infra_life_yr=1, hw_life_yr=1, unrecycled_fraction=-1, reactor_W_kg=1)

def draw(rng, correlated):
    p = {}
    zt = rng.normal()
    for k, (a, b) in list(RANGES.items()) + list(EXTRA.items()):
        z = rng.normal()
        if correlated and k in TECH: z = 0.6 * SIGN[k] * zt + np.sqrt(1 - 0.36) * z
        uq = norm.cdf(z)
        if k in ("repairability", "weibull_k"): p[k] = a + (b - a) * uq
        else: p[k] = float(np.exp(np.log(a) + (np.log(b) - np.log(a)) * uq))
    return p

def ledger(arch, p, opt, life_mult=1.0, conv_mult=1.0):
    q = dict(p)
    q["hw_life_yr"] *= life_mult; q["infra_life_yr"] *= life_mult
    for k in ("conv_stellar", "conv_fusion", "conv_bh"): q[k] = min(0.95, q[k] * conv_mult)
    e = evaluate(arch, q, opt)
    if not e: return None
    wb = 1 / math.gamma(1 + 1 / q["weibull_k"])
    net_rate = e["replacement_kg_yr"] * wb * (1 - 0.9 * q["repairability"])          # kg/yr unrecycled new matter
    gross_rate = net_rate / q["unrecycled_fraction"]
    recycled_rate = gross_rate - net_rate
    repair_mass = (e["replacement_kg_yr"] * wb / q["unrecycled_fraction"]) * 0.9 * q["repairability"] * 0.1
    # maintenance energy -> extra acquired fuel via the draw's acquired fuel per joule of primary power
    P_prim = 1.1e26
    fuel_per_J = e["acquired_fuel_kg_yr"] / (P_prim * yr) if e["acquired_fuel_kg_yr"] > 0 else 0.0
    maint_fuel = recycled_rate * q["e_rec_J_kg"] * fuel_per_J
    acq = (e["acquired_fuel_kg_yr"] + maint_fuel) * life
    net = (net_rate + repair_mass) * life
    total = acq + net + e["manufactured_kg"]
    return dict(acquired=acq, natural=e["natural_consumption_kg_yr"] * life, manufactured=e["manufactured_kg"], gross_repl=gross_rate * life,
                recycled=recycled_rate * life, net_repl=net, host=e["host_mass_kg"], total=total, maint_fuel=maint_fuel * life)

def best(arch, p, **kw):
    v = [l for o in OPTS[arch] for l in [ledger(arch, p, o, **kw)] if l]
    return min(v, key=lambda l: l["total"]) if v else None

def run(correlated, ND, seed):
    rng = np.random.default_rng(seed)
    res = {a: [] for a in OPTS}; elas = {a: [] for a in OPTS}; wins = {a: 0 for a in OPTS}
    for i in range(ND):
        p = draw(rng, correlated)
        tots = {}
        for a in OPTS:
            b0 = best(a, p); res[a].append(b0); tots[a] = b0["total"]
            bl = best(a, p, life_mult=1.1); bc = best(a, p, conv_mult=1.1)
            elas[a].append(((b0["total"] - bl["total"]) / b0["total"], (b0["total"] - bc["total"]) / b0["total"]))
        wins[min(tots, key=tots.get)] += 1
    return res, elas, wins

def q(a): a = np.asarray(a, float); return dict(p5=float(np.percentile(a, 5)), p50=float(np.median(a)), p95=float(np.percentile(a, 95)))
out = dict(experiment="E97", python=platform.python_version(), extra_ranges=EXTRA, tech_copula=dict(rho=0.6, params=TECH))
for label, corr in (("correlated", True), ("independent", False)):
    ND = 3000
    res, elas, wins = run(corr, ND, 97 if corr else 98)
    summ = {}
    for a in OPTS:
        R = res[a]
        summ[a] = {k: q([r[k] / Mearth for r in R]) for k in ("acquired", "natural", "manufactured", "gross_repl", "recycled", "net_repl", "total", "maint_fuel")}
        summ[a]["host_Msun"] = q([r["host"] / 1.98892e30 for r in R])
        E = np.array(elas[a])
        summ[a]["durability_gain_p50"] = float(np.median(E[:, 0])); summ[a]["conversion_gain_p50"] = float(np.median(E[:, 1]))
        summ[a]["P_durability_beats_conversion"] = float(np.mean(E[:, 0] > E[:, 1]))
        summ[a]["sum_of_medians_acq_plus_net"] = summ[a]["acquired"]["p50"] + summ[a]["net_repl"]["p50"]
        summ[a]["median_of_sum_acq_plus_net"] = float(np.median([(r["acquired"] + r["net_repl"]) / Mearth for r in R]))
    out[label] = dict(n_draws=ND, summary_Mearth=summ, P_lowest_total={a: wins[a] / ND for a in OPTS})
    print(label, {a: round(summ[a]["total"]["p50"], 1) for a in OPTS}, out[label]["P_lowest_total"])
    print({a: (round(summ[a]["durability_gain_p50"], 3), round(summ[a]["conversion_gain_p50"], 3), summ[a]["P_durability_beats_conversion"]) for a in OPTS})
out["PR05_3_check"] = dict(PR05_sums={"hybrid_spin": 608, "accretion_thin_assumed": 629, "stellar": 728, "accretion": 1562, "fusion": 8618, "spin": 11104},
    note="PR05.3 sums E89 medians of acquired fuel and (net) replacement; the central-spin entry (11 104) also adds natural consumption "
         "(4.1 + 15.0 + 11 085.6) while the other entries do not (hybrid: 7.75 + 600 = 608; with natural 17.9 it would be 626).")
out["PR05_widget"] = dict(M_h_kg=1e23, tau_yr=1e4, f=0.95, L_yr=1e9, net_Mearth=0.05 * 1e23 * 1e9 / 1e4 / Mearth)
json.dump(out, open(os.path.join(ROOT, "DATA", "E97_replacement_adjusted_lifecycle.json"), "w"), indent=1, default=float)
