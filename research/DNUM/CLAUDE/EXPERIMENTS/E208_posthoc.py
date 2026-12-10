"""CLAUDE-DNUM E208 POST HOC (labelled): the scalar-channel maximum of ln sigma_max fell on the lowest q of the registered
grid (0.5 q_WKB), so the registered value may not be the maximum. Extend the q grid downward (factors 0.03–0.5 of q_WKB,
plus q -> 0 limit q = 1e-6) and report the maximum; survival thresholds recomputed with it."""
import json, os, sys, math
sys.path.insert(0, os.path.dirname(__file__))
from E208_spinor_bounce_survival import propagate
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = os.path.join(ROOT, "DATA", "E208_spinor_bounce_survival.json"); d = json.load(open(P))
ph = []
for r in d["E208a_rows"]:
    if r["channel"] != "scalar":
        continue
    scan = [propagate(r["q_WKB"] * f, r["gamma"], "scalar") for f in (0.3, 0.15, 0.06, 0.03)] + [propagate(1e-6, r["gamma"], "scalar")]
    best = max(scan + [dict(q=r["q"], ln_sigma_max=r["ln_sigma_max"])], key=lambda s: s["ln_sigma_max"])
    ph.append(dict(gamma=r["gamma"], scan=[(s["q"], s["ln_sigma_max"]) for s in scan], best_q=best["q"], best_ln_sigma=best["ln_sigma_max"],
                   sigma_max=math.exp(best["ln_sigma_max"]), delta0_crit=0.73 / math.exp(best["ln_sigma_max"])))
    print(ph[-1], flush=True)
d["posthoc_scalar_low_q"] = ph
json.dump(d, open(P, "w"), indent=1, default=float)
