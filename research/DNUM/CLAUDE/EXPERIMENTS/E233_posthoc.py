"""
CLAUDE-DNUM E233 POST HOC (after E233a F: ratios 1.09, 0.81, 0.95, 0.46). Registered verdict unchanged.
Diagnosis (from the records): DESIGN DEFECT — the heavy strip (width 64) vanished before t = 300 in the fast cases (η = 0.6, T = 2.5
reached heavy fraction 0 by t ≈ 200; η = 0.3, T = 2.5 near 0 by 300), so the slope fit over [50, 300] included saturated points.
 P1  refit u on records with heavy fraction in [0.10, 0.45] (walls well separated, after ~5/γ thermalisation): |u/u_pred - 1| < 0.3
     for every (η, T).
 P2  REPORTED: residual deviations at T = 2.5 (free-field ΔP ignores interactions — E230 hard-thermal masses differ strongly between
     the vacua — and thermal renormalisation of σ).
Output: merged into DATA/E233_234_2d_selection.json under "posthoc".
"""
import json, os, math
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
fn = os.path.join(ROOT, "DATA", "E233_234_2d_selection.json"); d = json.load(open(fn))
rows = []
for r0 in d["planar"]:
    us = []
    for r in d["planar_runs"]:
        if abs(abs(r["eta"]) - r0["eta"]) > 1e-9 or r["T"] != r0["T"]: continue
        rec = np.array(r["rec"]); sel = (rec[:, 1] >= 0.10) & (rec[:, 1] <= 0.45) & (rec[:, 0] >= 20)
        sl = np.polyfit(rec[sel, 0], rec[sel, 1], 1)[0]; us.append(-sl * 128 / 2)
    rows.append(dict(eta=r0["eta"], T=r0["T"], u=float(np.mean(us)), se=float(np.std(us, ddof=1) / math.sqrt(len(us))), u_pred=r0["u_pred"],
                     ratio=float(np.mean(us) / r0["u_pred"])))
P1 = all(abs(r["ratio"] - 1) < 0.3 for r in rows)
d["posthoc"] = dict(P1_refit=rows, verdict=dict(P1=bool(P1)))
d["verdict"]["posthoc_P1"] = bool(P1)
json.dump(d, open(fn, "w"), indent=1); print(json.dumps(rows, indent=0), P1)
