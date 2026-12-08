"""
CLAUDE-DNUM E280 POST-HOC window repair (written 2026-12-08 after reading E280 output; NOT registered).
Defect found: the 'common window' t_f+30 -> t_f+30+ln2/0.01 (= +99.3) is not reachable for H = 0.01, whose runs stop at a = 2
(t − t_f = 69.3; last record +60). The nearest-record lookup `at` therefore silently evaluated H = 0.01 on +30 -> +60.
This script recomputes Δ(light fraction) on the genuinely common windows +30 -> +60 and 0 -> +60 for every H, from the raw
records stored in DATA/E280_expansion_selection.json (no re-simulation), plus kink counts at +60.
Output: DATA/E280_posthoc_window.json
"""
import json, os, math
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
d = json.load(open(os.path.join(ROOT, "DATA", "E280_expansion_selection.json")))
def rec_at(rec, t):
    m = [z for z in rec if abs(z[0] - t) < 0.5]
    assert m, (t, [z[0] for z in rec]); return m[0]
out = {}
for H in (0.0, 0.001, 0.003, 0.01):
    R = [r for r in d["runs"] if r["H"] == H]; row = {}
    for (t1, t2) in ((30, 60), (0, 60)):
        pm = np.array([np.mean([rec_at(r["rec"], t2)[2] - rec_at(r["rec"], t1)[2] for r in R if r["seed"] == sd]) for sd in sorted({r["seed"] for r in R})])
        row[f"delta_{t1}_{t2}"] = (float(pm.mean()), float(pm.std(ddof=1) / math.sqrt(pm.size)))
    row["kinks_60"] = float(np.mean([rec_at(r["rec"], 60)[1] for r in R])); row["a_60"] = float(np.mean([rec_at(r["rec"], 60)[3] for r in R]))
    row["kinks_0"] = float(np.mean([rec_at(r["rec"], 0)[1] for r in R]))
    out[str(H)] = row; print(H, row)
dc = [out[str(H)]["delta_30_60"][0] for H in (0.0, 0.001, 0.003, 0.01)]
v = dict(monotone_30_60=bool(all(dc[i + 1] <= dc[i] for i in range(3))), half_30_60=bool(dc[3] < 0.5 * dc[0]))
print(v)
json.dump(dict(experiment="E280-posthoc-window", label="POST HOC", summary=out, verdict=v), open(os.path.join(ROOT, "DATA", "E280_posthoc_window.json"), "w"), indent=1)
