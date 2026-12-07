"""E223 POST HOC (labelled). Diagnosed defect in the registered statistics: the ±eta mirror runs share a seed, so the 16 runs are
8 correlated pairs, not 16 independent samples; for SYM (eta = 0) the mirror runs are IDENTICAL, making the mirrored 'lighter
fraction' exactly 0.5 by construction (trivial) and duplicating samples in f(s>0). Fix: SE over the 8 pair-means (n = 8).
P1: every registered E223 criterion re-evaluated with pair-mean SEs (SYM uses f(s>0) over the 8 distinct runs)."""
import json, os, math
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
p = os.path.join(ROOT, "DATA", "E223_degenerate_selection.json"); d = json.load(open(p))
at = lambda rec, t: min(rec, key=lambda z: abs(z[0] - t))
def pair(vname, k, t):
    R = [r for r in d["runs"] if r["variant"] == vname]
    vals = [np.mean([at(r["rec"], t)[k] for r in R if r["seed"] == sd]) for sd in sorted({r["seed"] for r in R})]
    a = np.array(vals); return float(a.mean()), float(a.std(ddof=1) / math.sqrt(len(a)))
S = {vn: dict(fL30=pair(vn, 2, 30), fL400=pair(vn, 2, 400), fplus400=pair(vn, 3, 400)) for vn in ("DEG", "ORIG", "LATE", "DAMP", "SYM")}
P = dict(E223a=S["DEG"]["fL400"][0] > 0.5 + 2 * S["DEG"]["fL400"][1], E223b=S["ORIG"]["fL400"][0] > 0.80,
         E223c=S["LATE"]["fL400"][0] > 0.5 + 2 * S["LATE"]["fL400"][1],
         E223d=abs(S["DAMP"]["fL400"][0] - S["DAMP"]["fL30"][0]) < 2 * S["DAMP"]["fL400"][1] + 0.05,
         E223e=abs(S["SYM"]["fplus400"][0] - 0.5) < 2 * S["SYM"]["fplus400"][1] + 0.02)
d["posthoc_pair_SE"] = dict(summary=S, criteria={k: bool(v) for k, v in P.items()},
    note="SYM mirrored lighter fraction is 0.5 by construction (identical runs); E223e evaluated on f(s>0) over 8 distinct runs")
d["verdict"]["posthoc_P1_pair_SE_all"] = bool(all(P.values()))
print(json.dumps(d["posthoc_pair_SE"], indent=1)); json.dump(d, open(p, "w"), indent=1)
