"""
CLAUDE-DNUM E238–E239 POST HOC (after E238d F and E239b F). Registered verdicts unchanged.
 P1 (E238d) the finite-J deviation of the fragmented fraction from the Perron value is O(J²): Δ/J² at J = 0.02 and 0.05 agree within 10 %.
 P2 (E239b) the registered threshold t/K = 100 was too small for N = 7, 8 (switch degree N(N-4) competes with the hopping gap):
     for every violating case, P_frag(t/K = 1e4) > 0.99, and P_frag increases monotonically over t/K = 100, 1e3, 1e4.
Output: merged into DATA/E238_239_qgc_fragmentation.json under "posthoc".
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(__file__))
import importlib.util
spec = importlib.util.spec_from_file_location("q", os.path.join(os.path.dirname(__file__), "E238_239_qgc_fragmentation.py"))
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
fn = os.path.join(ROOT, "DATA", "E238_239_qgc_fragmentation.json"); d = json.load(open(fn))
# import only helper functions without re-running the module body
src = open(os.path.join(os.path.dirname(__file__), "E238_239_qgc_fragmentation.py")).read()
head = src.split("out = dict(experiment=")[0]
helpers = src.split("# ---- E239")[1].split("tab = []")[0]
ns = {"__file__": os.path.join(os.path.dirname(os.path.abspath(__file__)), "E238_239_qgc_fragmentation.py")}; exec(compile(head + helpers, "helpers", "exec"), ns)
fc = d["E238d"]["finite_J"]; pert = d["E238d"]["perturbative"]
r = {x["J"]: abs(x["frag_within_2regular"] - pert) / x["J"]**2 for x in fc}
P1 = abs(r[0.02] / r[0.05] - 1) < 0.1
rows = []; ok = True
for N, m, stats, p100 in d["E239"]["violations"]:
    Asw, blocks, isfrag, no, _ = ns["model"](N, m, stats)
    ps = [ns["pfrag"](Asw, blocks, isfrag, no, tk)[0] for tk in (100.0, 1e3, 1e4)]
    rows.append(dict(N=N, m=m, stats=stats, P=ps)); ok &= ps[2] > 0.99 and ps[0] <= ps[1] <= ps[2]
    print(N, m, stats, ps, flush=True)
d["posthoc"] = dict(P1_ratio=r, P2=rows, verdict=dict(P1=bool(P1), P2=bool(ok)))
d["verdict"].update(posthoc_P1=bool(P1), posthoc_P2=bool(ok))
json.dump(d, open(fn, "w"), indent=1, default=str); print(r, P1, ok)
