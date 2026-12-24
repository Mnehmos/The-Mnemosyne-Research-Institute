"""G01e (POST HOC, after G02c gave k_c = 0.9675532): push the strengthened certificate toward k_c.
Sanity requirement: certification must FAIL for k0 < k_c (persistence exists there numerically)."""
import json, sys, time, importlib.util
import sympy as sp
spec = importlib.util.spec_from_file_location('g01', __file__.replace('G01e_posthoc_threshold.py', 'G01_memory_certificate_lib.py'))
g = importlib.util.module_from_spec(spec); spec.loader.exec_module(g)
out = {}
for k0s, jmax in [('968/1000', 160), ('9677/10000', 240), ('967/1000', 160)]:
    t0 = time.time(); k0 = sp.Rational(k0s); Ps = g.P_seq(k0, jmax); found = None
    for J in range(20, jmax + 1, 4):
        lg = []
        if g.certify_interval(Ps, sp.Integer(0), sp.Integer(1), J, maxdepth=12, log=lg):
            found = (J, sorted(set(w for *_, w in lg)), len(lg)); break
    out[k0s] = dict(jmax=jmax, certified_J=found, sec=round(time.time() - t0, 1))
    print(k0s, out[k0s], flush=True)
json.dump(out, open(sys.argv[1], 'w'), indent=1, default=str)
