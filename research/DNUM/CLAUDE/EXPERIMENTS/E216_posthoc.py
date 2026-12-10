"""CLAUDE-DNUM E216 POST HOC (labelled; registered E216b/E216c failures kept).
 P1 (E216b): the registered 1e-3 tolerance ignored the exact cutoff term: L = 2 ln((l/2e)(1 + sqrt(1 - 4e^2/l^2))) =
     2 ln(l/e) + 2 ln((1 + sqrt(1 - 4 e^2/l^2))/2) (-0.020 at l/e = 10). Compare with the exact form (1e-6).
 P2 (E216c): at half filling the bipartite (chiral) symmetry makes C_ij = 0 for even |i-j| in the SSH chain too, so single-site
     MI vanishes there (-ln I = 690 at the clip). Fit odd separations |i-j| ∈ [3, 29] only, same R^2 > 0.99 criterion."""
import json, os, sys, math
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from E216_emergent_geometry_controls import geodesic, chain_corr, mi
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = os.path.join(ROOT, "DATA", "E216_emergent_geometry_controls.json"); d = json.load(open(P))
ex = lambda x: 2 * math.log(x / 2 * (1 + math.sqrt(1 - 4 / x**2)))
p1 = [dict(l_over_e=x, L=geodesic(x, 1.0), exact=ex(x)) for x in (10.0, 100.0, 1000.0)]
Cg = chain_corr(400, 1.0, 0.5)
dg = [(r, -math.log(mi(Cg, 150, 150 + r))) for r in range(3, 30, 2)]
x = np.array([a for a, _ in dg]); y = np.array([b for _, b in dg]); pf = np.polyfit(x, y, 1)
R2 = float(1 - np.sum((y - np.polyval(pf, x))**2) / np.sum((y - y.mean())**2))
xi = 2 / pf[0]   # MI ∝ C^2 ∝ e^{-2 r/xi}
d["posthoc"] = dict(P1=p1, P2=dict(d=dg, slope=float(pf[0]), R2=R2, correlation_length_sites=float(xi)))
v = d["verdict"]
v["E216b_note"] = "FAILED as registered: tolerance ignored the exact O(e^2/l^2) cutoff term (0.4 % at l/e = 10)"
v["E216c_note"] = "FAILED as registered: even separations have exactly zero single-site MI (chiral symmetry) — registration defect"
v["posthoc_P1"] = bool(all(abs(r["L"] / r["exact"] - 1) < 1e-6 for r in p1))
v["posthoc_P2"] = bool(R2 > 0.99)
json.dump(d, open(P, "w"), indent=1, default=float); print(p1, pf, R2, xi, v)
