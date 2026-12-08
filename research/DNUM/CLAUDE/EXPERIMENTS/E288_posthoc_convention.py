"""
CLAUDE-DNUM E288 POST HOC (labelled; written after E288a failed): is the E288a disagreement a profile-convention effect?
(1) Below m_M, R(ω) is a Fabry–Pérot quantity of the plateau and depends strongly on plateau width. (2) Evaluate the E288 finite-
difference scattering solver on the E275 profile function (E275.profile_unit imported for this diagnostic only, superposition of BPS
sub-walls at ±w/2). If the solvers agree on the same profile, the E288a failure is a profile-convention difference, not a solver error.
(3) Sensitivity dR/dw at each comparison frequency (w = 11.9 … 12.1, E275 convention).
Output: DATA/E288_posthoc_convention.json
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import E288_recoil_independent as N
import E275_reflective_walls as O
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
d = json.load(open(os.path.join(ROOT, "DATA", "E288_recoil_independent.json")))
oms = [r["omega"] for r in d["E288a_rows"]]
x = np.arange(-60, 60.005, 0.01); rows = []
for w in (11.9, 11.95, 12.0, 12.05, 12.1):
    pf = N.VS * O.profile_unit(x, w)
    for om in oms:
        R = N.R_of_omega(x, pf, om, "three")[0]; ref = next(r for r in d["E288a_rows"] if r["omega"] == om)
        rows.append(dict(w=w, omega=om, R_E288solver_E275profile=R, R_E275=ref["R_E275"], R_E288=ref["R_E288"],
                         rel_vs_E275=abs(R - ref["R_E275"]) / max(ref["R_E275"], 1e-300)))
p0 = N.VS * O.profile_unit(x, 12.0); xs = x[np.argmin(np.abs(p0 + 0.5 * N.VS))], x[np.argmin(np.abs(p0 - 0.5 * N.VS))]
same = [r for r in rows if r["w"] == 12.0]
out = dict(rows=rows, E275_profile_half_crossings=[float(xs[0]), float(xs[1])],
           E288_profile_plateau_crossing_width=11.93, max_rel_same_profile=max(r["rel_vs_E275"] for r in same),
           solvers_agree_2pct=bool(all(r["rel_vs_E275"] < 0.02 for r in same)))
json.dump(out, open(os.path.join(ROOT, "DATA", "E288_posthoc_convention.json"), "w"), indent=1)
print(out["E275_profile_half_crossings"], out["max_rel_same_profile"], out["solvers_agree_2pct"])
for r in same: print(r["omega"], r["R_E275"], round(r["R_E288solver_E275profile"], 8), round(r["rel_vs_E275"], 5))
