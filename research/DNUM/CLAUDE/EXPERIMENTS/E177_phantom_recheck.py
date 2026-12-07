"""
CLAUDE-DNUM E177 — thick-wall and quantum cosmogenesis controls (PRS17 §6 / VO13 §9).

(1) Ulvestad & Albrecht, "Creating universes with thick walls", PRD 85, 103527 (2012), arXiv:1202.5936: still UNREAD (network:
    arxiv.org / doi.org unreachable in this session). Their turning-point equations and positive-mass configurations are NOT
    reproduced; the principal's summary (PRS17 §6: classical scalar configurations relevant to FGG tunnelling; nonzero mass floor
    in fixed-scale quartic potentials; no dynamical formation from ordinary collapse) is recorded as a provisional, attributed
    summary only.
(2) OQ-123: global 5-point Hamiltonian-constraint recheck of the 12 CP29 E163 phantom-wall solutions (stored beta), with the
    same estimator used post hoc for the two canonical solutions (CP29: 2.0e-8, 1.1e-7).
(3) Tunnelling: VO13 allows a calculation only if an effective action and boundary-value problem are specified; none is specified
    for the DNUM matter model (E173: the spin-tied fluid has no well-posed field-theory action in the inhomogeneous sector).
    No tunnelling event is assumed.
PRE-REGISTERED:
 E177a  all 12 phantom solutions have global Hamiltonian residual < 1e-6 (same estimator and tolerance as CP29 post hoc).
 E177b  the stored ADM masses are reproduced (|M_recomputed / M_stored - 1| < 1e-6).
Output: DATA/E177_phantom_recheck.json
"""
import json, os, math, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from E163_164_thick_boundary import data
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def ham_check(sol, matter, h=1e-4):
    Rg = np.linspace(sol.t[0] + 0.01, sol.t[-1] - 0.01, 3000)
    def mu(r):
        mm, kk = sol.sol(r); return r * (1 - (1 - 2 * mm / r + (kk * r)**2)) / 2
    res, scale = [], []
    for r in Rg:
        d = (-mu(r + 2 * h) + 8 * mu(r + h) - 8 * mu(r - h) + mu(r - 2 * h)) / (12 * h)
        mm, kk = sol.sol(r); _, _, _, rho, _, _, _ = matter(r, mm, kk)
        res.append(abs(4 * d / r**2 - (16 * math.pi * rho - 6 * kk**2))); scale.append(16 * math.pi * abs(rho) + 6 * kk**2)
    return float(max(res) / max(scale))


if __name__ == "__main__":
    d = json.load(open(os.path.join(ROOT, "DATA", "E163_164_thick_boundary.json")))
    rows = []
    for p in d["posthoc_phantom_signed"]:
        sol, matter, _ = data(1.0, p["Rw"], p["w"], p["v"], p["beta"], phantom=True)
        M = float(sol.y[0, -1])
        rows.append(dict(Rw=p["Rw"], w=p["w"], v=p["v"], beta=p["beta"], M_stored=p["M"], M_recomputed=M,
                         ham_res_global=ham_check(sol, matter), status=int(sol.status)))
        print(rows[-1], flush=True)
    out = dict(experiment="E177", ulvestad_albrecht="UNREAD; not reproduced; principal summary recorded provisionally", phantom=rows)
    out["verdict"] = dict(E177a=bool(all(r["ham_res_global"] < 1e-6 for r in rows)),
                          E177b=bool(all(abs(r["M_recomputed"] / r["M_stored"] - 1) < 1e-6 for r in rows)),
                          max_residual=max(r["ham_res_global"] for r in rows))
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E177_phantom_recheck.json"), "w"), indent=1, default=float)
