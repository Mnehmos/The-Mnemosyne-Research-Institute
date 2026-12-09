"""CLAUDE-DNUM E348 POST-HOC (not registered): the registered E348 optimum sat at the grid corner (w = 1 cm, h = 10 μm).
Extend the grid below that corner to see whether specific power keeps rising (i.e. the registered 'best' is a grid
artifact) and by how much. Same model (E348_bare_tether_oml.design), Io, ×1 density. Does not change the E348 verdicts."""
import json, os, sys, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from E348_bare_tether_oml import design, D
if __name__ == "__main__":
    t0 = time.time()
    jobs = [(L, w, h, "Io", 1.0) for L in (10e3, 20e3) for w in (0.002, 0.005, 0.01, 0.02) for h in (2e-6, 5e-6, 10e-6)]
    with Pool(1) as p: R = p.map(design, jobs)
    keep = ("L", "w", "h", "m_tether", "I_L", "P_load", "P_per_kg", "P_ohm", "P_coll", "T_eq_K", "acc_per_tether_mass")
    rows = [{k: float(r[k]) for k in keep} for r in R]
    for r in rows: print({k: round(v, 6) for k, v in r.items()}, flush=True)
    best = {int(L / 1e3): max((r for r in rows if r["L"] == L), key=lambda r: r["P_per_kg"]) for L in (10e3, 20e3)}
    json.dump(dict(experiment="E348_posthoc_boundary", registered=False, rows=rows, best=best, wall_s=time.time() - t0), open(D("E348_posthoc_boundary.json"), "w"), indent=1)
    print("best", json.dumps(best, indent=1))
