"""
CLAUDE-DNUM E302 — E297 at dt/2: STATIC and C200_19, 32 paired seeds (16 seeds × η = ±0.3), dtfac = 0.5.
Registered in CLAUDE/VALIDATION/CP41_preregistration.md (commit 7612cb2) before this run. Natural-cosmogenesis track (VO23 §6).
E302a: paired Δf(C200_19 − STATIC) at dt/2 significant (> 2 SE) with the dt sign; E302b: mean within 2 combined SE of the dt value.
Output: DATA/E302_dt_half.json
"""
import json, os, sys, time, math
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from E297_cycles_reregistered import run, paired, SEEDS
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))

if __name__ == "__main__":
    t0 = time.time()
    jobs = [(a, P, am, sd, sg, None, 0.5) for (a, P, am) in (("STATIC", 0, 1.0), ("C200_19", 200, 1.9)) for sd in SEEDS for sg in (+1, -1)]
    with Pool(4) as p: runs = p.map(run, jobs, chunksize=1)
    A = [r for r in runs if r["arm"] == "C200_19"]; S = [r for r in runs if r["arm"] == "STATIC"]
    half = paired(A, S)
    e297 = json.load(open(os.path.join(ROOT, "DATA", "E297_cycles.json")))["summary"]["C200_19"]["vs_STATIC"]
    comb = math.sqrt(half["se"]**2 + e297["se"]**2)
    V = dict(E302a=bool(half["significant"] and np.sign(half["mean"]) == np.sign(e297["mean"])),
             E302b=bool(abs(half["mean"] - e297["mean"]) < 2 * comb))
    V["H41_9"] = bool(V["E302a"] and V["E302b"])
    slim = [{k: r[k] for k in ("arm", "seed", "sgn", "dtfac", "df", "kinks_end", "cons_rel")} for r in runs]
    out = dict(experiment="E302", runs=slim, paired_dt_half=half, paired_dt=e297, combined_se=comb, verdict=V,
               cons_rel_max=max(r["cons_rel"] for r in runs), wall_s=time.time() - t0)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E302_dt_half.json"), "w"), indent=1)
    print(json.dumps(dict(half=half, dt=e297, V=V)), flush=True)
