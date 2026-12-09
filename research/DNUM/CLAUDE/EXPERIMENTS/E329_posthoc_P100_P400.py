#!/usr/bin/env python3
"""POST HOC (not registered; changes no verdict): E297's C100_19 (+0.011) and C400_19 (−0.001) were null on seeds
6000–6015. Re-run both on the independent seeds 7000–7015 × ± (paired with E329 STATIC) to see whether the E297 nulls are
period dependence or seed noise. Output DATA/E329_posthoc_P100_P400.json"""
import json, os, time
from multiprocessing import Pool
import E329_c200_modes as M

if __name__ == "__main__":
    t0 = time.time()
    jobs = [(a, P, 1.9, sd, sg, None, 1.0, "cycle") for (a, P) in (("C100_19", 100), ("C400_19", 400)) for sd in M.SEEDS_NEW for sg in (1, -1)]
    with Pool(4) as p:
        runs = p.map(M.run, jobs, chunksize=1)
    st = [r for r in json.load(open(os.path.join(M.ROOT, "DATA", "E329_independent_replication.json")))["runs"] if r["arm"] == "STATIC"]
    rows = {a: M.paired([r for r in runs if r["arm"] == a], st) for a in ("C100_19", "C400_19")}
    slim = [{k: r[k] for k in ("arm", "P", "amax", "seed", "sgn", "df", "cons_rel")} for r in runs]
    out = dict(experiment="E329-PH1", label="POST HOC", rows=rows, runs=slim, wall_s=time.time() - t0)
    json.dump(out, open(os.path.join(M.ROOT, "DATA", "E329_posthoc_P100_P400.json"), "w"), indent=1)
    print(json.dumps(rows), flush=True)
