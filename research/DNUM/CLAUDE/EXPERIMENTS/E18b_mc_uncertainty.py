"""CLAUDE-DNUM E18b — seed-to-seed spread of the escaping mean gain X_out (Theta_e 8.43, gamma 8.905)
for E14's run() (rejection MJ sampler, 1e6 photons) over 8 seeds, three seed fields.
Quantifies the Monte Carlo uncertainty quoted in CP03/CP04. Output: DATA/E18b_mc_uncertainty.json"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from E14_double_doppler import run
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
res = {}
for il in ["inward_beam", "inward_lambertian", "isotropic"]:
    x = [run(8.905352640242407, 8.43, il, n=1_000_000, seed=s)["X_out"] for s in range(1, 9)]
    res[il] = dict(values=x, mean=float(np.mean(x)), sd=float(np.std(x, ddof=1)), sem=float(np.std(x, ddof=1) / np.sqrt(len(x))))
    print(il, res[il], flush=True)
json.dump(res, open(os.path.join(ROOT, "DATA", "E18b_mc_uncertainty.json"), "w"), indent=1)
