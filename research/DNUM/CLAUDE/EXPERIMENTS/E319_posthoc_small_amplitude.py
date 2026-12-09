#!/usr/bin/env python3
"""E319 POST HOC (not registered; does not change any E319 verdict): efficiency of the heat-driven arm at strain ≤ 1 %,
obtained by lowering the drive ε at b̂ ∈ {0.2, 0.5}. Output DATA/E319_posthoc_small_amplitude.json"""
import json
from E319_shell_scaling import run, E319d
rows = []
for bh in (0.2, 0.5):
    for eps in (0.05, 0.02, 0.01, 0.005, 0.002):
        r = run(1.0, 1.0, 1.0, bh=bh, eps=eps, ncyc=800, tail=100)
        r["eps"] = eps
        rows.append(r)
        print(f"bh={bh} eps={eps} amp={r['amp']:.4f} eta={r['eta']:.3e} Phat={r['Phat']:.3e}", flush=True)
small = [r for r in rows if r["amp"] <= 0.01]
eta_s = max(r["eta"] for r in small) if small else None
d = E319d(eta_s) if small else None
json.dump(dict(label="POST HOC", rows=rows, eta_best_amp_le_0p01=eta_s, ceiling_at_that_eta=d), open("../../DATA/E319_posthoc_small_amplitude.json", "w"), indent=1, default=float)
print("eta(amp<=0.01) =", eta_s, d and [r["P_per_m_system"] for r in d["rows"]])
