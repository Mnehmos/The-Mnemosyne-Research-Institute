"""Combine pop_sim_results.json and lens_sim_results.json into per-volume P(exists) vs P(detectable).
Binary-companion fraction calibrated so that the simulated DR4 binary channels reproduce the 5 solid DR4 BH
binaries within 0.6 kpc (Gaia Collab. 2026, arXiv:2612.04279, read), Poisson 90% range 1.97-10.51, with an
extra pipeline/vetting efficiency eta in [0.3, 1] (assumption)."""
import json, numpy as np
P = json.load(open("pop_sim_results.json")); L = json.load(open("lens_sim_results.json"))["results"]
R_ = [3.07, 10, 15, 25, 50, 100, 200]
out = {}
print("| model | R (pc) | N exist | P(>=1 exists) | F_bin (cal.) | N det binary | N det isolated (blind lens + radio-PM + photo-lens) | P(>=1 detectable) | targeted-lens completeness |")
print("|---|---|---|---|---|---|---|---|---|")
for m in ["low", "fiducial", "high"]:
    c600 = P[f"{m}|600"]
    Fc = 5/(c600["N_exist"]*c600["binary_any"])
    Flo, Fhi = 1.97/(c600["N_exist"]*c600["binary_any"]), 10.51/(c600["N_exist"]*c600["binary_any"])/0.3
    for R in R_:
        p = P[f"{m}|{R}"]; l = L[f"{m}|{R}"]
        N = p["N_exist"]
        nb = N*Fc*p["binary_any"]; nb_hi = N*Fhi*p["binary_any"]
        ci = N*(l["P_blind"] + p["radio_pm"] + p["photo_lens_10yr"])
        Pd = 1 - np.exp(-(nb + ci)); Pd_hi = 1 - np.exp(-(nb_hi + ci))
        out[f"{m}|{R}"] = dict(N_exist=N, P_exist=p["P_ge1_exist"], F_bin=Fc, F_bin_range=[Flo, Fhi], N_det_binary=nb,
                               N_det_binary_upper=nb_hi, N_det_isolated=ci, P_detectable=Pd, P_detectable_upper=Pd_hi,
                               lens_blind=l["P_blind"], lens_targeted=l["P_targeted"], radio_pm=p["radio_pm"], photo=p["photo_lens_10yr"],
                               binary_cond=p["binary_any"])
        print(f"| {m} | {R} | {N:.3g} | {p['P_ge1_exist']:.3f} | {Fc:.2e} ({Flo:.1e}-{Fhi:.1e}) | {nb:.2g} (<= {nb_hi:.2g}) | {ci:.2g} | {Pd:.3f} (<= {Pd_hi:.3f}) | {l['P_targeted']:.3g} |")
json.dump(out, open("summary.json", "w"), indent=1)
# DR4 consistency inside 200 pc: predicted detected binaries vs observed (1 DR4 catalogue BH at ~200 pc: BH21)
for m in ["low", "fiducial", "high"]:
    o = out[f"{m}|200"]; print(m, "predicted DR4-like binary detections <200 pc:", round(o["N_det_binary"], 2), "observed: 1 (BH21 at 201.6 pc, boundary) [+ BH27 at 129 pc, found outside the NSS pipeline]")
