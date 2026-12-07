"""
CLAUDE-DNUM E217 POST HOC (labelled; registered E217b F and E217c F are preserved in DATA/E217_origin_identifiability.json).
Diagnosed registration defects:
 D1 (E217b): n_t was treated as measurable regardless of amplitude. A tensor tilt can only be measured if tensors are detected,
     so n_t may discriminate i from j only if BOTH predicted r intervals lie above 2 sigma_r (r_min > 2 sigma_r).
     If one model predicts undetectable tensors, the discrimination must come from r itself.
 D2 (E217c): the 'full prior' n_t range (-0.1, 0.1) did not contain the ekpyrotic prediction (1.5, 2.0). A non-predictive
     mechanism must take the hull of every listed prediction (and the original prior); fixed to the union hull per observable.
P1  = E217b with D1 fixed.  P2 = E217c with D2 fixed (and D1).  P3 REPORTED: matrices recomputed.
"""
import json, os, itertools
import E217_origin_identifiability as E

M = {k: dict(v) for k, v in E.M.items()}
bh = "black-hole origin (DNUM mechanism 1)"
for k in E.FULL:
    lo = min(min(v[k][0] for v in M.values()), E.FULL[k][0]); hi = max(max(v[k][1] for v in M.values()), E.FULL[k][1])
    M[bh][k] = (lo, hi)


def ident(i, j, sig):
    best = ("none", 0.0)
    for k in sig:
        if k == "n_t" and not (M[i]["r"][0] > 2 * sig["r"] and M[j]["r"][0] > 2 * sig["r"]):
            continue
        s = E.gap(M[i][k], M[j][k]) / sig[k]
        if s > best[1]:
            best = (k, s)
    return best[1] > 2, best


out = dict(experiment="E217_posthoc", bh_hull=M[bh])
names = list(M)
for lab, sig in (("now", E.SIG_NOW), ("S4", E.SIG_S4)):
    out[f"identifiability_{lab}"] = {f"{i} | {j}": dict(zip(("identifiable", "best"), ident(i, j, sig))) for i, j in itertools.combinations(names, 2)}
I = lambda lab, a, b: ident(a, b, E.SIG_NOW if lab == "now" else E.SIG_S4)[0]
ek, lf, sf = "ekpyrotic / cyclic", "LCDM + single-field slow roll, large-field", "LCDM + single-field slow roll, small-field"
v = dict(P1=bool(not I("now", ek, lf) and not I("now", ek, sf) and I("S4", ek, lf) and not I("S4", ek, sf)),
         P1_best_S4_ek_lf=ident(ek, lf, E.SIG_S4)[1],
         P2=bool(all(not I(lab, bh, m) for lab in ("now", "S4") for m in names if m != bh)),
         P3_reported=True)
out["identifiable_pairs_S4"] = [k for k, x in out["identifiability_S4"].items() if x["identifiable"]]
out["non_identifiable_S4"] = [k for k, x in out["identifiability_S4"].items() if not x["identifiable"]]
out["verdict"] = v
print(json.dumps(v, default=str)); print("identifiable at S4:", *out["identifiable_pairs_S4"], sep="\n  ")
print("NOT identifiable at S4:", *out["non_identifiable_S4"], sep="\n  ")
json.dump(out, open(os.path.join(E.ROOT, "DATA", "E217_posthoc.json"), "w"), indent=1, default=str)
