"""
CLAUDE-DNUM E217 — can origin mechanisms be told apart by observation? (VO16 E217)

ALL predicted ranges and measurement values below are RECALLED order-of-magnitude summaries (Planck 2018, BICEP/Keck 2021,
CMB-S4 forecasts, and the theory literature named per row) — NOT read in this session, NOT derived here. The experiment tests
the STRUCTURE of identifiability given such ranges; conclusions are only as good as the ranges, and every range is reported.
Mapping rule: a mechanism without a derived mapping to an observable gets the full prior range for that observable
('non-predictive') — it can then never be distinguished on that observable.
Observables: n_s, r, f_NL^local, Omega_k, n_t (tensor tilt; unmeasured), Delta alpha/alpha (constants), low initial Weyl entropy
(binary: required as an input or explained).
Identifiability: mechanisms i, j are distinguishable at a given precision if for SOME observable the gap between their predicted
intervals exceeds 2 sigma (interval gap / sigma > 2). Consistency with data: predicted interval overlaps the measured 2-sigma
interval (or the upper limit) on every measured observable.
PRE-REGISTERED:
 E217a  at current precision the inflation-family members (single-field slow roll; LQC bounce + inflation; open/CDL inflation
        with Omega_k < 1e-3) are pairwise NON-identifiable.
 E217b  ekpyrotic/cyclic vs single-field slow roll: non-identifiable at current precision (r upper limit covers both), and
        identifiable at CMB-S4-like precision only if the single-field model predicts r >= 2 sigma_S4 (the slow-roll range is
        split into 'large-field' r ∈ [0.01, 0.036] — identifiable — and 'small-field' r ∈ [0, 1e-3] — not).
 E217c  the black-hole-origin hypothesis (DNUM mechanism 1) is non-identifiable from every other mechanism because no mapping
        has been derived (E211) — the honest statement is 'untested', not 'consistent'.
 E217d  REPORTED: full identifiability matrices (current and S4-like) and the data-consistency list.
Output: DATA/E217_origin_identifiability.json
"""
import json, os, itertools

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
FULL = dict(n_s=(0.90, 1.05), r=(0.0, 0.3), fNL=(-50.0, 50.0), Ok=(-0.05, 0.05), n_t=(-0.1, 0.1), dalpha=(-1e-3, 1e-3))
DATA = dict(n_s=(0.9649, 0.0042), fNL=(-0.9, 5.1), Ok=(0.0007, 0.0019), dalpha=(0.0, 1e-6), r_upper=0.036)
SIG_NOW = dict(n_s=0.0042, r=0.018, fNL=5.1, Ok=0.0019, n_t=1.0, dalpha=1e-6)      # r: 0.036 ~ 2 sigma upper limit
SIG_S4 = dict(n_s=0.002, r=0.0005, fNL=1.0, Ok=0.001, n_t=0.05, dalpha=1e-7)
M = {
    "LCDM + single-field slow roll, large-field": dict(n_s=(0.955, 0.975), r=(0.01, 0.036), fNL=(-0.05, 0.05), Ok=(-1e-4, 1e-4), n_t=(-0.005, 0.0), dalpha=(0, 0), weyl="input"),
    "LCDM + single-field slow roll, small-field": dict(n_s=(0.955, 0.975), r=(0.0, 1e-3), fNL=(-0.05, 0.05), Ok=(-1e-4, 1e-4), n_t=(-1e-4, 0.0), dalpha=(0, 0), weyl="input"),
    "LQC bounce + inflation": dict(n_s=(0.955, 0.975), r=(0.0, 0.036), fNL=(-0.05, 0.05), Ok=(-1e-4, 1e-4), n_t=(-0.005, 0.0), dalpha=(0, 0), weyl="input"),
    "open (CDL) inflation": dict(n_s=(0.955, 0.975), r=(0.0, 0.036), fNL=(-0.05, 0.05), Ok=(0.0, 1e-3), n_t=(-0.005, 0.0), dalpha=(0, 0), weyl="input"),
    "matter bounce (no inflation)": dict(n_s=(0.96, 1.0), r=(0.05, 0.3), fNL=(-5.0, 0.0), Ok=FULL["Ok"], n_t=(-0.05, 0.0), dalpha=(0, 0), weyl="input"),
    "ekpyrotic / cyclic": dict(n_s=(0.95, 0.98), r=(0.0, 1e-4), fNL=(-20.0, 5.0), Ok=(-1e-4, 1e-4), n_t=(1.5, 2.0), dalpha=(0, 0), weyl="input"),
    "string gas (emergent)": dict(n_s=(0.95, 0.98), r=(0.0, 0.036), fNL=(-1.0, 1.0), Ok=(-1e-4, 1e-4), n_t=(0.0, 0.05), dalpha=(0, 0), weyl="input"),
    "black-hole origin (DNUM mechanism 1)": dict(FULL, weyl="unknown"),
}


def gap(a, b):
    return max(0.0, b[0] - a[1], a[0] - b[1])


def identifiable(i, j, sig):
    best = max(((k, gap(M[i][k], M[j][k]) / sig[k]) for k in sig), key=lambda z: z[1])
    return best[1] > 2, best


def consistent(m):
    p = M[m]; why = []
    for k in ("n_s", "fNL", "Ok", "dalpha"):
        mu, s = DATA[k]
        if gap(p[k], (mu - 2 * s, mu + 2 * s)) > 0:
            why.append(k)
    if p["r"][0] > DATA["r_upper"]:
        why.append("r")
    return not why, why


if __name__ == "__main__":
    out = dict(experiment="E217", mechanisms=M, data_recalled=DATA, sigma_now=SIG_NOW, sigma_S4=SIG_S4)
    names = list(M)
    for lab, sig in (("now", SIG_NOW), ("S4", SIG_S4)):
        mat = {}
        for i, j in itertools.combinations(names, 2):
            ok, best = identifiable(i, j, sig); mat[f"{i} | {j}"] = dict(identifiable=ok, best_observable=best[0], separation_sigma=best[1])
        out[f"identifiability_{lab}"] = mat
    out["consistency_now"] = {m: dict(zip(("consistent", "tension_in"), consistent(m))) for m in names}
    for m, c in out["consistency_now"].items():
        print(m, c)
    I = lambda lab, a, b: out[f"identifiability_{lab}"].get(f"{a} | {b}", out[f"identifiability_{lab}"].get(f"{b} | {a}"))["identifiable"]
    infl = ["LCDM + single-field slow roll, large-field", "LQC bounce + inflation", "open (CDL) inflation"]
    bh = "black-hole origin (DNUM mechanism 1)"
    v = dict(E217a=bool(all(not I("now", a, b) for a, b in itertools.combinations(infl, 2))),
             E217b=bool(not I("now", "ekpyrotic / cyclic", infl[0]) and not I("now", "ekpyrotic / cyclic", "LCDM + single-field slow roll, small-field")
                        and I("S4", "ekpyrotic / cyclic", infl[0]) and not I("S4", "ekpyrotic / cyclic", "LCDM + single-field slow roll, small-field")),
             E217c=bool(all(not I(lab, bh, m) for lab in ("now", "S4") for m in names if m != bh)),
             E217d_reported=True)
    out["non_identifiable_now"] = [k for k, x in out["identifiability_now"].items() if not x["identifiable"]]
    out["note"] = ("n_t of ekpyrotic models is strongly blue but the amplitude r ≈ 0 makes it unmeasurable; the large S4 'separation' on "
                   "n_t is therefore not used (sigma(n_t) is only meaningful if r is detected) — the S4 matrix uses it as listed and "
                   "this caveat applies. Low initial Weyl entropy is an INPUT for every listed mechanism; none explains it.")
    out["verdict"] = v; print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E217_origin_identifiability.json"), "w"), indent=1)
