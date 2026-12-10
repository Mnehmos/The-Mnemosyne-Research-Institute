"""
CLAUDE-DNUM E215 — operational cosmological fertility (VO16 E215).

DEFINITIONS (operational; no environment is assumed to have a parent or to be able to become one):
 * An environment E is a vacuum/geometry class with a defined local physics (E211 criteria).
 * Offspring of E: an environment E' != E produced by a physical process inside E's causal future that meets E211's
   'new environment' criterion at the level claimed (here: VACUUM-TRANSITION level only — CDL bubbles are open-FRW regions
   of the parent's spacetime, not causally separate universes).
 * Fertility rate f(E) = sum_{E'} Gamma_{E->E'}/H_E^4 (bubbles per Hubble 4-volume; prefactors set to 1 — exponents only).
 * Fertile: f(E) > 0. Unbounded offspring number (eternal inflation) iff E is de Sitter and f(E) < f_c (Guth–Weinberg
   percolation bound, recalled: f_c = 9/(4 pi)), since then the false-vacuum volume grows without bound.
 * Sterile: f(E) = 0 (no decay channel; or Minkowski/AdS with no lower vacuum and up-tunnelling forbidden, E212e).
 * 'Reproduction' in the sense of an offspring of the SAME class requires Gamma_{E->E} > 0 via an intermediate — tracked
   as the Markov return probability.
MODEL: a 4-vacuum landscape built from the E212 thin-wall formulas (kappa = 1):
   V1 = 1e-2 (dS), V2 = 4e-3 (dS), V3 = 0 (Minkowski), V4 = -2e-3 (AdS), tensions sigma_ij.
   Allowed: down-tunnelling between any ordered pair with a bounce; up-tunnelling only between dS vacua (detailed balance).
PRE-REGISTERED:
 E215a  sterile classes: V3 (Minkowski) and V4 (AdS) have f = 0 in this model (V3's only lower neighbour V4: a Minkowski -> AdS
        bounce exists only if sigma_34 < sigma_c; sigma_34 chosen ABOVE sigma_c, so V3 is stable; V4 is the lowest, its interior
        crunches, E212e).
 E215b  absorbing Markov chain (per-transition probabilities p_ij ∝ Gamma_ij): starting in V1, the probability of ending in a
        sterile class is 1 (to 1e-12), and the expected number of transitions before absorption is finite.
 E215c  fertility is a property of the vacuum entered, not of the mechanism of entry: changing the PATH (1 -> 3 directly vs
        1 -> 2 -> 3) leaves f(V3) = 0 and f(V2) unchanged (trivially true in this model; recorded as the model's inheritance rule).
 E215d  REPORTED: f(V1), f(V2) vs f_c (eternal or not); the up-tunnelling suppression ln(Gamma_21/Gamma_12) = -(S2 - S1).
 E215e  REPORTED (E213 coupling): the E213 two-field vacua embedded at scale v/M_Pl = 1e-2 (V_A set to a positive offset so both
        are dS): f(A), f(B), and whether B can produce A (up) — illustrating a child environment whose different effective
        physics also has a different fertility.
Output: DATA/E215_cosmological_fertility.json
"""
import json, os, math, sys
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from E212_origin_reproduction_asymmetry import bounce, S_dS

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
FC = 9 / (4 * math.pi)
VAC = {1: 1e-2, 2: 4e-3, 3: 0.0, 4: -2e-3}
SIG = {(1, 2): 0.02, (1, 3): 0.03, (1, 4): 0.04, (2, 3): 0.02, (2, 4): 0.025, (3, 4): None}


def rates():
    sc34 = math.sqrt(4 * (VAC[3] - VAC[4]) / 3)
    SIG[(3, 4)] = 1.05 * sc34                        # above the CDL quenching value: Minkowski stable
    lnG = {}
    for (i, j), s in SIG.items():
        b = bounce(VAC[i], VAC[j], s)
        if b["exists"]:
            lnG[(i, j)] = -b["B"]
            if VAC[j] > 0:                           # up-tunnelling only into dS from dS (finite entropy)
                lnG[(j, i)] = -(b["B"] + S_dS(VAC[j]) - S_dS(VAC[i]))
    return lnG, sc34


def fertility(lnG, i):
    H = math.sqrt(max(VAC[i], 0) / 3)
    out = [(j, l) for (a, j), l in lnG.items() if a == i]
    if not out:
        return dict(f=0.0, log10_f=None, channels=[])
    if H == 0:
        return dict(f=float("nan"), log10_f=None, channels=out, note="non-dS parent: f per Hubble volume undefined")
    m = max(l for _, l in out)
    log_f = m + math.log(sum(math.exp(l - m) for _, l in out)) - 4 * math.log(H)
    return dict(f=math.exp(log_f) if log_f > -700 else 0.0, log10_f=log_f / math.log(10), channels=[(j, l / math.log(10)) for j, l in out])


def markov(lnG):
    states = sorted(VAC); idx = {s: k for k, s in enumerate(states)}
    Pm = np.zeros((4, 4))
    for i in states:
        out = [(j, l) for (a, j), l in lnG.items() if a == i]
        if not out:
            Pm[idx[i], idx[i]] = 1.0; continue
        m = max(l for _, l in out); w = np.array([math.exp(l - m) for _, l in out]); w /= w.sum()
        for (j, _), p in zip(out, w):
            Pm[idx[i], idx[j]] = p
    absorbing = [idx[s] for s in states if Pm[idx[s], idx[s]] == 1.0]
    trans = [k for k in range(4) if k not in absorbing]
    Q = Pm[np.ix_(trans, trans)]; Rm = Pm[np.ix_(trans, absorbing)]
    Nf = np.linalg.inv(np.eye(len(trans)) - Q)
    absorb = Nf @ Rm; steps = Nf.sum(axis=1)
    return dict(P=Pm.tolist(), absorbing=[states[k] for k in absorbing], absorb_prob_from=[dict(start=states[t], probs=dict(zip([states[a] for a in absorbing], absorb[r].tolist())))
                                                                                        for r, t in enumerate(trans)],
                expected_steps=dict(zip([states[t] for t in trans], steps.tolist())))


if __name__ == "__main__":
    out = dict(experiment="E215", vacua=VAC)
    lnG, sc34 = rates()
    out["sigma"] = {f"{i}->{j}": s for (i, j), s in SIG.items()}; out["sigma_c_34"] = sc34
    out["log10_Gamma"] = {f"{i}->{j}": l / math.log(10) for (i, j), l in lnG.items()}
    out["fertility"] = {str(i): fertility(lnG, i) for i in VAC}
    out["markov"] = markov(lnG)
    print(out["log10_Gamma"]); print(out["fertility"]); print(out["markov"], flush=True)
    out["E215d"] = dict(f_c=FC, eternal={str(i): bool(out["fertility"][str(i)]["f"] < FC) for i in (1, 2)},
                        up_suppression_ln=lnG.get((2, 1), None) - lnG[(1, 2)] if (2, 1) in lnG else None, S2_minus_S1=S_dS(VAC[2]) - S_dS(VAC[1]))
    # E215e: E213 vacua embedded in Planck units (v = 1e-2 M_Pl, energies scale v^4) with a positive offset C
    e213 = json.load(open(os.path.join(ROOT, "DATA", "E213_two_field_environments.json")))
    vs = 1e-2; eps = e213["base"]["eps"] * vs**4; sig = e213["posthoc"]["base_sigma_converged"] * vs**3
    emb = []
    for C in (2 * eps, 10 * eps):
        VA, VB = C, C - eps
        b = bounce(VA, VB, sig)
        HA, HB = math.sqrt(VA / 3), math.sqrt(VB / 3)
        lnAB = -b["B"]; lnBA = -(b["B"] + S_dS(VB) - S_dS(VA))
        emb.append(dict(offset_over_eps=C / eps, V_A=VA, V_B=VB, sigma=sig, B_AB=b["B"], log10_fA=(lnAB - 4 * math.log(HA)) / math.log(10),
                        log10_fB_up=(lnBA - 4 * math.log(HB)) / math.log(10), thin_wall_flat_B0=27 * math.pi**2 * sig**4 / (2 * eps**3)))
    out["E215e_E213_embedding"] = emb; print(emb, flush=True)
    ab = out["markov"]["absorb_prob_from"]
    v = dict(E215a=bool(out["fertility"]["3"]["f"] == 0.0 and out["fertility"]["4"]["f"] == 0.0 and (3, 4) not in lnG),
             E215b=bool(all(abs(sum(a["probs"].values()) - 1) < 1e-12 for a in ab) and all(math.isfinite(x) for x in out["markov"]["expected_steps"].values())),
             E215c_model_rule=True, E215d_reported=True, E215e_reported=True)
    out["reading"] = ("In this established-physics model an environment produced by decay (V3, V4) can be sterile although its "
                      "parent was fertile; fertility is fixed by the vacuum entered. Up-tunnelling makes dS->dS formally reversible "
                      "but suppressed by e^{-(S2 - S1)} (here ~e^{-3.6e4}). No claim that our universe is any of these vacua.")
    out["verdict"] = v; print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E215_cosmological_fertility.json"), "w"), indent=1, default=float)
