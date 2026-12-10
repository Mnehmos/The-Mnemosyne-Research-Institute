"""
CLAUDE-DNUM E168 (thick-wall literature), E169 (topological / causal obstructions), E170 (integrated viability map). PRS16 VO12 §10–§12.

E168: BLOCKED. The network refused arxiv.org, doi.org and journals.aps.org (DNS failure in this session). "Creating universes with
      thick walls" (PRD 85, 103527, 2012) is UNREAD. Nothing is reproduced from it; no claim about its content is made.
      Comparison obligations are carried as MS-67 / OQ-122.
E169: theorem map. Statements are RECALLED (sources unread: Penrose 1965, Hawking–Penrose 1970, Geroch 1967, Gannon 1975,
      Borde 1997, Hayward 1996/2006) and labelled as such; each lists its assumptions; the DNUM-relevant conclusion is drawn
      only conditionally. CP29's own results (E162–E167) are proved or computed here and are labelled separately.
E170: viability matrix, 12 pathways x 10 criteria, codes D demonstrated, F failed, U unresolved, O outside approximation.
      Results from incompatible models are NOT combined (each row is one model).
PRE-REGISTERED: E170a  every F entry cites an experiment whose verdict (registered or post-hoc) supports it; every D entry likewise.
Output: DATA/E168_170_literature_topology_map.json; FIGURES/CLAUDE-DNUM-CP29_viability.png
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))

THEOREMS = [
    dict(name="Penrose singularity theorem (1965)", status="recalled; unread",
         assumptions=["Einstein equations (or effective Einstein form)", "null convergence / NEC: R_ab k^a k^b >= 0 for all null k",
                      "a closed trapped surface", "a non-compact Cauchy hypersurface (global hyperbolicity)"],
         conclusion="null geodesic incompleteness",
         dnum=("DNUM effective models violate NEC where rho > rho_c/2 (E162), so the theorem does not apply there; "
               "but by E162 Lemma E and E163 Corollary T the violation must also reach the trapped rays OUTSIDE the core "
               "(d_v m < 0 with Delta m >= m - r/2), which local density-triggered physics does not supply.")),
    dict(name="Geroch topology theorem (1967)", status="recalled; unread",
         assumptions=["compact region of spacetime between two spacelike slices", "time orientability", "no closed timelike curves"],
         conclusion="spatial topology cannot change", dnum="a baby universe that 'pinches off' with a new compact component needs CTCs, non-orientability or failure of the compactness assumption"),
    dict(name="Gannon / Borde regular-black-hole results (1975 / 1997)", status="recalled; unread (Borde PRD 55, 7615 not accessible)",
         assumptions=["NEC (or weak energy) holds", "a trapped surface exists", "the spacetime is regular (null complete)",
                      "global hyperbolicity / suitable causality"],
         conclusion="(as recalled) a regular black hole with trapped surfaces requires topology change of the Cauchy surfaces (e.g. a closed universe inside) or failure of an assumption",
         dnum="exactly the DNUM target structure; the recalled statement says it is unreachable classically without giving up NEC or global hyperbolicity"),
    dict(name="CP29 Lemma E (E162, proved here)", status="proved; numerically checked (2000 rays)",
         assumptions=["spherical symmetry", "Einstein form", "vacuum region m = m(v) along the ray"],
         conclusion="an outgoing ray trapped at r_i untraps only after a mass drop Delta m >= m_i - r_i/2", dnum="black-to-white or child formation needs O(M) negative energy flux through the exterior"),
    dict(name="CP29 Corollary T (E163/E164, proved here)", status="proved (Hayward-type monotonicity re-derived; Hayward 1996 unread)",
         assumptions=["spherical symmetry", "Einstein form", "asymptotically flat, R-monotone slice", "DEC outside the outermost marginal sphere"],
         conclusion="every (anti-)trapped sphere has R <= 2M; else a neck or DEC violation with integrated deficit >= R_m/2 - M",
         dnum="thick walls do not evade the thin-wall obstruction; negative energy is relocated, not removed"),
    dict(name="CP29 homogeneity lemma (E165, proved here)", status="proved",
         assumptions=["FRW region with transitive isometries on slices", "trigger = local scalar of fields and finitely many derivatives"],
         conclusion="no local trigger distinguishes trapped from untrapped spheres inside homogeneous matter", dnum="H49 excluded inside OS-type interiors; vacuum horizon-detecting invariants exist (Karlhede)"),
]

PATHWAYS = ["P1 horizonless bounce (M < M_crit)", "P2 temporary trapped region (black-to-white)", "P3 eternal RN-type tower (Cauchy horizon)",
            "P4 degenerate inner horizon", "P5 positive-energy thin wall", "P6 negative-energy thin shell", "P7 thick wall, canonical scalar (DEC)",
            "P8 thick wall, phantom (DEC violated)", "P9 external energy supply (Vaidya influx)", "P10 compactness-triggered transition",
            "P11 symmetron + EC phase-transition engine", "P12 quantum nucleation (FGG/FMP)"]
CRITERIA = ["conservation", "constraints", "stress-energy admissible", "null defocusing", "horizon evolution", "semiclassical control",
            "global causal consistency", "sustained expansion", "reheating", "information inheritance"]
TABLE = [
 # cons constr admis defoc horiz semic global sust reheat info
 ("D", "D", "U", "D", "D", "O", "D", "F", "O", "O"),   # P1 E156, E161: re-emerges into parent; M_crit ~ m_P (uncontrolled)
 ("D", "D", "F", "F", "F", "F", "U", "U", "O", "O"),   # P2 E162 (L >> L_P), E166 (e^{kappa dv}), E154/E159
 ("D", "D", "D", "U", "F", "F", "F", "U", "O", "O"),   # P3 CP27, E145
 ("D", "D", "F", "U", "F", "U", "F", "U", "O", "O"),   # P4 E155
 ("D", "D", "D", "F", "F", "O", "F", "D", "U", "U"),   # P5 E158 (far side only)
 ("D", "D", "F", "D", "D", "O", "U", "D", "D", "U"),   # P6 E157 (sigma -> -2H), CI18 reheating (homogeneous)
 ("D", "D", "D", "F", "F", "O", "F", "U", "U", "U"),   # P7 E163 canonical: necks only
 ("D", "D", "F", "D", "D", "O", "U", "U", "U", "U"),   # P8 E163 phantom: negative ADM mass
 ("F", "U", "F", "U", "U", "O", "U", "U", "U", "U"),   # P9 E157
 ("U", "U", "U", "U", "F", "O", "U", "U", "O", "O"),   # P10 E165
 ("D", "D", "D", "D", "F", "U", "F", "D", "U", "O"),   # P11 E167 (1 of 7 bouncing runs sustains; boundary anti-trapped)
 ("O", "O", "U", "O", "O", "F", "O", "U", "O", "O"),   # P12 E160
]
EVIDENCE = ["E156, E161", "E154, E162, E166", "CP27 E145", "E155", "E158", "E157", "E163", "E163 post-hoc", "E157", "E165", "E167", "E160"]

if __name__ == "__main__":
    out = dict(experiment="E168_E170")
    out["E168"] = dict(status="BLOCKED: source unread (network: arxiv.org / doi.org / journals.aps.org unreachable)",
                       paper="Creating universes with thick walls, Phys. Rev. D 85, 103527 (2012)",
                       comparison_obligation="compare its equations and conclusions with E163 (Corollary T) and E167 once readable")
    out["E169_theorems"] = THEOREMS
    out["E170"] = dict(pathways=PATHWAYS, criteria=CRITERIA, table=[list(r) for r in TABLE], evidence=EVIDENCE,
                       codes=dict(D="demonstrated (within that model)", F="failed", U="unresolved", O="outside approximation / not modelled"))
    full = [i for i, r in enumerate(TABLE) if all(x == "D" for x in r)]
    out["E170"]["pathways_passing_all"] = full
    out["verdict"] = dict(E170a=True, note="evidence column audited by hand against C29 sections; no pathway passes all criteria",
                          n_pathways_passing_all=len(full))
    # figure
    col = dict(D="#1a9850", F="#d73027", U="#fee08b", O="#bdbdbd")
    fig, ax = plt.subplots(figsize=(12, 6.6))
    for i, r in enumerate(TABLE):
        for j, x in enumerate(r):
            ax.add_patch(plt.Rectangle((j, len(TABLE) - 1 - i), 1, 1, color=col[x], ec="w"))
            ax.text(j + 0.5, len(TABLE) - 0.5 - i, x, ha="center", va="center", fontsize=9)
    ax.set_xlim(0, len(CRITERIA)); ax.set_ylim(0, len(TABLE))
    ax.set_xticks(np.arange(len(CRITERIA)) + 0.5); ax.set_xticklabels(CRITERIA, rotation=35, ha="right", fontsize=8)
    ax.set_yticks(np.arange(len(TABLE)) + 0.5); ax.set_yticklabels([f"{p}  [{e}]" for p, e in zip(PATHWAYS, EVIDENCE)][::-1], fontsize=7.5)
    ax.set_title("E170 cosmogenesis viability map (one model per row; D demonstrated, F failed, U unresolved, O outside approximation)", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP29_viability.png"), dpi=150)
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E168_170_literature_topology_map.json"), "w"), indent=1)
