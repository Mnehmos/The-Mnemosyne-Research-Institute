"""
CLAUDE-DNUM E211 — comparative cosmogenesis taxonomy (VO16 E211). A classification, not a computation; literature is
RECALLED (unread) unless a DNUM experiment is cited. Every entry separates the level reached under ESTABLISHED physics from the
level claimed in speculative versions.

LEVELS of 'new cosmological environment' (operational, increasing strength):
 L0 ordinary expansion — an expanding congruence (theta > 0) continuous with an earlier phase of the same region/vacuum.
 L1 re-expansion into the parent — an expanding region in causal contact with the parent after formation (E200 class B, E210 D_p).
 L2 vacuum transition — a region whose dimensionless low-energy physics differs (E213) but which lies inside the parent's
    spacetime (CDL bubble interior: open FRW in the parent's causal future, E212).
 L3 distinct spacetime region — an expanding region with no causal curve to or from the parent's region after formation
    (event-horizon or topological separation; E200 class A).
 L4 no-parent origin — an environment with no prior classical spacetime (no-boundary / tunnelling from nothing / emergent).
PRE-REGISTERED:
 E211a  for every mechanism, established_level <= claimed_level (as integers L0..L4) — consistency of the table.
 E211b  only mechanisms whose formation has no prior classical spacetime are assigned L4.
 E211c  every mechanism names (i) what would count as its new environment, (ii) the DNUM experiments bearing on it or
        'not computed', (iii) at least one obstruction or open problem, (iv) an observable handle or 'none identified' (E217).
Output: DATA/E211_cosmogenesis_taxonomy.json
"""
import json, os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
T = [
    dict(mechanism="1. Gravitational collapse with interior bounce (black-hole cosmogenesis; Popławski EC, Smolin CNS, qOS)",
         new_environment="expanding region beyond a trapped surface, causally separated from the parent exterior",
         established_level=0, claimed_level=3, no_prior_spacetime=False,
         dnum=["E154–E210 (CP28–CP33)", "E205 (heuristic Planckian windows only)", "E206 (qOS reading)", "E200/E210 (causal classes)"],
         obstructions=["EC spin-fluid ill-posed (averaged) / finite-rate unstable (microscopic proxy, E197/E208)",
                       "inner-horizon instability budget (E195–E207)", "junction obstruction X30; classes A/B/D_p (E200/E210)",
                       "no controlled formation route; windows heuristic and Planckian (E205)"],
         observable="none identified (no mapping to n_s, r, f_NL derived; E217)"),
    dict(mechanism="2. Quantum-geometric bounce (effective LQC; other bouncing cosmologies)",
         new_environment="none by itself: the same universe continued through a bounce (temporal succession)",
         established_level=0, claimed_level=0, no_prior_spacetime=False,
         dnum=["E198", "E209"], obstructions=["perturbation-scheme dependence (DA signature change vs DM/HY, E209)", "trans-Planckian modes"],
         observable="large-scale power modifications if the bounce is near the onset of inflation (E217)"),
    dict(mechanism="3. Vacuum bubble nucleation (Coleman–De Luccia; Hawking–Moss)",
         new_environment="open-FRW interior of a different vacuum",
         established_level=2, claimed_level=2, no_prior_spacetime=False,
         dnum=["E199", "E212", "E213", "E214", "E215"], obstructions=["rate exponentially small; gravitational quenching (E212d)"],
         observable="spatial curvature Omega_k > 0; bubble-collision signatures (E217)"),
    dict(mechanism="4. Quantum tunnelling between geometries (Farhi–Guth–Guven; Fischler–Morgan–Polchinski baby universes)",
         new_environment="inflating region that pinches off behind a horizon",
         established_level=1, claimed_level=3, no_prior_spacetime=False,
         dnum=["E157–E160 (FGG-type shells)", "E185/E200/E210"],
         obstructions=["classically requires an initial singularity under NEC (Farhi–Guth 1987, recalled)",
                       "semiclassical tunnelling amplitude and its interpretation disputed (recalled)"],
         observable="none for the parent; child observables as for inflation"),
    dict(mechanism="5. Cyclic cosmologies (ekpyrotic/cyclic; conformal cyclic cosmology)",
         new_environment="successive eras of one spacetime (L0); CCC identifies conformally rescaled eras",
         established_level=0, claimed_level=3, no_prior_spacetime=False, dnum=["not computed"],
         obstructions=["entropy growth across cycles (recalled Tolman problem)", "bounce/transition physics not established",
                       "CCC 'Hawking point' claims disputed (recalled)"],
         observable="r ≈ 0, possibly |f_NL| = O(1–10) (ekpyrotic, recalled); concentric low-variance circles (CCC, disputed)"),
    dict(mechanism="6. Emergent spacetime / no-parent origin (Hartle–Hawking no-boundary; Vilenkin tunnelling; string gas; GFT condensates)",
         new_environment="a classical spacetime emerging where none existed",
         established_level=0, claimed_level=4, no_prior_spacetime=True,
         dnum=["E216 (controlled emergent-geometry models only)"],
         obstructions=["the measure/interpretation of the wavefunction of the universe is unsettled (recalled)",
                       "no controlled model of 3+1 cosmological emergence"],
         observable="string gas: blue tensor tilt n_t > 0 (recalled); no-boundary: preference for few e-folds without volume weighting (recalled)"),
    dict(mechanism="7. Eternal inflation pockets (Guth, Vilenkin, Linde)",
         new_environment="pocket universes separated by inflating regions (event-horizon separated)",
         established_level=2, claimed_level=3, no_prior_spacetime=False, dnum=["E212", "E215 (eternal-inflation criterion f < f_c)"],
         obstructions=["measure problem (recalled)", "past incompleteness (Borde–Guth–Vilenkin, recalled)"],
         observable="Omega_k (if pocket is a CDL bubble); bubble collisions"),
    dict(mechanism="8. Euclidean wormholes / baby universes fixing constants (Coleman 1988 alpha-parameters)",
         new_environment="baby universes affecting the parent's effective constants (no expanding child required)",
         established_level=0, claimed_level=2, no_prior_spacetime=False, dnum=["not computed"],
         obstructions=["status of Euclidean wormholes in quantum gravity unsettled (recalled)"],
         observable="effective constants (no time variation predicted)"),
]

if __name__ == "__main__":
    v = dict(E211a=all(t["established_level"] <= t["claimed_level"] for t in T),
             E211b=all((t["claimed_level"] == 4) == t["no_prior_spacetime"] for t in T),
             E211c=all(t["new_environment"] and t["dnum"] and t["obstructions"] and t["observable"] for t in T))
    out = dict(experiment="E211", levels={"L0": "ordinary expansion", "L1": "re-expansion into the parent", "L2": "vacuum transition",
                                          "L3": "distinct spacetime region", "L4": "no-parent origin"},
               table=T, verdict=v,
               summary=dict(established_max_level=max(t["established_level"] for t in T),
                            reaching_L3_established=[t["mechanism"] for t in T if t["established_level"] >= 3]),
               reading=("Under established physics no mechanism in the table reaches L3 (a causally distinct new spacetime region); "
                        "vacuum transitions (L2) are established in principle (CDL) but are regions of the parent's spacetime. "
                        "Inability to exclude L3/L4 mechanisms is not evidence for them (VO16)."))
    print(json.dumps(v), out["summary"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E211_cosmogenesis_taxonomy.json"), "w"), indent=1)
