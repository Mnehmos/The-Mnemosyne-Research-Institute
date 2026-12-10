"""
CLAUDE-DNUM E292 — cosmogenesis trilemma matrix (CP39; registered in CLAUDE/VALIDATION/CP39_preregistration.md, commit 79be6cc).
Each architecture with Claude-lineage data (CP25–CP39) is scored on
  FORMATION   spontaneous emergence of a macroscopic geometry/environment structure from a state that does not contain it,
  PERSISTENCE that structure survives under the same dynamics (not by freezing: freezing is marked T*),
  LOCALITY    effective causal locality emerges (finite-range propagation / finite spectral dimension) — 'imposed' if built in,
as T / F / NT (not tested) / T* (by freezing) / IMP (imposed by construction). Evidence cites data files; this script checks that
each cited file exists and that the cited key has the stated value, so the matrix cannot silently drift from the data.
Success criterion (registered): a row with T in all three, with nothing imposed. H39-0 stands unless such a row exists.
Output: DATA/E292_trilemma.json
"""
import json, os
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def get(f, path):
    d = json.load(open(os.path.join(ROOT, "DATA", f)))
    for k in path: d = d[k]
    return d


ROWS = [
    dict(arch="Cycle (2-regular) switch geometry, normalised H = −K0 A/N (CP37 E251, CP38 E264/E271)",
         F="F", P="F", L="F", note="ground-state P_conn ∝ N^(−1/2); split rate K0²/4; shortcuts (E270)",
         checks=[("E271_273_extensive_geometry.json", ["E271b_fits", "P_conn", "pass", "M2"], True)]),
    dict(arch="Intrinsic-local switch rules (CP38 E267)", F="F", P="T", L="IMP",
         note="component number conserved exactly (theorem): cannot form environments; locality is the definition",
         checks=[]),
    dict(arch="Background-local switches + DNUM penalty, N = 128 (CP38 E268/E269)", F="F", P="T", L="IMP",
         note="120/120 ramps end with one component; locality from a fixed embedding ring", checks=[]),
    dict(arch="Higher-dimensional regular switch graphs (CP39 E283/E284)", F="NT", P="F", L="F",
         note="k_min = L^(d−1) but t* shrinks with N; exact dynamics microcanonical; uniform switching destroys distances",
         checks=[("E283_torus_bounds.json", ["E283b"], True), ("E284_markov.json", ["E284c"], True),
                 ("E284_dynamical_fragmentation.json", ["E284b_protection_any"], False)]),
    dict(arch="Matter-coupled cycle geometry (BO, HCB-P/HCB-π/FP) (CP39 E285)", F="F", P="F", L="F",
         note="π-flux raises P_conn 1.7× but N^(−1/2) persists", checks=[("E285_matter_geometry.json", ["H39_2"], False)]),
    dict(arch="Relational intrinsic-energy graph model E_loc (CP39 E286/E287)", F="F", P="T*", L="T (torus) / partial (annealed)",
         note="zero-energy set contains fragmented unions (theorem); annealing 0/18 reach E = 0; torus persists 24/24 because min barrier 8 ≫ T (frozen)",
         checks=[("E286_287_locality.json", ["E287a_pass"], True), ("E286_287_locality.json", ["E287b_pass"], False)]),
    dict(arch="QGC17 models (audited, CP38 E266)", F="NT", P="F", L="NT", note="corrected survival 0/200", checks=[]),
    dict(arch="DNUM scalar field, 1+1D quench ecology (CP35 E232, CP38 E280, CP39 E290)", F="T (environments)", P="F", L="IMP",
         note="domains form spontaneously but coarsen; space-time and locality are a fixed lattice background",
         checks=[("E290_291_cycles.json", ["verdict", "E290a_regulation"], False)]),
    dict(arch="DNUM radial/2D domains (CP38 E276, CP39 E289d)", F="NT", P="F", L="IMP", note="curvature collapse t_c ≈ 32 at R0 = 25 regardless of trapped radiation",
         checks=[("E289_radiation_shell.json", ["E289d_any_halted"], False)]),
    dict(arch="Three-vacuum reflective wall (CP38 E275, CP39 E288)", F="NT", P="NT", L="IMP", note="recoil reversal only; no ensemble selection run",
         checks=[("E288_recoil_independent.json", ["n_reversed_above"], 12)]),
    dict(arch="Idealised thin shell + trapped radiation (CP39 E289a/b)", F="NT", P="T (flat, O(G))", L="IMP",
         note="stable radius for a < a_c; not a field-theory or full-GR result; DNUM in-band pressure infeasible (E289c)",
         checks=[("E289_radiation_shell.json", ["E289a"], True)]),
    dict(arch="Gravitating junctions / Nariai (CP37 E259, CP38 E277)", F="NT", P="F (unstable static wall)", L="IMP", note="standard GR", checks=[]),
]


if __name__ == "__main__":
    bad = []
    for r in ROWS:
        for f, path, val in r["checks"]:
            got = get(f, path)
            if got != val: bad.append((r["arch"], f, path, got, val))
    success = [r["arch"] for r in ROWS if r["F"].startswith("T") and r["P"] == "T" and r["L"] == "T"]
    out = dict(experiment="E292", rows=ROWS, check_failures=bad, rows_meeting_criterion=success, H39_0_stands=not success)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E292_trilemma.json"), "w"), indent=1)
    print("check failures:", bad); print("rows meeting criterion:", success)
