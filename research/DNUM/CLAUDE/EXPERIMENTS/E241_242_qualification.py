"""
CLAUDE-DNUM E241–E242 — comparative cosmogenesis matrix and publication qualification (VO18 P4).
E241: the seven mechanisms named in VO18, each with established vs claimed level (E211 scale L0–L4; 'n/a' where the model has no
      spacetime), whether what forms is an ORDINARY PHYSICAL DOMAIN inside the parent spacetime or a SEPARATE COSMOLOGICAL SPACETIME,
      and the CP35 evidence.
 E241a  no mechanism reaches L3 or L4 under established physics (as in E211).
 E241b  'coupled environmental selection' and 'vacuum transitions' are classed as ordinary domains (forms_separate_spacetime False).
 E241c  every row cites DNUM experiments or 'not computed' and at least one obstruction.
E242: matrix update (E228 rows carried forward unchanged; CP35 rows appended; QGC lineage kept separate — only Claude's checks).
 E242a  potentially-original count (categories 4 + 5) unchanged at 9; radiation-pressure selection NOT claimed as original.
 E242b  every CP35 row has an allowed access label.
 E242c  category-7 rows increase by exactly 2 (C34 near-Nariai written derivation; CL-239 'selection is radiation-driven').
Output: DATA/E241_242_qualification.json
"""
import json, os
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
M = [
    dict(mechanism="Gravitational collapse (black-hole interior bounce)", established="L0", claimed="L3", separate_spacetime_established=False,
         dnum=["E154–E210", "E220 (qOS ordering proof)", "E221/E231 (near-Nariai access)"], obstructions=["inner-horizon instability", "junction obstruction", "no controlled formation route"]),
    dict(mechanism="Quantum geometric bounces (effective LQC)", established="L0", claimed="L0", separate_spacetime_established=False,
         dnum=["E198", "E209"], obstructions=["perturbation-scheme dependence"]),
    dict(mechanism="Vacuum transitions (CDL / Hawking–Moss bubbles)", established="L2", claimed="L2", separate_spacetime_established=False,
         dnum=["E199", "E212–E215", "E222/E231d (expected vs almost-sure growth)"], obstructions=["exponentially small rates", "bubble interior lies in the parent's causal future"]),
    dict(mechanism="Quantum tunnelling between geometries (FGG / baby universes)", established="L1", claimed="L3", separate_spacetime_established=False,
         dnum=["E157–E160", "E185/E200/E210"], obstructions=["initial singularity under NEC (recalled)", "disputed amplitude"]),
    dict(mechanism="Relational geometry formation (graphity / emergent geometry)", established="n/a (no spacetime in the model)", claimed="L4",
         separate_spacetime_established=False, dnum=["E216", "E226", "E238"], obstructions=["no continuum limit", "classical annealing is not quantum emergence", "degree-only energy has disconnected ground states"]),
    dict(mechanism="Geometric fragmentation (QGC switch-graph / matter-dependent)", established="n/a (graph components, no spacetime)", claimed="L3",
         separate_spacetime_established=False, dnum=["E238", "E239", "E240"], obstructions=["finite-coupling corrections O(J²) reduce fragmentation (E238d)",
         "result depends on particle statistics and number (E239)", "residual couplings reconnect (QGC94)"]),
    dict(mechanism="Coupled environmental selection (degenerate inequivalent vacua; radiation / thermal pressure; curvature)", established="L2 (ordinary domains)",
         claimed="L2", separate_spacetime_established=False, dnum=["E223–E225", "E229–E237"], obstructions=["domains share one spacetime", "domain-wall problem (ZKO, recalled)",
         "1D mechanism not radiation pressure alone (E232)", "no gravitating simulation (E235 analytic only)"]),
]
names = {1: "established prior art", 2: "independent reproduction", 3: "new application of established physics",
         4: "potentially original extension", 5: "potentially original theorem", 6: "unverified or speculative", 7: "falsified or withdrawn"}
NEW = [
    ("C34 §3 written near-Nariai derivation (F ≈ -δ + 3H²x²; T∞ = ∫dr/√(-F); 'proper radial width')", 7, "—", "—",
     "withdrawn by E231 (principal's correction): F = -δ - 3H²x²; null range ∫dr/(-F); W is the proper length of the null range on r = r_N; numbers unchanged"),
    ("CL-239 'environmental selection is radiation-driven' (H34-1)", 7, "—", "—",
     "falsified-as-registered by E232: removing bulk radiation without damping walls leaves selection (0.471 → 0.771); CP34 DAMP freeze was arrested coarsening"),
    ("E229: F_L/k_L + F_R/k_R = k_L - k_R (R cancels); classical 1D equal-T bath ΔP/T = (m_H - m_L)/2 = free-energy difference", 3,
     "classical statistical field theory; Romańczukiewicz 2017 (principal-reported)", "UNREAD (recalled)", "principal-derived identity verified; wall-structure independence of the equilibrium force"),
    ("E230: free-field thermal pressure differences in d = 1, 2, 3; ΔP ≈ Δm²T²/24 - Δm³T/(12π) + log term (3D); Boltzmann suppression; CW vacuum difference scheme dependent", 1,
     "finite-temperature QFT (Dolan–Jackiw; Kapusta)", "recalled", "textbook; numbers in the DNUM model"),
    ("E231d: positive volume-growth eigenvalue does not imply almost-sure non-extinction (Galton–Watson extinction ≈ p^20 > 0)", 1,
     "branching processes; eternal-inflation measure literature", "recalled", "textbook qualification"),
    ("E232: 1D selection survives radiation-only (bulk) removal with walls undamped (0.471 → 0.771; coarsening continues)", 3, "Romańczukiewicz 2017 (principal-reported)", "UNREAD (recalled)",
     "numerical finding in the DNUM model; mechanism open (wall-localised emission candidate, OQ-145); not claimed original"),
    ("E238: cycle-partition reduction of the degree-penalty switch Hamiltonian; formula = explicit enumeration N ≤ 20; N = 40 fragmentation 0.69865 / 0.70057; finite-J corrections O(J²)", 2,
     "Principal QGC CP10-A; Konopka–Markopoulou–Severini 2008", "recalled", "QGC lineage reproduction; originality audit belongs to QGC"),
    ("E239: projected hard-core-boson model reproduced; dominant geometry follows the fixed-graph hopping minimum; particle statistics changes the outcome (N=6, m=3: fermions connected)", 2,
     "Principal QGC CP10-A; Hamma et al. 2010 (unread)", "UNREAD (recalled)", "QGC lineage reproduction and extension (statistics, N = 7, 8)"),
    ("E235–E236: gravity negligible at R_c unless m ~ √λ M_P; R_c/d_H time-independent in radiation era; differential expansion ≤ 0.03 e-folds", 3,
     "domain-wall gravity (Vilenkin; Ipser–Sikivie); ZKO", "recalled", "order-of-magnitude analysis within established physics"),
]


def add_e233(rows_new):
    p = os.path.join(ROOT, "DATA", "E233_234_2d_selection.json")
    if not os.path.exists(p): return
    d = json.load(open(p)); v = d["verdict"]
    rows_new.append(("E233–E234: 2D thermal walls drift toward the heavier vacuum at u ≈ ΔP/(γσ); critical radius R_c = σ/ΔP separates growing and shrinking light domains"
                     + (" (confirmed)" if v.get("E234a") else " (registered test failed; see E233/E234)"), 1 if v.get("E234a") else 6,
                     "thermal nucleation / critical bubble (Langer; Linde); domain-wall dynamics", "recalled", "established thermodynamics checked in the DNUM lattice model"))


if __name__ == "__main__":
    add_e233(NEW)
    prev = json.load(open(os.path.join(ROOT, "DATA", "E228_publication_qualification.json")))["matrix"]
    rows = list(prev["rows"]) + [dict(claim=a, category=b, category_name=names[b], closest=c, access=d, difference=e, added="CP35") for a, b, c, d, e in NEW]
    counts = {names[i]: sum(1 for r in rows if r["category"] == i) for i in range(1, 8)}
    orig = lambda c: c["potentially original extension"] + c["potentially original theorem"]
    allowed = {"UNREAD (recalled)", "search snippet (abstract-level)", "internal", "recalled", "—"}
    lvl = lambda s: int(s[1]) if s.startswith("L") else -1
    v = dict(E241a=bool(all(lvl(m["established"]) < 3 for m in M)),
             E241b=bool(all(not m["separate_spacetime_established"] for m in M if m["mechanism"].startswith(("Coupled", "Vacuum")))),
             E241c=bool(all(m["dnum"] and m["obstructions"] for m in M)),
             E242a=bool(orig(prev["counts"]) == orig(counts) == 9),
             E242b=bool(all(r["access"] in allowed for r in rows if r.get("added") == "CP35")),
             E242c=bool(counts["falsified or withdrawn"] - prev["counts"]["falsified or withdrawn"] == 2))
    out = dict(experiment="E241_242", mechanisms=M, matrix=dict(counting_rule=prev["counting_rule"] + " CP35 rows appended; earlier rows unchanged.", rows=rows, counts=counts),
               QGC="CP09–CP10 + Principal CP09A/CP10A imported (sha256-verified); lineage separate; QGC switch-graph, symmetry-reduction and many-body "
                   "reconstruction originality audits belong to QGC (not performed here)",
               readiness=["P02 > P03 > P01 unchanged; nothing submitted; no novelty claimed; radiation-pressure selection not claimed"], verdict=v)
    print(counts, v); json.dump(out, open(os.path.join(ROOT, "DATA", "E241_242_qualification.json"), "w"), indent=1)
