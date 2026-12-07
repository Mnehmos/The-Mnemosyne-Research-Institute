"""
CLAUDE-DNUM E228 — publication qualification update for CP34 (VO17). E218 rows carried forward unchanged; CP34 rows appended.
QGC lineage kept SEPARATE: QGC claims are not counted (only Claude's independent checks of them appear, as reproductions).
PRE-REGISTERED:
 E228a  potentially-original count (categories 4 + 5) unchanged at 9.
 E228b  every CP34 row has an allowed access label.
 E228c  category-7 rows increase by exactly 1 (CP33 'no energy bias' statement for E214d).
Output: DATA/E228_publication_qualification.json
"""
import json, os
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
names = {1: "established prior art", 2: "independent reproduction", 3: "new application of established physics",
         4: "potentially original extension", 5: "potentially original theorem", 6: "unverified or speculative", 7: "falsified or withdrawn"}
NEW = [
    ("CP33 E214d / CL-235: lighter-vacuum selection 'with no energy bias'", 7, "—", "—",
     "withdrawn by E219: the committed potential carried an instantaneous bias favouring the lighter vacuum during the quench (principal's discovery)"),
    ("E219: instantaneous E214 bias V(s) - V(-s) = (eta lam/2)(s^2 - v^2)^2 tanh^3(s/v) favours the lighter vacuum", 2, "principal PRS21 §2", "internal", "reproduction of the principal's audit"),
    ("E220: qOS ordering r_b < r_- <= 4^{1/3} r_b and monotone Kretschmann (principal's proof, verified)", 3,
     "qOS (Lewandowski–Ma–Yang); nonsingular collapse models", "recalled", "elementary proof within the effective exterior; principal-derived"),
    ("E221: near-Nariai T_inf ~ pi/(sqrt3 H sqrt delta); band proper width -> pi/(sqrt3 H); comoving proper time ~ ln(1/delta)/sqrt3", 3,
     "Nariai / Ginsparg–Perry; Bousso–Hawking near-Nariai", "recalled", "principal-derived scaling verified; proper-width reading is Claude's"),
    ("E222: per-trajectory absorption (probability 1) coexists with eternal global production (gamma = 3 H_1)", 1,
     "Garriga–Schwartz-Perlov–Vilenkin–Winitzki; Linde", "recalled", "textbook eternal-inflation bookkeeping"),
    ("E223: selection of the lighter vacuum persists with exactly degenerate vacua (0.865) and late asymmetry (0.875); freezes when radiation is damped (0.469)", 2,
     "Romańczukiewicz 2017 (principal-reported)", "UNREAD (recalled)", "reproduction of the principal's 34-A result plus radiation-removal test"),
    ("E224: static-wall radiation force toward the heavier vacuum from both sides; equal-T bath pressure positive", 2,
     "Romańczukiewicz 2017 (principal-reported)", "UNREAD (recalled)", "reproduction of the established 'negative radiation pressure' mechanism"),
    ("E225: direct wall acceleration matches the static scattering impulse to 5 %", 3, "same", "UNREAD (recalled)", "numerical confirmation in the DNUM model"),
    ("E226: degree-only graphity annealing gives a single ring in 53/100 seeds (QGC66 reproduced for seed 11; 47 disconnected)", 2,
     "Konopka–Markopoulou–Severini 2008", "recalled", "QGC lineage check"),
    ("E227: QGC44 integrals = E209 G_w; QGC35 M_min = E194 M_ext; QGC unit conventions consistent", 2, "—", "internal", "cross-lineage agreement"),
]
if __name__ == "__main__":
    prev = json.load(open(os.path.join(ROOT, "DATA", "E218_publication_qualification.json")))["matrix"]
    rows = list(prev["rows"]) + [dict(claim=a, category=b, category_name=names[b], closest=c, access=d, difference=e, added="CP34") for a, b, c, d, e in NEW]
    counts = {names[i]: sum(1 for r in rows if r["category"] == i) for i in range(1, 8)}
    orig = lambda c: c["potentially original extension"] + c["potentially original theorem"]
    allowed = {"UNREAD (recalled)", "search snippet (abstract-level)", "internal", "recalled", "—"}
    out = dict(experiment="E228", matrix=dict(counting_rule=prev["counting_rule"] + " CP34 rows appended; earlier rows unchanged.", rows=rows, counts=counts),
               QGC="CP01–CP08 handoff imported (sha256-verified); lineage kept separate; Claude checks recorded as reproductions",
               readiness=["P02 > P03 > P01 unchanged; nothing submitted; no novelty claimed"])
    out["verdict"] = dict(E228a=bool(orig(prev["counts"]) == orig(counts) == 9), E228b=bool(all(r["access"] in allowed for r in rows if r.get("added") == "CP34")),
                          E228c=bool(counts["falsified or withdrawn"] - prev["counts"]["falsified or withdrawn"] == 1))
    print(counts, out["verdict"]); json.dump(out, open(os.path.join(ROOT, "DATA", "E228_publication_qualification.json"), "w"), indent=1)
