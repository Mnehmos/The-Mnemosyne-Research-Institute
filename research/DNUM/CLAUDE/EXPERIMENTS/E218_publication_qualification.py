"""
CLAUDE-DNUM E218 — publication qualification update for CP33 (VO16 E218).
 (1) Matrix: E204 rows carried forward unchanged; CP33 rows appended (one row per claim, same rule, no percentages).
     Withdrawals are appended as new category-7 rows; earlier rows are NOT edited (history preserved).
 (2) QGC CP01–CP05 handoff package: NOT supplied in this session (no file, URL or branch) — MISSING_SOURCES 74; not integrated,
     not reconstructed.
 (3) Priority P02 > P03 > P01 kept; nothing submitted; no novelty claim made.
PRE-REGISTERED:
 E218a  the potentially-original count (categories 4 + 5) is unchanged at 9 after the CP33 rows are added (no CP33 row reaches 4/5,
        because every CP33 result is a reproduction, an application, or a withdrawal, with prior art UNREAD).
 E218b  every CP33 row carries an access label in the allowed set.
 E218c  the number of category-7 rows increases by exactly the number of CP33 withdrawals (1: CL-221).
Output: DATA/E218_publication_qualification.json
"""
import json, os
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
names = {1: "established prior art", 2: "independent reproduction", 3: "new application of established physics",
         4: "potentially original extension", 5: "potentially original theorem", 6: "unverified or speculative",
         7: "falsified or withdrawn"}
NEW = [
    ("CL-221 (CP32): heuristic Q < 1 window 'only at rho_P'", 7, "—", "—",
     "withdrawn by E205: coarse grid; continuous windows exist down to rho_min = 0.403 rho_P (f = 1/2), the principal's correction"),
    ("E205: rho_min of the heuristic window at M = m_P/f exactly; window edges per (rho, f)", 3, "—", "internal",
     "heuristic index Q, not physical feasibility; application of the E193 identity"),
    ("E206: qOS dust collapse (effective LQC) crosses the inner horizon before the bounce; quartic vs Hayward exterior differ by "
     "-delta^2/(1+delta); effective stress NEC-satisfying, DEC-violating", 2,
     "Lewandowski–Ma–Yang 2023 (qOS); Hayward 2006", "recalled", "reproduction/consistency for the E154 quartic"),
    ("E207: blueshift divergence iff evaporation exponent q >= 3; every 4-D greybody law has q >= 4", 2,
     "Hiscock; Carballo-Rubio et al. 2018; Page 1976", "UNREAD (recalled)", "elementary ODE asymptotics"),
    ("E208: time-dependent spinor perturbation through the bounce: finite amplification (sigma_max 6–17); survives one bounce in "
     "the 1+1 proxy", 3, "Soler / Gross–Neveu", "UNREAD (recalled)", "toy proxy; NOT a stability claim"),
    ("E209: DA / dressed / hybrid perturbation schemes through the LQC bounce; weighted DA coefficients 1.3398/1.3599/1.3806 "
     "reproduced", 2, "Cailleteau et al. 2012; Agullo–Ashtekar–Nelson; Fernández-Méndez–Mena Marugán–Olmedo",
     "search snippet (abstract-level)", "reproduction of the principal's coefficients; scheme dependence recalled"),
    ("E210: class D thin-shell rows reclassified D_p (finite-band, finite-duration bidirectional access); E203 zero is "
     "conditional on class A", 3, "Blau–Guendelman–Guth 1987", "UNREAD (recalled)", "causal-structure computation"),
    ("E211: cosmogenesis taxonomy (8 mechanisms, evidence levels L0–L4; none above L2 under established physics)", 6, "—",
     "internal", "classification scheme; not a physical result"),
    ("E212: CDL origin–reproduction asymmetry (detailed balance exact; Minkowski/AdS quenching)", 1,
     "Coleman–De Luccia 1980; Parke 1983; Lee–Weinberg 1987", "recalled", "textbook results recomputed"),
    ("E213: two-field vacuum structure; dimensionless observables unit-invariant; thin-wall vs string-method action", 3,
     "Coleman 1977; string method (E–Ren–Vanden-Eijnden)", "recalled", "benchmark model computation"),
    ("E214: Kibble–Zurek kink-density exponent depends on counting time (coarsening)", 2,
     "Kibble 1976; Zurek 1985; Laguna–Zurek 1997", "UNREAD (recalled)", "reproduction; post-hoc formation-time correction"),
    ("E215: fertility criteria for a vacuum landscape (eternal vs sterile vs absorbing)", 2,
     "Guth–Weinberg 1983; Garriga–Vilenkin et al.", "recalled", "Markov-chain reproduction"),
    ("E216: emergent-geometry controls (free-fermion c/3 ln l, RT geodesic, MI locality)", 1,
     "Calabrese–Cardy 2004; Ryu–Takayanagi 2006", "recalled", "controls only; no emergent-spacetime claim"),
    ("E217: observational identifiability of origin mechanisms; BH-origin non-identifiable (no derived mapping)", 6, "—", "recalled",
     "structure depends on recalled prediction ranges; BH-origin is untested, not 'consistent'"),
]

if __name__ == "__main__":
    prev = json.load(open(os.path.join(ROOT, "DATA", "E204_publication_qualification.json")))["matrix"]
    rows = list(prev["rows"]) + [dict(claim=a, category=b, category_name=names[b], closest=c, access=d, difference=e, added="CP33")
                                 for a, b, c, d, e in NEW]
    counts = {names[i]: sum(1 for r in rows if r["category"] == i) for i in range(1, 8)}
    orig = lambda c: c["potentially original extension"] + c["potentially original theorem"]
    allowed = {"UNREAD (recalled)", "search snippet (abstract-level)", "internal", "recalled", "—"}
    out = dict(experiment="E218", matrix=dict(counting_rule=prev["counting_rule"] + " CP33 rows appended; earlier rows unchanged.",
                                              rows=rows, counts=counts),
               QGC="CP01–CP05 handoff package not supplied in this session (MISSING_SOURCES 74); not integrated or reconstructed",
               readiness=["P02: unchanged (standalone statement ready for review); prior art UNREAD; priority 1",
                          "P03: unchanged; qOS/LQG literature UNREAD; E206 qualifies the 'singular centre' statement; priority 2",
                          "P01: private; unchanged; priority 3", "No submission made; no novelty claimed."])
    out["verdict"] = dict(E218a=bool(orig(prev["counts"]) == orig(counts) == 9),
                          E218b=bool(all(r["access"] in allowed for r in rows if r.get("added") == "CP33")),
                          E218c=bool(counts["falsified or withdrawn"] - prev["counts"]["falsified or withdrawn"] == 1))
    print(counts, out["verdict"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E218_publication_qualification.json"), "w"), indent=1)
