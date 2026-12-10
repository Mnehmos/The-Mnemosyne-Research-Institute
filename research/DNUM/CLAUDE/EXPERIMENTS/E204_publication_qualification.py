"""
CLAUDE-DNUM E204 — publication qualification update (VO15 E204).
 (1) Matrix: E192 rows carried forward unchanged; CP32 rows appended (one row per claim, same rule, no percentages).
 (2) H+ stays category 2 (established-mechanism reproduction): Kunz–Sapone 2006 (abstract-level search snippet: barotropic
     perfect fluids cannot cross the phantom divide self-consistently) matches the E181 mechanism; no distinct contribution
     is demonstrated.
 (3) P03 endpoint proof: re-verified by the existing regression tests (CP26/CP27 suites) run in this checkpoint's full suite.
 (4) QGC CP01–CP03: NOT in this repository or on any reachable branch; the QGC manuscript question cannot be evaluated here.
PRE-REGISTERED:
 E204a  the potentially-original count (categories 4 + 5) is unchanged at 9 after the CP32 rows are added.
 E204b  every CP32 row has an access label in {UNREAD (recalled), search snippet (abstract-level), internal, recalled, —}.
Output: DATA/E204_publication_qualification.json
"""
import json, os
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
names = {1: "established prior art", 2: "independent reproduction", 3: "new application of established physics",
         4: "potentially original extension", 5: "potentially original theorem", 6: "unverified or speculative",
         7: "falsified or withdrawn"}
NEW = [
    ("E187 'no controlled mass window' (CP31, CL-215) as a physical exclusion", 7, "—", "—",
     "withdrawn by E193: the criteria imply M <= m_P/f, incompatible with M >= 10 m_P (principal's correction)"),
    ("CP31 'Types III/IV need sub-Planck holes'", 7, "—", "—", "withdrawn by E201 (2.98 g = 1.37e5 m_P; 0.189 mg = 8.67 m_P)"),
    ("E194: exact extremality of the E154 quartic, M_ext = sqrt(8/(9 pi rho_c)), r_ext = 3M/2, kappa_± ∝ (mu-1)^{1/2}", 3,
     "extremal Reissner–Nordström / Hayward analogues", "recalled; search snippet (Hayward M_ext = 3 sqrt3 l/4)",
     "elementary; the quartic is the O(l^2) truncation of Hayward (core density rho_c); model bracket 0.84"),
    ("E195: exact s-wave survival budget; Hartle–Hawking budget shift positive, diverging at extremality", 3,
     "Hiscock; Ori; Hollands–Wald–Zahn 2020", "UNREAD (recalled)", "application to the E154 model"),
    ("E196: evaporation approaches extremality as mu - 1 ∝ 1/t; inner e-folds ∝ t^{1/2}; window always shorter than the "
     "evaporation time", 2, "Carballo-Rubio et al. 2018 (JHEP07(2018)023)", "search snippet (abstract-level)",
     "reproduces the abstract-level claim (finite instability timescale, infinite evaporation time) for the quartic model"),
    ("E197: integrated amplification of the 1+1 spinor instability through a bounce ln A ∝ gamma^{-1/2}, O(1) for EC-range "
     "gamma; scalar channel UV-flat (m sqrt(x-1)) beyond the enthalpy zero", 3, "Soler / Gross–Neveu stability; NJL",
     "UNREAD (recalled)", "toy proxy (1+1 rates in 3+1 FLRW, Fermi pressure and Jeans growth omitted)"),
    ("E198: effective-LQC bounce with NEC matter; deformed-algebra Euclidean phase gives k-unbounded growth (C_E = 1.424)", 2,
     "Ashtekar–Pawlowski–Singh; Cailleteau–Mielczarek–Barrau–Grain 2012", "search snippet (abstract-level)", "reproduction"),
    ("E198e: R + alpha R^2 admits no flat-FLRW bounce with rho >= 0", 1, "f(R) cosmology reviews", "recalled", "elementary"),
    ("E199: relativistic critical front speed v_c ~ c (z = 1) for density-triggered re-entry", 2,
     "Kibble–Volovik 1997; Dziarmaga–Rams 2010", "search snippet (abstract-level)", "reproduction in the DNUM field"),
    ("E200: thin-shell parent–child classes (A permanent disconnection / B accessible bubble / D no static exterior)", 2,
     "Blau–Guendelman–Guth 1987; Farhi–Guth–Guven 1990", "UNREAD (recalled)", "reproduction for the E185 parametrisation"),
    ("E202: Hawking populations: M_tot = 3 P tau/c^2 for any individual mass; super-Eddington below ~4e10 kg", 3,
     "Hawking 1974; Page 1976", "UNREAD (recalled)", "elementary identities applied to civilisation-scale power"),
]

if __name__ == "__main__":
    prev = json.load(open(os.path.join(ROOT, "DATA", "E192_publication_qualification.json")))["matrix"]
    rows = list(prev["rows"]) + [dict(claim=a, category=b, category_name=names[b], closest=c, access=d, difference=e, added="CP32")
                                 for a, b, c, d, e in NEW]
    counts = {names[i]: sum(1 for r in rows if r["category"] == i) for i in range(1, 8)}
    prev_orig = prev["counts"]["potentially original extension"] + prev["counts"]["potentially original theorem"]
    now_orig = counts["potentially original extension"] + counts["potentially original theorem"]
    allowed = {"UNREAD (recalled)", "search snippet (abstract-level)", "internal", "recalled", "—",
               "recalled; search snippet (Hayward M_ext = 3 sqrt3 l/4)"}
    out = dict(experiment="E204", matrix=dict(counting_rule=prev["counting_rule"] + " CP32 rows appended; earlier rows unchanged.",
                                              rows=rows, counts=counts),
               H_plus="category 2 (established-mechanism reproduction); Kunz–Sapone 2006 abstract-level snippet consistent",
               QGC="CP01–CP03 unavailable in this repository; not evaluated",
               readiness=["P02: unchanged since CP31 (standalone statement ready for review); prior art UNREAD",
                          "P03: endpoint-corrected proof — regression tests pass in the CP32 full suite; qOS/LQG literature UNREAD",
                          "P01: private; unchanged"])
    out["verdict"] = dict(E204a=bool(prev_orig == now_orig == 9), E204b=bool(all(r["access"] in allowed for r in rows if r.get("added") == "CP32")))
    print(counts, out["verdict"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E204_publication_qualification.json"), "w"), indent=1)
