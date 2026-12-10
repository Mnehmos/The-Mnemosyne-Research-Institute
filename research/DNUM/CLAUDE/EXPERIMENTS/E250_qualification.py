"""
CLAUDE-DNUM E250 — publication qualification update (CP36; registered in CLAUDE/VALIDATION/CP36_preregistration.md, commit b753256).
E241/E242 matrix rows carried forward unchanged; CP36 rows appended. Literature hosts unreachable: every source is 'recalled' or
'principal-reported'; nothing was read in CP36.
 E250a  no CP36 row is labelled 'original' (categories 4/5 are 'POTENTIALLY original', originality unverified).
 E250b  every CP36 row has an allowed access label.
 E250c  REPORTED: counts; P02 > P03 > P01 readiness unchanged; nothing submitted.
Output: DATA/E250_qualification.json
"""
import json, os
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
names = {1: "established prior art", 2: "independent reproduction", 3: "new application of established physics",
         4: "potentially original extension", 5: "potentially original theorem", 6: "unverified or speculative", 7: "falsified or withdrawn"}


def rows():
    a = D("E243_244_ring_theorem_qgc11_audit.json"); b = D("E245_finite_coupling_half_filling.json"); c = D("E246_wobble_recoil.json")
    d = D("E247_rekink_ensemble.json"); e = D("E248_critical_radius_3d.json"); f = D("E249_israel_junction_backreaction.json")
    R = [
        ("E243a: hard-core bosons on C_N: E = −2 sin(πm/N)/sin(π/N) (147 Hamiltonians, max error %.1e)" % a["E243a"]["max_abs_err"], 1,
         "XX chain / Jordan–Wigner free-fermion mapping (Lieb–Schultz–Mattis 1961)", "recalled", "textbook; principal's 39-Hamiltonian check reproduced independently"),
        ("E243b: fixed m = 2 fragmentation advantage ΔE = 4(1 − cos π/N) ~ 2π²/N² (N = 6…100)", 2, "Principal PRS23 §4A", "principal-reported", "reproduced exactly"),
        ("E243c: half filling, N = 4k: all-squares with two bosons each is optimal through N = 100 (PRS23 table reproduced to 3 decimals)", 2,
         "Principal PRS23 §4B", "principal-reported", "reproduced by exact DP over all cycle partitions and allocations"),
        ("E243d: bound −E(l,m) ≤ l/√2 for every cycle length ≥ 3 and every m ⇒ E ≥ −N/√2 on every 2-regular simple graph for EVERY particle number; equality iff all components are half-filled squares", 4,
         "Principal PRS23 §4B (half-filling case); Hamma et al. 2010 (principal-reported, unread)", "UNREAD (recalled)",
         "strengthens the principal's half-filling statement to all particle numbers with a two-line proof; projected model only; originality unverified"),
        ("E243e: spinless fermions fragment differently (optimal components C3 with 1, C6 with 3; −2/3 per vertex); squares not optimal", 3,
         "Jordan–Wigner on cycles", "recalled", "statistics changes the preferred fragment, not the existence of fragmentation, in the projected model"),
        ("E244: QGC11 component reward reconstructed: N = 6 labeled-multiplicity Boltzmann over ground energies, β = %.3f, ε_c = %.4f reproduces all six PRS23 numbers" % (a["E244"]["beta"], a["E244"]["eps_component"]), 2,
         "Principal PRS23 §5 audit", "principal-reported", "QGC11 package not received; 14.29 % = 10/70 is the labeled counting measure, not physics"),
        ("E245: finite geometric coupling, half filling: symmetric-sector orbit reduction exact (N = 8); crossover t*/K = %.0f, %.0f, %.0f for N = 8, 12, 16 (grows with N); fermions N = 8 do not choose squares" %
         tuple(b["tstar"][k] for k in ("8", "12", "16")), 3, "QGC CP10-A model; Konopka–Markopoulou–Severini 2008", "recalled",
         "at fixed t/K large systems stay connected; fragmentation needs t/K growing ~linearly with N"),
        ("E246: excited wobbling wall recoils toward the heavier vacuum (momentum balance %.1f %%; both mirror signs)" %
         (100 * abs([r for r in c["runs"] if r["variant"] == "OPEN" and r["A"] == 2.0][0]["P_inside"] + [r for r in c["runs"] if r["variant"] == "OPEN" and r["A"] == 2.0][0]["momentum_out"]) /
          abs([r for r in c["runs"] if r["variant"] == "OPEN" and r["A"] == 2.0][0]["P_inside"])), 3,
         "wobbling-kink radiation (Manton–Merabet 1997); radiation pressure on kinks (Romańczukiewicz 2017, principal-reported)", "UNREAD (recalled)",
         "mechanism candidate for the CP35 residual; not claimed original"),
        ("E247: removing wall-localised excitations (REKINK) removes the residual 1D selection (Δf_L = %+.3f vs SINK +0.300) at unchanged coarsening" % d["delta_fL"], 3,
         "—", "internal", "numerical finding in the DNUM model; identifies wall excitations as necessary"),
        ("E248: 3D critical radius R_c = 2σ/ΔV (thin wall; d-dimensional (d−1)σ/ΔV checked to < 0.1 %)", 1,
         "Coleman 1977 thin wall; Laplace pressure", "recalled", "PRS23's R_c = σ/ΔP is the 2D form; 3D carries a factor 2"),
        ("E249: static critical shell with Minkowski interior / Schwarzschild–de Sitter exterior: R_* = 2σ/(ε + 6πGσ²) (closed form, junction = constraint, preserved to %.0e)" % f["E249b"]["max_constraint_violation"], 3,
         "Israel 1966; Berezin–Kuzmin–Tkachev 1987; Blau–Guendelman–Guth 1987", "recalled",
         "derived and checked here; the closed form may be known; vacuum-energy stand-in for a thermal ΔP"),
    ]
    if "E248c" in e:
        R.append(("E248c: thermal 3D wall drift u/u_pred = %.2f (ΔP_lat,3D/(γσ))" % e["E248c"]["ratio"], 1 if e["verdict"].get("E248c") else 6,
                  "thermal pressure / Langevin field theory", "recalled", "classical lattice pressure is cutoff dependent"))
    return R


if __name__ == "__main__":
    prev = D("E241_242_qualification.json")["matrix"]
    rows_ = list(prev["rows"]) + [dict(claim=a, category=b, category_name=names[b], closest=c, access=d, difference=e, added="CP36") for a, b, c, d, e in rows()]
    counts = {names[i]: sum(1 for r in rows_ if r["category"] == i) for i in range(1, 8)}
    allowed = {"UNREAD (recalled)", "recalled", "internal", "principal-reported", "—"}
    new = [r for r in rows_ if r.get("added") == "CP36"]
    v = dict(E250a=bool(all("original" not in r["category_name"] or r["category_name"].startswith("potentially") for r in new)
                        and not any(" original " in (" " + r["claim"].lower() + " ") and "potentially" not in r["claim"].lower() for r in new)),
             E250b=bool(all(r["access"] in allowed for r in new)), E250c_reported=True)
    out = dict(experiment="E250", matrix=dict(counting_rule=prev["counting_rule"] + " CP36 rows appended; earlier rows unchanged.", rows=rows_, counts=counts),
               potentially_original=counts["potentially original extension"] + counts["potentially original theorem"],
               readiness="P02 > P03 > P01 unchanged; nothing submitted; P01 and P02 private; no novelty claimed",
               handoff="PRS23 combined handoff not received: principal 39 Hamiltonians, N ≤ 100 code, QGC CP11 package unavailable", verdict=v)
    print(counts, out["potentially_original"], v)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E250_qualification.json"), "w"), indent=1)
