"""
CLAUDE-DNUM E281–E282 — collective cosmogenesis matrix and mathematical publication audit (CP38; registered in
CLAUDE/VALIDATION/CP38_preregistration.md, commit 587b012). Literature hosts unreachable in this environment (arxiv.org and
journals.aps.org refused by the proxy in CP31–CP37; not re-tried for reading): every source label is 'recalled', 'principal-reported',
'QGC-reported' or 'internal'. Nothing was read. QGC18 not received: excluded.
 E281: QGC15–17, Principal CP36-A–D, CP15-A, CP16-A, CP37-A rows scored on five axes (mathematical consistency, physical
       admissibility, dynamical formation, persistence, observational relevance) with Claude's reproduction status.
 E282: CP38 claim rows appended to the E262 matrix; no row labelled original; P02 > P03 > P01; P03 manuscript absent.
Output: DATA/E281_282_matrix_publication.json
"""
import json, os
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
names = {1: "established prior art", 2: "independent reproduction", 3: "new application of established physics",
         4: "potentially original extension", 5: "potentially original theorem", 6: "unverified or speculative", 7: "falsified or withdrawn"}
AX = ("mathematical consistency", "physical admissibility", "dynamical formation", "persistence", "observational relevance")


def collective():
    e266 = D("E266_qgc17_energy_audit.json"); ens = e266["ensembles"]
    E12s, E12f = ens["E_combined_local_matter_thermal|stale|free|12"]["surv"], ens["E_combined_local_matter_thermal|fresh|free|12"]["surv"]
    return [
        dict(source="QGC15 (URD-11)", lineage="QGC", claim="local B_r indistinguishability obstruction; pure dephasing to I/70; confirmatory H0",
             scores=("consistent (theorem for E = Σ_v f(B_r))", "projected degree-2 graph model, not spacetime", "none", "Control D fails (H0)", "none"),
             claude="consistent with E267a (intrinsic-local Hermitian rules conserve components; local energies cannot distinguish C_2n from C_n ∪ C_n)",
             status="QGC-reported; obstruction independently consistent"),
        dict(source="QGC16 (URD-12)", lineage="QGC", claim="local micro-cycle suppression keeps 93.2 % / 86.8–88.1 % tagged matter (time average)",
             scores=("statistic is a time average (CP16-A)", "graph model", "imposed initial ring", "fails pointwise (QGC17/CP16-A)", "none"),
             claude="not re-run; superseded by QGC17 replay (0/40 pointwise) and CP16-A", status="QGC-reported; withdrawn as persistence by QGC17"),
        dict(source="QGC17 (URD-13)", lineage="QGC", claim="Model E 40 % (N=12) / 66.7 % (N=16) strict continuity; weighted-cycle ceilings 1/√2, 177/(280√2)",
             scores=("stale energy cache in matter-coupled models (E266)", "graph model with walkers", "none", "corrected: 0/200 all models", "none"),
             claude="E266: verbatim reproduction exact; corrected (fresh-energy) survival E: %.3f → %.3f (N=12, 200 seeds); ceilings are CP16-A's exact recurrence" % (E12s, E12f),
             status="survival figures INVALID (defect); H0 conclusion survives correction"),
        dict(source="Principal CP36-A–D", lineage="Principal", claim="P36C Hamma path-2 rule conserves components; P36D single-flip partition change C(N,2)J⁴t⁴",
             scores=("consistent", "graph model", "none (conservation)", "trivially (conserved)", "none"),
             claude="E267a: general theorem — every Hermitian intrinsic-local rule conserves the component number; P36C is a special case",
             status="principal-reported; consistent with Claude E267a"),
        dict(source="Principal CP15-A", lineage="Principal", claim="Control D phase ambiguity (24.67 % vs 82.05 %); split cost ~ −π/N at V = 0",
             scores=("consistent", "graph model", "n/a", "frozen candidate fails either phase", "none"),
             claude="not re-run in CP38", status="principal-reported"),
        dict(source="Principal CP16-A", lineage="Principal", claim="weighted-cycle Beta(1,1/2) limit; QGC16 statistic is a time average; 70-state Gibbs 3.7965 %",
             scores=("exact recurrence", "graph statistics, not time", "n/a", "pointwise fails", "none"),
             claude="E271a consistent: Laplacian ground state = uniform labeled measure = Ewens(1/2); ⟨largest⟩ → PD(1/2) 0.7578",
             status="principal-reported; consistent"),
        dict(source="Principal CP37-A", lineage="Principal", claim="S(N,L) = N(N−2L+1)/2; Nariai limits; thermal integrals; uniqueness incl. (m=1, s=2)",
             scores=("verified", "graph model / GR input / free field", "n/a", "n/a", "none"),
             claude="E263a/b, E264a/b, E265a–d, E277a/b, E279a reproduce all four independently", status="independently reproduced"),
    ]


def rows():
    c = D("E263_265_switch_combinatorics.json"); q = D("E266_qgc17_energy_audit.json"); g = D("E277_279_gravity_thermal.json")
    x = D("E271_273_extensive_geometry.json"); w = D("E274_wall_mode_repair.json"); r5 = D("E275_reflective_walls.json")
    rem = c["E264"]["remainder"]
    R = [
        ("E263: S(N,L) = N(N−2L+1)/2 for every 6 ≤ N ≤ 40, L ≤ N/2 by enumeration; general partitions: macroscopic splits Σ_{l_i ≥ 2L} l_i(l_i−2L+1)/2, merges Σ 2 l_i l_j (200 random graphs)", 2,
         "Principal CP37-A", "principal-reported", "independent enumeration; elementary combinatorics, likely known"),
        ("E264: t² coefficient K0²S/N² exact (N = 6–9); limit K0²(1−2α)/2 (= 1/4 + 1/(2N) at α = 1/4); remainder bound apparently uniform in N: ‖A²C_N‖/N² → √3 (post-hoc leading-order count, not proved) (%.3f at N = 32); t² law fails by 10 %% at t ≈ 0.55" % rem[-1]["normA2_over_N2"], 3,
         "Principal CP37-A; Taylor/Duhamel bounds (recalled)", "principal-reported", "registered 5 % scatter gate failed (finite-size drift); limit √3 from a post-hoc leading-order count (return term deg² + commuting pairs 2·deg²), corrections not rigorously bounded"),
        ("E265: D_m(s) generating function; unique iff s ∈ {0,1} or (m,s) = (1,2); symmetric-sector, labeled-quantum (EGF C^m/m!·e^C) and labeled-configuration degeneracies distinct and verified by ED (N ≤ 9); hull vertices (0,0),(1/3,−2/3),(1/2,−1/√2),(2/3,−2/3),(1,0) proved", 4,
         "Principal CP37-A (multisets); partition generating functions (recalled)", "principal-reported", "labeled counts and hull proof are extensions; originality unverified"),
        ("E266: QGC17 stale energy cache confirmed: in C/E 75–81 %% (C) and 68–79 %% (E) of switch decisions differ from fresh-energy decisions; corrected strict survival 0/200 in every model; A ≡ D exactly; QGC150–151 2-bit information is a tautology", 2,
         "QGC17 source", "QGC-reported", "audit; QGC17 survival figures invalid"),
        ("E267/E268: every Hermitian intrinsic-local switch rule conserves the component number (exact, N = 9 labeled); macroscopic separation needs background or nonlocal channels; under background locality k*(N, r = 3) = 3, 5, 6, 8 for Lmin = 3–6 (BFS)", 4,
         "Principal P36C (path-2 rule, principal-reported); QGC15 locality obstruction", "principal-reported", "general Hermiticity argument is elementary; originality unverified"),
        ("E271: Laplacian ground state = uniform labeled measure (Ewens θ = 1/2): ⟨largest⟩ → PD(1/2) = %.4f; adjacency ground state indistinguishable at large N; P_conn ∝ N^{-1/2} (held-out 44–60 pass)" % x["PD_half_mean_largest"], 3,
         "Ewens sampling / Poisson–Dirichlet (recalled); Ercolani–Ueltschi (principal-reported)", "recalled", "application of standard random-permutation theory"),
        ("E272: macroscopic disconnection of the L×L torus needs ≥ L switches (cut bound) and L suffice (constructed, L = 6–16); random 4-regular: ≥ λ2·3N/32 switches (linear in N); cycles: 1", 3,
         "edge isoperimetry on tori (recalled); expander mixing (recalled)", "recalled", "higher-dimensional protection is an area law, not emergent"),
        ("E273: one particle on a ring with switch-generated chords: Γ(k)/ω(k) → ∞ as k → 0 at every chord density (no long-wavelength continuum)", 3,
         "small-world / Watts–Strogatz spectra (recalled)", "recalled", "elementary"),
        ("E274: momentum-preserving zero-mode arm repairs the E256 calibration (Δu/u = %.4f); additivity holds within 2 SE" % w["calibration"]["Emp"]["rel"], 3,
         "—", "internal", "apparatus repair"),
        ("E275: three-vacuum composite wall (m_M = 2.5) is totally reflecting for m_H < ω < m_M; heavy-side packets reverse recoil 12/12; control arm (R < R*) only %d/12 ordinary (E275b F)" % r5["n_ordinary_below"], 3,
         "kink scattering / negative radiation pressure (Forgács–Lukács–Romańczukiewicz, recalled)", "UNREAD (recalled)", "reversal follows from momentum bookkeeping; H38-5 supported in a designed potential"),
        ("E277: Nariai limits y → ∓1/√2, f(R)/F0 → 1/2, f′/(2β_out) = −g identically; limiting geometry dS2 × S2 with wall acceleration 4 = κ in both Israel components", 3,
         "Principal CP37-A; Nariai, Israel (recalled)", "principal-reported", "standard GR limit"),
        ("E279: ΔP, ρ_H, ratio reproduced to < 4e-10 by quadrature and Bessel series; MS-bar vacuum difference μ-dependent; classical ΔP_cl ∝ Λ", 2,
         "Principal CP37-A; textbook thermal field theory (recalled)", "principal-reported", "reproduction"),
    ]
    return R


if __name__ == "__main__":
    prev = D("E261_262_mechanisms_qualification.json")["matrix"]
    rows_ = list(prev["rows"]) + [dict(claim=a, category=b, category_name=names[b], closest=c, access=d, difference=e, added="CP38") for a, b, c, d, e in rows()]
    counts = {names[i]: sum(1 for r in rows_ if r["category"] == i) for i in range(1, 8)}
    allowed = {"UNREAD (recalled)", "recalled", "internal", "principal-reported", "QGC-reported", "—"}
    new = [r for r in rows_ if r.get("added") == "CP38"]
    col = collective()
    pre = os.listdir(os.path.join(ROOT, "PREPRINTS"))
    v = dict(E281=bool(all(len(c["scores"]) == 5 for c in col)),
             E282a=bool(all(not r["category_name"].startswith("original") for r in new) and all(r["access"] in allowed for r in new)))
    out = dict(experiment="E281-E282", axes=AX, collective=col,
               matrix=dict(counting_rule=prev["counting_rule"] + " CP38 rows appended; earlier rows unchanged.", rows=rows_, counts=counts),
               potentially_original=counts["potentially original extension"] + counts["potentially original theorem"],
               preprints_present=sorted(pre), P03_manuscript_present=bool("P03" in pre),
               readiness="P02 > P03 > P01 unchanged; P03 exists only as a readiness entry (no manuscript in PREPRINTS); nothing submitted; P01, P02 private; no novelty claimed",
               extensions_assessed={"exact switch fragmentation counts": "elementary combinatorics; publishable only as a lemma inside P03-type note",
                                    "normalised short-time topology bounds": "Taylor coefficient + remainder bound (uniformity supported, post-hoc √3 N² leading-order count, unproved); short note material",
                                    "low-density component combinatorics": "D_m(s), three degeneracies, hull proof; best-developed candidate (unverified originality)",
                                    "locality and geometric conservation": "elementary Hermiticity argument; likely folklore",
                                    "Nariai junction limits": "standard GR; not a publication candidate on its own"},
               handoff="CP37/QGC17 combined handoff received and verified; QGC18 not received; PRS24, PRS26–28 never received", verdict=v)
    print(counts, out["potentially_original"], v)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E281_282_matrix_publication.json"), "w"), indent=1)
