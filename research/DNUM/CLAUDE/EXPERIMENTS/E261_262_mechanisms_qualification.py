"""
CLAUDE-DNUM E261–E262 — mechanism comparison and publication qualification (CP37; registered in CLAUDE/VALIDATION/
CP37_preregistration.md, commit c64bde0, before this run). Literature hosts re-checked unreachable (arxiv.org, journals.aps.org
refused by the proxy); every source is 'recalled', 'principal-reported' or 'internal'; nothing was read in CP37.
 E261a seven mechanisms classified by what forms (ordinary domain / extensive mathematical geometry / physically distinct relativistic
       spacetime) at the established and the claimed level; registered: none reaches "physically distinct spacetime".
 E262a no CP37 row labelled original; every row has an allowed access label.
Output: DATA/E261_262_mechanisms_qualification.json
"""
import json, os
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
names = {1: "established prior art", 2: "independent reproduction", 3: "new application of established physics",
         4: "potentially original extension", 5: "potentially original theorem", 6: "unverified or speculative", 7: "falsified or withdrawn"}
LEVELS = ("ordinary domain", "extensive mathematical geometry", "physically distinct relativistic spacetime")


def mechanisms():
    return [
        dict(mechanism="1D degenerate-vacuum selection by wall excitations (E232/E247/E256/E257)", forms=LEVELS[0], established=LEVELS[0], claimed_max=LEVELS[0],
             evidence="domains of the lighter-mass vacuum grow; walls are ordinary field configurations in flat spacetime"),
        dict(mechanism="radiation-pressure recoil toward the heavy vacuum (E246/E257)", forms=LEVELS[0], established=LEVELS[0], claimed_max=LEVELS[0],
             evidence="momentum bookkeeping of transmitted/reflected linear waves; no geometry changes"),
        dict(mechanism="3D/2D thin-wall critical domains (E248/E258)", forms=LEVELS[0], established=LEVELS[0], claimed_max=LEVELS[0],
             evidence="Laplace-pressure bubbles; R_c = (d−1)σ/ΔP"),
        dict(mechanism="projected hard-core boson graph model fragmentation (E243–E245, E251–E255)", forms=LEVELS[1], established=LEVELS[1], claimed_max=LEVELS[1],
             evidence="a graph (2-regular, cycle decomposition) is a combinatorial state variable; no metric, causal structure or Lorentz symmetry is derived"),
        dict(mechanism="normalised geometric coupling (E252/E254)", forms=LEVELS[1], established=LEVELS[1], claimed_max=LEVELS[1],
             evidence="H_A and H_L differ by a constant plus a bounded (≤ K0) diagonal; changes crossovers, not the kind of object formed"),
        dict(mechanism="gravitating thin-wall junction (E249/E259)", forms=LEVELS[2], established=LEVELS[2], claimed_max=LEVELS[2] + " — but only as INPUT (GR assumed)",
             evidence="Minkowski/SdS gluing is standard GR; DNUM supplies σ and ε, not the spacetime; vacuum energy stands in for a thermal ΔP"),
        dict(mechanism="gravitating thermal environment (E260)", forms=LEVELS[0], established=LEVELS[0], claimed_max=LEVELS[0],
             evidence="bath gravity dominates the wall's by ρ/ΔP ≈ 39; the environment is cosmological (expanding/cooling), no static junction"),
    ]


def rows():
    g = D("E251_254_normalized_geometry.json"); dyn = D("E255_persistence_dynamics.json"); w = D("E256_wall_mode_isolation.json")
    r = D("E257_recoil_reversal.json"); d2 = D("E258_2d_disc_recoil.json"); j = D("E259_260_junction_global_thermal.json")
    S = w["summary"]; pk = r["packets"]
    R = [
        ("E251: N = 16, t/K = 100 (unnormalised): P_squares = %.10f, P_connected = %.10f; ⟨largest component⟩ = %.3f N, ⟨#components⟩ = %.3f. "
         "Square suppression does NOT establish connectivity (60 %% of weight is fragmented)" % (g["E251"]["16"]["P_squares"], g["E251"]["16"]["P_connected"],
                                                                                                 g["E251"]["16"]["E_largest_frac"], g["E251"]["16"]["E_ncomp"]), 2,
         "Principal PRS25 numbers", "principal-reported", "reproduced to 1e-10; withdrawal of the connectivity implication recorded"),
        ("E252: t*_B = t*_A/N exactly (6.900, 9.526, 10.195); D(G) = N(N−4) + 3n3 + 2n4 verified on every orbit; 0 ≤ E0(H_L) − K0(N−4) − E0(H_A) ≤ K0", 3,
         "Graph Laplacian vs adjacency (spectral graph theory)", "recalled", "energy-density bound K0/N; states differ (fidelity reported), no state equivalence inferred"),
        ("E253: ρ ≤ 1/3: optimum −2m, unique iff N − 3m ∈ {0,1}, else degenerate (includes extensive rings); ρ ≥ 2/3: −2(N−m); hull C3¹–C4²–C3²; m = 2: two extensive rings optimal; C36 D3 sign corrected", 4,
         "E243d (internal); XX-chain spectrum (recalled)", "internal", "corrects C36 §7 'microscopic optimum at every density'; originality unverified"),
        ("E254: normalised crossover saturates: t*_B = 6.90, 9.53, 10.19, 10.43 (N = 8–20); all six frozen asymptotic models fail the 5 % held-out gate at N = 20 (best 6 %); fixed m = 2 connectivity at t/K0 = 10 stays below 1/2 (E254b F)", 3,
         "—", "internal", "finite-size atlas only; no thermodynamic-limit claim"),
        ("E255: symmetric-sector unitary dynamics at t*_B: the connected start keeps a diagonal-ensemble excess of +0.42 (N = 12) / +0.30 (N = 16) connected weight over the ground state (finite-size memory); the all-squares start does not; no class is exactly conserved", 3,
         "eigenstate thermalisation / diagonal ensemble (recalled)", "recalled", "symmetric sector only; not the full thermal ensemble"),
        ("E256: mode-isolated interventions: Δf(sham) = %.3f, shape-mode removed %.3f, continuum removed %.3f, both removed %.3f — shape mode neither necessary nor sufficient; contributions roughly additive" %
         (S["F"]["delta"][0], S["D"]["delta"][0], S["C"]["delta"][0], S["E"]["delta"][0]), 3,
         "wobbling-kink radiation (Manton–Merabet 1997, recalled)", "UNREAD (recalled)", "calibration gate E256a failed for E (2.4 % > 2 %); preserved"),
        ("E257: every incident linear packet (30 runs, both sides, η = 0.1, 0.3, 0.6) pushes the wall toward the HEAVY side; transmitted momentum k_L > k_H; reversal would need R > (k_L − k_H)/(k_L + k_H), max observed heavy-side R = %.3f" %
         max(x["R"] for x in pk if x["side"] == "heavy"), 3, "radiation pressure on kinks (Romańczukiewicz 2017, principal-reported; Forgács–Lukács–Romańczukiewicz negative radiation pressure, recalled)", "UNREAD (recalled)",
         "registered reversal prediction FALSIFIED; H37-5 not supported in the explored linear regime"),
        ("E258: 2D discs: excitation lengthens light-disc collapse +%.1f %% and heavy-disc collapse %+.1f %% (registered shortening not observed)" % (100 * d2["rel_change_light"], 100 * d2["rel_change_heavy"]), 6,
         "—", "internal", "one phase, one amplitude; E258a F"),
        ("E259: static junction R_* = R_flat/(1 + 3g/4), β_out = (1 − g/4)/(1 + 3g/4); β_out = 0 at g = 4 coincides with the Nariai limit (27 m²χ = 1, degenerate horizons); always unstable (V'' < 0)", 3,
         "Blau–Guendelman–Guth 1987; Berezin–Kuzmin–Tkachev 1987; Nariai (recalled)", "recalled", "consistent with the standard sign classification; the closed form may be known"),
        ("E260: radiation bath cannot be static (ρ + 3p > 0); (H R_c)² = (4/3) g_th ρ/ΔP; DNUM lattice ρ/ΔP ≈ %.0f" % j["E260"]["dnum_lattice"]["rho_over_dP"], 1,
         "Friedmann equations (recalled)", "recalled", "no vacuum-substitution claim"),
    ]
    return R


if __name__ == "__main__":
    prev = D("E250_qualification.json")["matrix"]
    rows_ = list(prev["rows"]) + [dict(claim=a, category=b, category_name=names[b], closest=c, access=d, difference=e, added="CP37") for a, b, c, d, e in rows()]
    counts = {names[i]: sum(1 for r in rows_ if r["category"] == i) for i in range(1, 8)}
    allowed = {"UNREAD (recalled)", "recalled", "internal", "principal-reported", "—"}
    new = [r for r in rows_ if r.get("added") == "CP37"]
    mech = mechanisms()
    v = dict(E261a=bool(all(m["claimed_max"] != LEVELS[2] for m in mech)),
             E262a=bool(all(not r["category_name"].startswith("original") for r in new) and all(r["access"] in allowed for r in new)))
    out = dict(experiment="E261-E262", mechanisms=mech, matrix=dict(counting_rule=prev["counting_rule"] + " CP37 rows appended; earlier rows unchanged.", rows=rows_, counts=counts),
               potentially_original=counts["potentially original extension"] + counts["potentially original theorem"],
               readiness="P02 > P03 > P01 unchanged; nothing submitted; P01 and P02 private; no novelty claimed",
               handoff="PRS25 combined handoff not received (CP36-A–D, QGC11–14); PRS24 never received", verdict=v)
    print(counts, out["potentially_original"], v)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E261_262_mechanisms_qualification.json"), "w"), indent=1)
