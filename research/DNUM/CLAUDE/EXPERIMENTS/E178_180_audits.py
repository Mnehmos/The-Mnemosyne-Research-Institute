"""
CLAUDE-DNUM E178 (formal audit of X29), E179 (semiclassical set-up; parent-background timescale check), E180 (publication and
originality matrix). PRS17 / VO13 §10–§12. Literature: every source below marked "unread" or "recalled" was NOT accessible in this
session (DNS failure for arxiv.org, doi.org, journals.aps.org); "principal summary" = PRS17 §3/§6, attributed, provisional.
"verified citation" = bibliographic details confirmed by search in earlier checkpoints (P01 bibliography, PRIOR_ART ✅ rows).
PRE-REGISTERED:
 E178a  every X29 proposition is listed with hypotheses, statement, proof location, domain counterexample, literature status and
        logical type (necessary / sufficient / both); no proposition is labelled "theorem" without a proof location in the repo.
 E179a  parent-background change of the influx energy density over the inner-horizon survival window, Delta ln rho_in =
        4 H_parent dv_*, is < 1e-30 for every E154 window and H_parent in {H_0 today, H(t = 1 s)}.
 E180a  every matrix row has exactly one category 1–7, a closest-work entry with an access status, and a stated difference;
        no originality percentage appears; category counts are reported with the counting rule "one row per listed claim".
Output: DATA/E178_180_audits.json
"""
import json, os, math
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))

PROPS = [
 dict(id="P1", name="Lemma E' (kinematic untrapping bound)", type="necessary",
      hyp="spherical symmetry; Misner–Sharp mass; outgoing radial null geodesic with theta_+ < 0 at i, theta_+ = 0 first at f, theta_- < 0 at f",
      stmt="Delta m = m_i - m_f >= m_i - R_i/2, i.e. Delta m/m_i >= 1 - 1/C_i", proof="C30 §E174; E174_defocusing_audit.py (E174b)",
      outside="E174c post hoc: closed dust FRW sphere untraps by theta_- turning positive, NEC holds (route: neck/antipode)",
      lit="standard trapped-surface kinematics; Hayward 1994/1996 recalled (unread)"),
 dict(id="P2", name="Raychaudhuri defocusing condition", type="necessary",
      hyp="Einstein-form effective equations; affine radial null ray; R' < 0 at i and R' >= 0 at f",
      stmt="int R T_kk dlambda < 0 on [i, f] (NEC fails on the ray); Q > 1", proof="C29 §E162 (sympy E162a)",
      outside="no field equation (kinematic P1 still holds)", lit="Raychaudhuri/Penrose focusing (standard; recalled)"),
 dict(id="P3", name="Lemma M (Misner–Sharp monotonicity)", type="necessary",
      hyp="spherical symmetry; Einstein form; DEC; untrapped region; outward spacelike/null direction", stmt="m non-decreasing outward",
      proof="C29 §E164 (identity E164a)", outside="trapped regions (E174: m can fall along trapped outgoing rays inside matter)",
      lit="Hayward PRD 53, 1938 (1996): principal summary confirms this content; unread here"),
 dict(id="P4", name="Corollary T", type="necessary (for the AF, R-monotone class)",
      hyp="P3 + asymptotically flat R-monotone slice + DEC outside the outermost marginal sphere S_m", stmt="R(S_m) <= 2M",
      proof="C29 §E163/E164", outside="phantom walls (DEC fails; all 12 have M_ADM < 0, constraints rechecked E177); closed parents "
      "beyond the equator (not R-monotone); cosmological exteriors (not AF; P6c applies instead)", lit="follows from Hayward 1996 (unread)"),
 dict(id="P5", name="Homogeneity lemma", type="necessary (impossibility within FRW)",
      hyp="exactly homogeneous region; trigger = local scalar of fields and finitely many derivatives",
      stmt="no local trigger distinguishes trapped from untrapped spheres on a homogeneous slice", proof="C29 §E165",
      outside="inhomogeneous local-field dynamics (E172: local density triggers act as phase fronts; no centre signal needed)", lit="elementary"),
 dict(id="P6a", name="Lemma W (CP28)", type="necessary",
      hyp="thin shell sigma > 0, any surface EOS; de Sitter interior; Schwarzschild exterior", stmt="beta_out < 0 once H^2 R^3 / 2 > M",
      proof="C28 §E158", outside="thick walls (P4), sigma < 0 (E157)", lit="Blau–Guendelman–Guth 1987, Farhi–Guth 1987 (recalled; unread)"),
 dict(id="P6c", name="Lemma W_c (CP30; cosmological exterior)", type="necessary",
      hyp="thin shell sigma > 0; de Sitter interior H_in; exterior Misner–Sharp m_out = H_ext^2 R^3/2 + dM at the shell",
      stmt="beta_out = [2 dM + (H_ext^2 - H_in^2 - kappa^2) R^3]/(2 kappa R^2); obstruction beyond R_* if H_in^2 + kappa^2 > H_ext^2",
      proof="C30 §E175 (sympy E175a)", outside="H_ext^2 >= H_in^2 + kappa^2 (shell co-moves with a faster parent); thick walls",
      lit="bubbles in FRW backgrounds (recalled, unread); Easson 2026 (principal summary only)"),
 dict(id="P7", name="Proposition H (tied spin fluid)", type="necessary",
      hyp="barotropic bare matter 0 <= p' <= eps'; tied correction -alpha n^2 in eps and p; 0 <= c_s,eff^2 <= 1",
      stmt="eps_eff' < 0 only where p' = eps' (bare matter exactly stiff)", proof="C30 §E173 (E173e)",
      outside="spin as independent fluid/field (ghost-like or spinor dynamics); non-barotropic spin", lit="Popławski EC papers unread"),
 dict(id="P8", name="Inner-horizon budget B_max (CP28)", type="conditional estimate",
      hyp="2-D Polyakov s-wave flux, Unruh-type state, onset at trapping", stmt="survival window dv_* = B_max/kappa_-, B_max = (1/2) ln(12 rho_P/rho_c)",
      proof="C28 §E154", outside="4-D RSET (not computed); degenerate horizons (E155)", lit="Carballo-Rubio et al. 2024 (principal summary)"),
]
X29_ROUTES = dict(
    a="exterior NEC violation (P1, P2)", b="DEC deficit outside S_m (P4)", c="neck / topology change / loss of global hyperbolicity",
    d_CP29="non-local trigger or superluminal homogeneous transition — the superluminal part is WITHDRAWN (E171); homogeneous local "
           "triggers need no front (E172). Replaced by (d'): the effective matter must be well posed; spin-tied bounces need stiff bare matter (P7)")
NOT_EXHAUSTIVE = ["non-asymptotically-flat parents (P6c leaves the H_ext^2 >= H_in^2 + kappa^2 branch open)", "non-spherical dynamics",
                  "theories without an Einstein-form effective description", "initial data already containing anti-trapped regions or necks",
                  "quantum nucleation (needs an action and boundary-value problem; none specified)", "independent spin fields (spinor dynamics)"]

MATRIX = [
 # claim, category, closest work, access, difference
 ("P01: Class I Killing-power capture bound 108 pi sigma T^4 r_g^2", 3, "capture cross-section 27 pi r_g^2 and transfer invariants (Lindquist 1966; Cunningham 1975)", "verified citations (P01 refs 2, 4)", "the bound equals the isotropic-bath limit 4 sigma T^4 x 27 pi r_g^2; new only as an application to emitter classes"),
 ("P01: Class II bounds 4 pi and 32 pi arsinh(1/sqrt2)", 4, "same as above; no published channel-count bound known to us", "verified citations; no systematic search", "sums peak occupancy per inner channel; not found in cited works"),
 ("P01: single static shell <= 0.925 pi (DEC 0.68 pi)", 4, "none identified", "no search", "numerical optimum, no closed form"),
 ("P01: captured-photon blueshift transition a_* = 0.95097918...", 4, "Gates–Hadar–Lupsasca 2020/2021; Su et al. 2024", "verified citations (P01 refs 6, 12, 13)", "they treat photons reaching infinity; P01 treats the supremum over the captured set"),
 ("P01: fourth/third-power frequency weights on a Killing screen", 2, "Lindquist 1966 (I/nu^3 invariance)", "verified citation", "independent reproduction applied to capture"),
 ("P02: ln D <= 2 sqrt2 (G/c^2) int dM_p / r", 5, "Buchdahl 1959; Ivanov 2002; Andréasson 2008; Karageorgis–Stalker 2008", "unread (P02 §12)", "central redshift vs 1/r-weighted proper mass without a compactness assumption; comparison not yet made"),
 ("P02: constant 2 sqrt2 optimal (explicit stiff-fluid family)", 5, "as above", "unread", "part of the P02 theorem"),
 ("P02: cavity constant kappa in [1/(2 sqrt2), 4/(5 ln5)]", 4, "maximal redshift of anisotropic spheres (Bondi 1964 and successors, L82)", "unread", "cavity resource bound; interval not closed"),
 ("Shell towers: kappa = 4/(5 ln 5) for vacuum-separated thin shells", 5, "thin-shell stability (Brady–Louko–Poisson 1991)", "verified citation (abstract)", "restricted theorem for shell towers"),
 ("PR06.1 conjecture kappa_DEC = 4/(5 ln 5)", 7, "—", "—", "falsified by the E112 counterexample and the PRS08 closed form"),
 ("P03 candidate: exact Mellin–Barnes period series of effective dust collapse", 4, "qOS / effective-LQG collapse literature (L89)", "unread", "theorem proved here; the integral may already be evaluated there — novelty unverified"),
 ("CP27: branch-wise convergence of the period series at z = 1", 7, "—", "—", "withdrawn (E-CP28-1): only the paired series converges"),
 ("DTR identity d ln q/dv = -(1/2) d_r f", 2, "Dray–'t Hooft–Redmount / Ori-type analyses (L90, L93)", "recalled; unread", "independent reproduction"),
 ("CL-178 mass-inflation criterion", 7, "—", "—", "withdrawn (E-CP27-1)"),
 ("E151 budget B <= 45–61", 7, "—", "—", "withdrawn (dimension error, E-CP28-2)"),
 ("Corrected s-wave budget B_max = (1/2) ln(12 rho_P/rho_c)", 3, "Polyakov s-wave flux (standard); Carballo-Rubio et al. 2024", "principal summary only", "closed form of a standard estimate in this model; conditional"),
 ("M_crit = sqrt(8/(9 pi rho_c)) and generalised criterion (E156, E161)", 3, "mass gap for horizon formation in effective collapse models (recalled)", "unread", "closed-form family statement and plateau bound"),
 ("Planck-density label in CP25–CP28", 7, "—", "—", "corrected: 2.11355e96 = 0.41 rho_P (E-CP29-1)"),
 ("Lemma W (any positive-energy wall, any surface EOS)", 3, "Blau–Guendelman–Guth 1987; Farhi–Guth 1987", "recalled; unread", "extends the conservative thin-wall sign analysis to arbitrary surface EOS"),
 ("Lemma E / E' (untrapping needs Delta m >= m - R/2)", 3, "trapped-surface kinematics (Hayward)", "recalled; unread", "explicit fractional form 1 - 1/C_i; kinematic, any m(u, v)"),
 ("Corollary T (thick walls relocate the deficit)", 2, "Hayward PRD 53, 1938 (1996)", "principal summary", "reproduction of monotonicity plus an application to thick walls"),
 ("No local trigger inside homogeneous matter (E165)", 3, "elementary consequence of homogeneity", "—", "application"),
 ("Karlhede invariant detects horizons in vacuum", 1, "Karlhede, Lindström & Åman 1982", "recalled; unread", "reproduced (sign convention corrected)"),
 ("Mass inflation without Cauchy horizons (E166)", 2, "Carballo-Rubio et al., PRL 133, 181402 (2024)", "principal summary", "independent reproduction in a Hayward-type prescribed geometry"),
 ("CP29: v_req > 1 iff the boundary is trapped (CL-201 part)", 7, "—", "—", "withdrawn (E171: comoving light-travel criterion; window-dependent)"),
 ("Proposition H (spin-tied fluid well-posedness)", 4, "effective spin-fluid cosmology (Popławski; EC literature)", "unread", "sound-speed obstruction for inhomogeneous spin-tied bounces; novelty unverified"),
 ("Lemma W_c (cosmological exterior)", 3, "bubble junctions in FRW backgrounds (recalled); Easson 2026", "unread / principal summary", "background-subtracted form of the thin-shell obstruction"),
 ("Child event horizon cuts off late parent inflow (E176)", 3, "standard inflationary event-horizon reasoning", "—", "applied to the E167 child"),
 ("Original DNUM accretion-driven child expansion", 6, "Popławski EC cosmogenesis (L35)", "verified citation (L35 row)", "no consistent geometry found; E176 limits late inflow to a finite window"),
 ("Relativistic (Malament–Hogarth) computation", 1, "Pitowsky 1990; Hogarth 1992/94; Etesi–Németi 2002", "verified citations (L1–L6)", "prior art; DNUM adds no new result"),
 ("Black-hole cold-sink energy (CMB, Dyson spheres)", 1, "Opatrný et al. 2017; Hsiao et al. 2021", "verified citations (L28, L29)", "prior art; P01 bounds the rate instead"),
 ("Thorne spin-up limit 0.998 / efficiency 0.30", 2, "Thorne 1974", "verified (L25)", "reproduced (E35-B: 0.304)"),
 ("CL-110 spin-equilibrium efficiencies 0.97 / 0.65", 7, "—", "—", "withdrawn (CL-110-ERR)"),
]
CATS = {1: "established prior art", 2: "independent reproduction", 3: "new application of established physics", 4: "potentially original extension",
        5: "potentially original theorem", 6: "unverified or speculative", 7: "falsified or withdrawn"}

if __name__ == "__main__":
    out = dict(experiment="E178_E180")
    okA = all(all(p.get(k) for k in ("hyp", "stmt", "proof", "outside", "lit", "type")) for p in PROPS)
    out["E178"] = dict(propositions=PROPS, routes=X29_ROUTES, not_exhaustive=NOT_EXHAUSTIVE,
                       classification="X29 downgraded to conditional classification X30 (C30 §E178); exhaustiveness NOT established")
    # E179
    H0 = 2.27e-18; H1 = 1 / (2 * 1.0)      # today; radiation era t = 1 s (H = 1/(2t))
    e154 = json.load(open(os.path.join(ROOT, "DATA", "E154_dimensional_budget.json")))
    rows = []
    for r in e154["cases"]:
        for name, H in (("H0", H0), ("H(1 s)", H1)):
            rows.append(dict(M_msun=r["M_msun"], rho_c=r["rho_c"], H=name, dv_s=r["dv_allowed_s"], dln_rho_in=4 * H * r["dv_allowed_s"]))
    out["E179"] = dict(state="Unruh-type (regular on the past horizon of the formed hole), influx from the parent treated as a test flux",
                       approximation="2-D Polyakov s-wave for the flux; 4-D RSET NOT computed (no background solution with a specified state is available)",
                       distinctions=["finite blueshift ln q (E166, geometric)", "divergent test-field stress-energy (only for eternal Cauchy horizons)",
                                     "backreacted evolution (not computed)"],
                       parent_background=rows, max_dln=max(x["dln_rho_in"] for x in rows))
    okB = out["E179"]["max_dln"] < 1e-30
    counts = {CATS[c]: sum(1 for m in MATRIX if m[1] == c) for c in CATS}
    okC = all(m[1] in CATS and m[2] and m[3] and m[4] for m in MATRIX)
    out["E180"] = dict(counting_rule="one row per listed claim; no percentages", rows=[dict(claim=m[0], category=m[1], category_name=CATS[m[1]],
                       closest=m[2], access=m[3], difference=m[4]) for m in MATRIX], counts=counts)
    out["verdict"] = dict(E178a=bool(okA), E179a=bool(okB), E180a=bool(okC), n_rows=len(MATRIX))
    print(json.dumps(out["verdict"]), counts, out["E179"]["max_dln"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E178_180_audits.json"), "w"), indent=1)
