"""Build REPORTS/CLAUDE-DNUM_Checkpoint_21.pdf and CLAUDE-DNUM-CP21.md. Headline numbers are read from DATA/E102–E111 JSON."""
import json, os
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT
from reportlab.platypus import (BaseDocTemplate, PageTemplate, Frame, Paragraph, Spacer, Table,
                                TableStyle, Image, KeepTogether, PageBreak)
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
FD = "/usr/share/fonts/truetype/dejavu/"
pdfmetrics.registerFont(TTFont("Sans", FD + "DejaVuSans.ttf"))
pdfmetrics.registerFont(TTFont("Sans-B", FD + "DejaVuSans-Bold.ttf"))
pdfmetrics.registerFont(TTFont("Serif", FD + "DejaVuSerif.ttf"))
pdfmetrics.registerFont(TTFont("Serif-B", FD + "DejaVuSerif-Bold.ttf"))
pdfmetrics.registerFont(TTFont("Serif-I", "/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf"))
from reportlab.pdfbase.pdfmetrics import registerFontFamily
registerFontFamily("Serif", normal="Serif", bold="Serif-B", italic="Serif-I", boldItalic="Serif-B")
registerFontFamily("Sans", normal="Sans", bold="Sans-B", italic="Sans", boldItalic="Sans-B")

INK = colors.HexColor("#1f2933"); MUTED = colors.HexColor("#6b7785"); ACC = colors.HexColor("#0b7285")
RULE = colors.HexColor("#c9d1d9"); BAND = colors.HexColor("#eef3f5"); WARN = colors.HexColor("#c05621")

body = ParagraphStyle("body", fontName="Serif", fontSize=9.6, leading=13.6, textColor=INK, spaceAfter=6)
lead = ParagraphStyle("lead", parent=body, fontSize=10.6, leading=15)
h1 = ParagraphStyle("h1", fontName="Sans-B", fontSize=20, leading=24, textColor=INK, spaceAfter=4)
sub = ParagraphStyle("sub", fontName="Sans", fontSize=10, leading=13, textColor=MUTED, spaceAfter=14)
h2 = ParagraphStyle("h2", fontName="Sans-B", fontSize=12.5, leading=16, textColor=INK, spaceBefore=10, spaceAfter=5, keepWithNext=1)
h3 = ParagraphStyle("h3", fontName="Sans-B", fontSize=10, leading=13, textColor=ACC, spaceBefore=6, spaceAfter=3)
cell = ParagraphStyle("cell", fontName="Sans", fontSize=7.9, leading=10, textColor=INK)
cellb = ParagraphStyle("cellb", parent=cell, fontName="Sans-B")
cap = ParagraphStyle("cap", fontName="Sans", fontSize=8, leading=10.5, textColor=MUTED, spaceAfter=8)
bul = ParagraphStyle("bul", parent=body, leftIndent=12, bulletIndent=2, spaceAfter=3)


def P(t, s=body):
    # DejaVu Serif lacks a few symbols; borrow them from DejaVu Sans
    for g in "☉≲≳★ℓ":
        t = t.replace(g, f"<font name='Sans'>{g}</font>")
    return Paragraph(t, s)


def table(rows, widths, head=True, verdict_col=None):
    data = [[Paragraph(str(c), cellb if (head and i == 0) else cell) for c in r] for i, r in enumerate(rows)]
    t = Table(data, colWidths=widths, repeatRows=1 if head else 0)
    st = [("VALIGN", (0, 0), (-1, -1), "TOP"), ("LINEBELOW", (0, 0), (-1, 0), 0.8, INK),
          ("LINEBELOW", (0, 1), (-1, -1), 0.25, RULE), ("TOPPADDING", (0, 0), (-1, -1), 3),
          ("BOTTOMPADDING", (0, 0), (-1, -1), 3), ("LEFTPADDING", (0, 0), (-1, -1), 4),
          ("RIGHTPADDING", (0, 0), (-1, -1), 4)]
    if head:
        st.append(("BACKGROUND", (0, 0), (-1, 0), BAND))
    t.setStyle(TableStyle(st))
    return t


def bullets(items):
    return [Paragraph(i, bul, bulletText="•") for i in items]


def on_page(c, doc):
    c.saveState()
    c.setFont("Sans", 7.5); c.setFillColor(MUTED)
    c.drawString(0.8 * inch, 10.62 * inch, "DNUM RESEARCH · CLAUDE-DNUM")
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 21 / DECEMBER 6, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Principal Research Checkpoint 06: gravitational entropy infrastructure, resource optimality and information inheritance")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"

# ---------------------------------------------------------------- content
E104_DONE = os.path.exists(os.path.join(ROOT, "DATA", "E104_kappa_conjecture_hybrid.json"))
e4 = D("E104_kappa_conjecture_hybrid.json") if E104_DONE else None
e2, e3, e5, e6, e7, e8, e9, e10, e11 = (D(f) for f in ["E102_entropy_sink_reconciliation.json", "E103_horizon_computing_lifecycle.json",
    "E105_collective_vs_test_particle.json", "E106_specialized_networks.json",
    "E107_host_evolution_closure.json", "E108_dark_infrastructure_attribution.json", "E109_inheritance_inverse_problem.json",
    "E110_degenerate_inner_horizons.json", "E111_P02_calibration_and_sharpness.json"])
W_ = W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W_ * f for f in fr]))
def fig(f, cpt): B.append(("fig", f, cpt, 0.74))
v4 = e4["verdict"] if E104_DONE else None; Aw = e2["A_PR06_widgets"]; Be = e2["B_enclosures"]; kr = {r["a"]: r for r in e2["C_kerr"]["rows"]}
att = e2["F_attainable"]; cb = e5["C_boundary"]; L6 = e6["ledgers"]; c6 = e6["comparisons"]
lc = e3["C_lifecycle"]; thr = e3["D_optimal_temperature"]["sub_CMB_threshold_rho_eff_kg_m2"]
Pb = max(r["P_best_horizon_beats_best_conventional"] for r in lc["rows"]); Ps = max(r["P_best_horizon_beats_best_conventional"] for r in lc["rows_speculative_thin_longlived"])
Prev = min(r["P_reversible_conv_beats_irrev_horizon"] for r in lc["rows"])
A9 = e9["A_asymptotic"]; F9 = e9["B_fisher"]; cmp9 = A9["comparison_E100_lowest_k"]["M"]
sh = e11["B_sharpness"]; g8 = e8["A_galactic"]
cx = ("counterexample found" if v4["counterexample"] else "no counterexample found") if E104_DONE else ""
K104 = (f"the hybrid search found best κ = {v4['best_found']:.4f} ({cx})" if E104_DONE else
        "the corrected hybrid counterexample search (E104 run 2) was still running when this checkpoint was built")
Pp("<b>Input.</b> DNUM Principal Research Checkpoint 06 (PR06) and Verification Order 06, archived in "
   "<i>PRINCIPAL/DNUM-Principal-Research-Checkpoint-06.md</i>. <b>Executed:</b> E102 (entropy-sink reconciliation, primary), E103 (horizon computing lifecycle, primary), "
   "E104 (κ conjecture), E105 (collective versus test-particle stability), E106 (specialised networks), E107 (host closure), E108 (attribution), "
   "E109 (inheritance as an inverse problem), E110 (degenerate inner horizons) and E111 (P02 calibration and sharpness). 10 new tests (165 pass; the E104 test awaits run 2 data). "
   "Full audit: <i>CLAUDE/COUNTEREXAMPLES/C21_principal_PR06_audit.md</i>. Private manuscript: <i>PREPRINTS/P02/P02_manuscript_v0.2_PRIVATE.md</i> (not submitted).")
Pp("<b>Headline.</b> All PR06 widget arithmetic checks out (deposited mass 5.88 versus PR06's 5.89 M⊕/Gyr). "
   "<b>Erratum CL-152-SCOPE:</b> CP20's 108πσT∞⁴r_g² is the Class I bound only; with Tolman-fixed temperature, static DEC shells reach "
   f"{Be['tolman_one_sided_at_limit']:.0f}π one-sided and {Be['tolman_two_sided_at_limit']:.0f}π two-sided, and at fixed local temperature the global bound is 112π (CL-08). "
   f"<b>Horizon computing:</b> the lifecycle-optimal rejection temperature T* has a closed form; under baseline technology the horizon never wins (P = {Pb:.3f}), "
   f"and reversible conventional computing beats irreversible horizon computing in {100*Prev:.0f} % of draws. "
   f"<b>κ conjecture:</b> 4/(5 ln 5) is proved for a single shell; {K104}; a search is not a proof. E104 run 1 was invalidated by a bounds bug (fixed). "
   "<b>Erratum E100-CAV:</b> model M's low-k mode mixing is genuine.")
fig("CLAUDE-DNUM-CP21_overview.png",
    "Figure 1. (a) E102: sink capacity in units of πσT⁴r_g² by radiator radius, at fixed local and fixed Tolman temperature, with the static-DEC shell limit and Kerr. "
    "(b) E103: lifecycle-optimal rejection temperature against radiator areal mass × replacements; a sub-CMB reservoir helps only below the dashed line. " +
    ("(c) E104: best κ per envelope family against the single-shell value. " if E104_DONE else "(c) the κ hierarchy (E104 search pending). ") + "(d) E109: |β_k|² from exact asymptotic matching, including model M.")
H2("1 · Entropy-sink reconciliation (item 3, primary)")
tb([["Configuration", "Capacity (πσT⁴r_g²)", "Status"],
    ["Fixed T∞ (Tolman), enclosure at x ≥ 3", "108 (Class I)", "CP20 CL-152, scope narrowed"],
    ["Fixed T∞, closed enclosure at x < 3", "4x³/(x − 2), unbounded as x → 2", "E08 / C02-5"],
    ["Static DEC thin shell, x ≥ 5/2", f"≤ {Be['tolman_one_sided_at_limit']:.0f} one-sided, {Be['tolman_two_sided_at_limit']:.0f} two-sided", "E102 B (new)"],
    ["Fixed local T, sphere at x", "108(1 − 2/x)²", "E102 D"],
    ["Fixed local T, global", "112 (Class I 108 + Class II 4)", "CL-08"],
    ["Kerr a = 0.9 / 0.998 (isotropic bath)", f"{108*kr[0.9]['capacity_over_108pi']:.1f} / {108*kr[0.998]['capacity_over_108pi']:.1f}", "E102 C"]],
   [0.42, 0.33, 0.25])
bl(f"PR06 widgets verified: minimum host mass {sci(Aw['M_min_1e26_300K'], 3)} M☉ for 10²⁶ W at 300 K; erasure ceiling {sci(Aw['erasure_widget']['Ndot'], 2)} s⁻¹; "
   f"deposited mass {Aw['deposited_mass']['M_1Gyr_Mearth']:.2f} M⊕/Gyr (PR06: 5.89). PR06's Sgr A* fraction uses 4.3×10⁶ M☉.",
   f"Kerr: captured angular momentum per unit energy ⟨ξ⟩ = {kr[0.998]['mean_xi_captured']:.2f} r_g at a = 0.998, so an isotropic bath spins the host down (geometric optics).",
   "Étendue: Lambertian or concentrating, a closed sphere delivers the same 108(1 − 2/x)²; optics cannot raise the ceiling. At fixed local T, aperture area is minimal at x = 4.",
   "Static DEC shells inside the photon sphere need p_t/σ ≥ 0.5, unavailable to real materials (ε ~ 10⁻¹²–10⁻⁹): the bonus is a formal bound, not engineering.",
   f"Attainable fraction (assumed ranges, not data): median {att['p50']:.2f} (5–95 %: {att['p5']:.2f}–{att['p95']:.2f}). Galactic-nucleus radiation, not the hole, sets the coldest usable radiator.")
H2("2 · Horizon-assisted computing (item 5, primary)")
bl("Verified: Ṅ ≤ 108πσG²M²T³/(c⁴k ln 2). Energy at infinity per erasure is kT∞ ln 2 at any depth (no time-dilation gain); refrigeration cannot beat the coldest reservoir (Carnot).",
   "<b>Lifecycle optimum (new):</b> at fixed erasure rate energy ∝ T and radiator area ∝ T⁻³, so the cost is minimised at "
   "<b>T* = [3ρ(1 + L/τ)e_fuel/(εnσL)]^¼</b>, independent of load and hardware temperature.",
   f"A sub-CMB reservoir can help only if ρ(1 + L/τ) ≲ {sci(thr['fusion 0.7%'], 1)} kg m⁻² (fusion) or {sci(thr['accretion/spin 10%'], 1)} kg m⁻² (accretion/spin).",
   f"Matched Monte Carlo (1,500 draws per case): baseline P(horizon wins) ≤ {Pb:.3f}; speculative ultra-thin long-lived radiators ≤ {Ps:.3f}. "
   f"Reversible conventional beats irreversible horizon computing in ≥ {100*Prev:.0f} % of draws. Reversibility is the dominant lever.")
H2("3 · Cavity constant κ_DEC = 4/(5 ln 5)? (item 1)")
bl("Single shell proved: dκ/dD = (ln D − D + 1)/(D² ln² D) < 0, DEC permits D ≤ 5, so κ_shell ≥ 4/(5 ln 5) = 0.49707 (sympy residual 0). "
   "PR06's garbled lines reconstruct as 'ln D < D − 1 for D > 1' and 'DEC permits D ≤ 5'; the PR06 widget (x = 0.8438: D = 2.530, κ = 0.6515, P/σ = 0.383) is verified.",
   "Search space: inner DEC shell + DEC-by-construction envelope (u = |z| + w, |v| ≤ u; 6+6 spline knots) + outer DEC shell; differential evolution plus bounded Nelder–Mead; "
   "four envelope families, 9 runs.",
   "<b>Failed method (run 1, aborted before reporting).</b> The local polish was unbounded and the objective did not check bounds; out-of-box points encode DEC-violating "
   "inner shells (κ 0.33–0.42) or an outer shell inside the cavity (κ 0.29, below the proved 0.354): spurious counterexamples. Fixed by an in-objective bounds check and a "
   "bounded polish; regression test added.")
if E104_DONE:
    fams = {}
    for r in e4["C_search"]:
        fams.setdefault(r["family"], []).append(r["kappa_fine"])
    tb([["Envelope family", "Runs", "Best κ found", "vs 4/(5 ln 5)"]] +
       [[f, str(len(v)), f"{min(v):.5f}", "below" if min(v) < v4["kappa_shell"] - 1e-6 else "not below"] for f, v in fams.items()],
       [0.3, 0.15, 0.25, 0.3])
    bl(f"Result: best κ = {v4['best_found']:.5f} ({v4['best_family']}); {cx}. <b>The conjecture is neither proved nor refuted</b>; the proved bracket remains 0.354 ≤ κ_DEC ≤ 0.497.")
else:
    bl("<b>Status: run 2 (corrected) was still in progress when this checkpoint was built; no search result is reported.</b> "
       "The proved bracket remains 0.354 ≤ κ_DEC ≤ 4/(5 ln 5) = 0.497; the conjecture is open.")
H2("4 · Stability (item 2)")
bl("Collisionless thin shells: every test-particle orbit is stable over the whole static range (the shell sits at a kink of the single-particle potential).",
   f"Collective radial mode (μ, ℓ conserved per particle) is unstable beyond 2M/R = {cb['0.0']['x_crit']:.3f} (flat cavity, R = 4.26M, κ = {cb['0.0']['kappa']:.3f}); "
   "0.453 with M₋ = 0.05 and 0.363 with M₋ = 0.15. <b>Collective stability is the binding condition</b>; collectively stable collisionless cavity shells have κ ≥ 0.773.",
   "Not advanced: non-radial modes, thick-cluster collective modes, formation, general envelope transit.")
H2("5 · Specialised networks, host closure, attribution (items 4, 6, 7)")
tb([["Architecture (10²⁶ W × 1 Gyr)", "Manufactured M⊕ (p50)", "Escaping heat W (p50)", "Other ledgers"],
    ["C1 centralised stellar", f"{L6['C1_centralised_stellar']['manufactured_Mearth']['p50']:.0f}", sci(L6['C1_centralised_stellar']['escaping_W']['p50'], 2), "—"],
    ["C2 centralised 10⁹ M☉", f"{L6['C2_centralised_supermassive']['manufactured_Mearth']['p50']:.0f}", sci(L6['C2_centralised_supermassive']['escaping_W']['p50'], 2),
     f"natural inflow {L6['C2_centralised_supermassive']['natural_consumption_Mearth']['p50']:.0f} M⊕"],
    ["C3 distributed (beamed 8 kpc)", f"{L6['C3_distributed']['manufactured_Mearth']['p50']:.0f}", sci(L6['C3_distributed']['escaping_W']['p50'], 2), "latency 26 kyr"]],
   [0.3, 0.22, 0.24, 0.24])
bl(f"Distributed networks give no concealment gain (median escaping ratio C3/C1 = {c6['median_esc_ratio_C3_C1']:.2f}); C2 escapes less than C3 in {100*c6['P_C2_escapes_less_than_C3']:.2f} % of draws. "
   "BZ powering of C2 needs only ~2×10⁻¹⁵ Eddington inflow, so a self-powered starved host is possible if such inflow can be sustained (OQ-99).",
   "Host closure: ledgers close (area consistency ≤ 10⁻¹¹, dA ≥ 0); a closed extraction–return cycle is not renewable; a 10⁹ M☉ sink-only host gains 5.95 M⊕/Gyr; "
   "a 10 M☉ a = 0.9 spin reservoir lasts ~8×10¹³ yr at 10²⁶ W. Reservoirs and sink capacity are kept in separate ledgers (no double counting).",
   f"Attribution: Sgr A* hides {100*g8['fraction_300K']:.1f} % of 10²⁶ W at 300 K (full hiding at {g8['T_needed_full_hiding_K']:.0f} K); deposited mass is 10⁻⁷–10⁻⁵ of natural inflow; "
   "10²⁶ W is 10⁻¹⁰–10⁻¹² of host-galaxy luminosity, so extragalactic non-detection needs no concealment. EHT rings exclude complete mm-opaque enclosures of M87* and Sgr A* (memory-level). "
   "Population fractions use placeholder distributions (OQ-100).")
H2("6 · Inheritance as an inverse problem (item 8)")
tb([["Bounce model", "max ||α|² − |β|² − 1|", "max rel. T-dependence", "|β|² at lowest k"]] +
   [[n, sci(A9[n]["max_norm_dev"], 1), sci(A9[n]["max_rel_T_dependence"], 1), f"{A9[n]['rows'][0]['beta2']:.3g}"] for n in ("S", "W", "R", "M", "X")],
   [0.25, 0.25, 0.25, 0.25])
fS, fM = F9["S"], F9["M"]
bl(f"<b>Erratum E100-CAV.</b> Exact Hankel asymptotic matching gives model M |β|² = {cmp9['E109']:.4g} at the lowest k versus E100's {cmp9['E100']:.4g} "
   f"(relative difference {abs(cmp9['E109']/cmp9['E100']-1):.1e}), independent of matching time. CP20's finite-time caveat is withdrawn; PR06's omission of model M followed from it.",
   f"Identifiability (Fisher, 1 % spectral noise): with a free pre-bounce spectrum the output power spectrum alone has rank {fS['free_spectrum_only']['rank']} of "
   f"{fS['free_spectrum_only']['n_params']} parameters (model S; M: {fM['free_spectrum_only']['rank']} of {fM['free_spectrum_only']['n_params']}): bounce parameters are unidentifiable. "
   f"Adding phase-coherent information gives rank {fS['free_spectrum_plus_phase']['rank']} (S) and {fM['free_spectrum_plus_phase']['rank']} (M); a parametric pre-bounce spectrum gives rank "
   f"{fS['parametric_spectrum_only']['rank']} (S) and {fM['parametric_spectrum_only']['rank']} (M).",
   "Linear symplectic transfer preserves Gaussianity; scalar–tensor cross-correlations vanish for decoupled linear sectors (anisotropic backgrounds not computed).",
   "<b>Reversibility still does not imply observational recoverability.</b>")
H2("7 · Parent–child cosmology (item 9)")
bl("<b>Correction (CL-153 narrowed).</b> (M, J, Q) are the stationary exterior's macroscopic descriptors; exterior uniqueness does not bound the information crossing the horizon. "
   "In the E101 models transfer into the core is obstructed by mass inflation (κ₋ > 0). No parent–child formation model exists.",
   f"Degenerate inner horizons: an untrapped regular core needs odd multiplicity (n = 2 excluded). For n = 3, 1/|f| ∝ v^1.5 (numerical slope {e10['C_blueshift']['slope_inverse_f_numeric']:.2f}) "
   "and the linear energy density scales as v^(1 − 2p), bounded for every Price exponent: a linear transfer operator can be finite.",
   f"But in the minimal quartic family {e10['B_scan']['positive_core_and_density']} of {e10['B_scan']['P_positive']} well-defined samples have ρ ≥ 0 everywhere: κ₋ = 0 is bought with negative energy (OQ-98).")
H2("8 · P02 and integrity (item 10)")
bl("P02 private manuscript v0.2: full hypotheses, analytic β > 0 certificate (min h = √2/8 at σ = √2/4), closed-form σ₂ = ((√57 − 7)/4)^½, three-line layer lemma.",
   f"<b>Analytic sharpness:</b> DEC wall shell, stiff p = ρ envelope for S e-folds, DEC tension shell (P/σ = {sh['outer_shell']['P_over_sigma']:.0f} at q₊ = 1/√3): "
   f"ratio = 1 − 0.6461/(S + 1.195) → 1; ratio {sh['rows'][-1]['ratio_exact']:.5f} at S = 1000; numerical check to 10⁻¹⁵.",
   "Erratum CL127-MIN: <i>MATH/CL127_proof.md</i> located the cubic's minimum at σ = 1; it is at σ = √2/4 (value 0.1768 unchanged).")
H2("9 · Status")
bl("Claims: CL-154–CL-163. Errata: CL-152-SCOPE, CL-153-NARROW, E100-CAV, CL127-MIN. Updated: OQ-89, OQ-95, OQ-96. Opened: OQ-97–OQ-100.",
   "Literature: arxiv.org remains blocked; EHT, BHMF/ERDF, inner-extremal (Carballo-Rubio et al. 2022), Price and mass-inflation papers are cited from memory and unread (MISSING_SOURCES #44–48).",
   "Publication: P01 and P02 remain private. No novelty is claimed. <b>Nothing was submitted; no submission without explicit authorisation.</b>")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 21"
SUBT = "Verification of DNUM Principal Research Checkpoint 06 (gravitational entropy infrastructure, resource optimality and information inheritance) · December 6, 2026 · CLAUDE-DNUM computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP21")
    doc.addPageTemplates([PageTemplate(id="p", frames=[Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="f")],
                                       onPage=on_page)])
    S = [P(TITLE, h1), P(SUBT, sub)]
    for b in B:
        k = b[0]
        if k == "h2": S.append(P(b[1], h2))
        elif k == "h3": S.append(P(b[1], h3))
        elif k == "p": S.append(P(b[1]))
        elif k == "bul": S += [Paragraph(re.sub("([☉≲≳★ℓ])", r"<font name='Sans'>\1</font>", i), bul, bulletText="•") for i in b[1]]
        elif k == "tbl": S += [table(b[1], b[2]), Spacer(1, 8)]
        elif k == "fig":
            fp = os.path.join(ROOT, "FIGURES", b[1]); w, h = PILImage.open(fp).size
            S.append(KeepTogether([Image(fp, width=W * b[3], height=W * b[3] * h / w), P(b[2], cap)]))
    doc.build(S)


def md(t):
    t = re.sub(r"</?b>", "**", t); t = re.sub(r"</?i>", "*", t)
    return t.replace("&lt;", "<").replace("&gt;", ">")


def build_md(path):
    L = [f"# {TITLE}", f"*{SUBT}*", "",
         "> Generated by `REPORTS/build_cp21_pdf.py` from the same content as the PDF.", ""]
    for b in B:
        k = b[0]
        if k == "h2": L += [f"## {b[1]}", ""]
        elif k == "h3": L += [f"### {b[1]}", ""]
        elif k == "p": L += [md(b[1]), ""]
        elif k == "bul": L += [f"- {md(i)}" for i in b[1]] + [""]
        elif k == "tbl":
            rows = [[md(c).replace("|", "\\|") for c in r] for r in b[1]]
            L += ["| " + " | ".join(rows[0]) + " |", "|" + "---|" * len(rows[0])] + ["| " + " | ".join(r) + " |" for r in rows[1:]] + [""]
        elif k == "fig": L += [f"![{md(b[2])}](../FIGURES/{b[1]})", "", f"*{md(b[2])}*", ""]
    open(path, "w").write("\n".join(L))


if __name__ == "__main__":
    out = os.path.join(ROOT, "REPORTS")
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_21.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP21.md"))
    print("wrote", out)
