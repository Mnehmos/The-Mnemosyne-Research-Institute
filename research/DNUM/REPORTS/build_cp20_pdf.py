"""Build REPORTS/CLAUDE-DNUM_Checkpoint_20.pdf and CLAUDE-DNUM-CP20.md. Headline numbers are read from DATA/E93–E101 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 20 / DECEMBER 6, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Principal Research Checkpoint 05: physical realizability, industrial economics and geometric inheritance")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"

# ---------------------------------------------------------------- content
e3, e4, e5, e6, e7, e8, e9, e0, e1 = (D(f) for f in ["E93_israel_junction_certificate.json", "E94_kappa_shell_towers.json",
    "E95_stability_restricted_classes.json", "E96_strength_limited_structures.json", "E97_replacement_adjusted_lifecycle.json",
    "E98_host_mass_entropy_sinks.json", "E99_horizon_channels_computing.json", "E100_transfer_operators_identifiability.json",
    "E101_parent_child_geometry.json"])
W_ = W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W_ * f for f in fr]))
def fig(f, cpt): B.append(("fig", f, cpt, 0.95))
v4 = e4["verdict"]; lim = e5["B_thin_shell"]["causal_stable_DEC_limit"]; sr = {r["rho_c"]: r for r in e5["A2_sturm_count"]["rows"]}
cs = e7["correlated"]; ind = e7["independent"]; thr = e8["D_thresholds_Msun_full_hiding"]
cap = {r["r_over_rg"]: r for r in e8["B_capture_raytrace"]}
At = e0["A_transfer"]; dg = e0["B_degeneracy"]["rows"]; dph = e0["C_phase"]["median_abs_phase_difference_rad"]
Pp("<b>Input.</b> DNUM Principal Research Checkpoint 05 (PR05) and Verification Order 05, archived in "
   "<i>PRINCIPAL/DNUM-Principal-Research-Checkpoint-05.md</i>. <b>Executed:</b> E93 (Israel-junction surface layers), E94 (cavity constant with shells and "
   "shell towers), E95 (stability-restricted classes), E96 (strength-limited structures), E97 (replacement-adjusted lifecycle optimizer), "
   "E98 (continuous host mass, primary), E99 (horizon channels and computing), E100 (transfer operators and identifiability) and E101 "
   "(parent–child geometry). 10 new tests (156/156 pass). Full audit: <i>CLAUDE/COUNTEREXAMPLES/C20_principal_PR05_audit.md</i>. "
   "Private manuscript draft: <i>PREPRINTS/P02/P02_draft_v0.1_PRIVATE.md</i> (not submitted).")
Pp("<b>Headline.</b> Surface layers in the CL-127 theorem now follow exactly from the Israel junction conditions. "
   f"<b>The cavity constant drops to κ_DEC ≤ {v4['best_shell_or_tower']:.3f}</b>: a single DEC shell at 2m/R = 24/25 beats every smooth configuration. "
   f"Restricted to causal, dynamically stable shells, the best is {lim['kappa']:.3f}. <b>Erratum E88-LBL:</b> E88/C19 labelled central pressure as central density; "
   "the turning point is at ρ_c/ρ_s = 3.02 and the former 'inconclusive' point has one unstable mode. "
   f"<b>Host mass (primary):</b> an exact enclosure bound P ≤ 108πσT∞⁴(GM/c²)² replaces PR05.4's extrapolation; full hiding of 1.1×10²⁶ W at 300 K needs "
   f"M ≥ {sci(thr['T=300'], 1)} M☉, with the host starved. <b>Erratum E91-SCOPE:</b> E91's floor does not cover horizon-terminated channels.")
fig("CLAUDE-DNUM-CP20_overview.png",
    "Figure 1. (a) Cavity constant κ: single DEC shells (blue) reach 0.497 at D = 5; causal-stable shells (green) stop at D = 2.53; shell towers (orange) and "
    "smooth configurations (purple) do worse. (b) E98: fraction of 1.1×10²⁶ W a black hole can hide (enclosure bound) by mass and radiator temperature, and the "
    "temperature full hiding requires; triangles are PR05.4's values. (c) E97 per-draw lifecycle totals versus PR05.3's sums of medians. (d) E100: |β_k|² for five bounces.")
H2("1 · Theorem: proof audit and surface layers (item 1)")
tb([["Proof ingredient", "Classification"]] + [[r["item"], r["kind"]] for r in e3["C_classification"]],
   [0.5, 0.5])
Pp("Israel conditions: 8πRσ = 2(q₋ − q₊), 8πR𝒫 = [(2 − x + z)/(2q)], q = √(1 − x). The certificate jump is <b>exactly</b> "
   "J = Δx + (√2/2)(ŝ − P̂) (sympy: residual 0, F′ ≡ 1), so the surface DEC 𝒫 ≤ σ gives J ≥ Δx > 0 for every layer. "
   f"Random check: {e3['B_numerical']['samples']:,} layers, {e3['B_numerical']['violations']} violations. Light-shell limit 𝒫/σ = x/(4(1 − x)) reproduces Newtonian hoop balance. "
   "This replaces CP19's smoothing argument. No novelty claim (P02 private).")
H2("2 · Cavity constant and stability-restricted resource theory (items 1–2)")
tb([["Class", "κ = M_p/(R_c ln D)", "Source"],
    ["Proved lower bound", f"{v4['proved_lower']:.4f}", "CL-127"],
    ["Single DEC shell, D = 5 (2m/R = 24/25, 𝒫 = σ)", f"{e3['B_single_shell']['kappa_at_Dmax']:.4f}", "E93 B, E94 A (exact)"],
    ["Shell towers, n ≤ 5", "no improvement (≥ 0.516 at ln D = 2)", "E94 B (numerical)"],
    ["Smooth DEC (CP19)", f"{v4['previous_best_smooth']:.3f}", "E87"],
    ["Causal-stable single shells", f"{lim['kappa']:.3f} (2m/R ≤ {lim['x']:.3f}, D ≤ {lim['D']:.2f})", "E95 B"],
    ["Weak-field smooth", f"{v4['weak_field_smooth']:.3f}", "E87"]], [0.45, 0.3, 0.25])
bl(f"Stiff family p = ρ − ρ_s (Sturm count with the surface regular-singular-point test): unstable modes 0 at ρ_c/ρ_s ≤ 3.00, 1 at 3.05–≈137 (including 3.70, "
   f"formerly 'inconclusive 2.70'), 2 at 10³ and {sr[1000001.0]['unstable_modes']} at 10⁶. Hence the near-sharp branch is unstable and the stable-branch ratio ≤ 0.636.",
   "Einstein clusters (collisionless, p_r = 0, constant C): circular orbits stable iff C < 2/3 (exact, test-particle; collective modes not computed).",
   "Not advanced: non-radial modes, elastic matter beyond the strength parameter, formation. New: OQ-94 (multi-shell / hybrid κ_DEC).")
H2("3 · Strength-limited structures (item 3)")
bl("PR05.2 confirmed: C ≤ 4ε/(1 + 4ε) and R_out/R_c ≥ D_env^{1/(2ε)} within the constant-compactness tangential-support family. A wall surface layer "
   f"is needed (stress ratio (√(1+4ε) − 1)/4 ≤ ε/2; D_total = D_env√(1+4ε); ε = 0.01: ratio {e6['A_PR05_envelope']['widget']['wall_shell_ratio']:.4f}).",
   "General inequality (any static DEC configuration with |p| ≤ ερ): R_out/R_c ≥ e⁻¹ D^{2(1 − x_max)/((1+ε)x_max)}; x_max is numerical for ε ≥ 10⁻³.",
   "Natural objects: central ln D is 10⁻⁹ (Earth), 1.4×10⁻⁵ (Sun), 3×10⁻⁴ (white dwarf), 0.6 (neutron star). Ordinary materials (ε ≲ 10⁻⁹) cannot reach D = 2 at any practical size.",
   "Envelope transit (OQ-88) proved within the family: t ≥ (2/C) D ln D R_c/c for C ≤ 2/3; closed form for 2/3 < C ≤ 4/5. General case open.")
H2("4 · Replacement-adjusted lifecycle (item 4)")
arch = list(cs["summary_Mearth"])
tb([["Architecture", "Total M⊕ (p50, correlated)", "5–95 %", "P(lowest) corr / indep", "P(durability beats conversion)"]] +
   [[k.replace("_", " "), f"{cs['summary_Mearth'][k]['total']['p50']:.0f}",
     f"{cs['summary_Mearth'][k]['total']['p5']:.0f}–{cs['summary_Mearth'][k]['total']['p95']:.0f}",
     f"{cs['P_lowest_total'][k]:.2f} / {ind['P_lowest_total'][k]:.2f}",
     (f"{cs['summary_Mearth'][k]['P_durability_beats_conversion']:.2f}" if 'P_durability_beats_conversion' in cs['summary_Mearth'][k] else "—")] for k in arch],
   [0.24, 0.2, 0.18, 0.18, 0.2])
bl("Per-draw totals with a Gaussian copula (ρ = 0.6) over technology parameters, Weibull renewal, repairability and recycling energy. Ranking of PR05.3 confirmed; "
   "sums of medians are biased (fusion 10 348 vs median total 14 131 M⊕). PR05.3's central-spin sum includes natural consumption while the hybrid's does not.",
   "Durability beats conversion efficiency for every architecture except fusion.")
H2("5 · Host mass from 1 to 10¹¹ M☉ (item 5, primary)")
bl("PR05.4's T ∝ M^{−1/2} scaling is correct, but its temperatures are 1.63× the exact bound. For a black hole enclosed by radiators at T∞, geometric optics gives "
   "<b>P_sink ≤ 108πσT∞⁴(GM/c²)²</b> (equality with full enclosure).",
   f"Full hiding of 1.1×10²⁶ W: M ≥ {sci(thr['T=300'], 1)} M☉ at 300 K, {sci(thr['T=1000'], 1)} at 1000 K, {sci(thr['T=2000'], 1)} at 2000 K. "
   "Stellar and intermediate masses hide a negligible fraction.",
   f"Ray-traced capture of isotropic emission: {cap[3]['static']:.2f} at 3 r_g, {cap[6]['static']:.3f} at 6 r_g (static), {cap[6]['orbiting']:.2f} (orbiting).",
   "Competitive only for supermassive hosts, and only if the host is starved (Eddington ratio ≲ 3×10⁻¹¹–3×10⁻⁹); the signature becomes a 'dark nucleus' "
   "below its Bondi expectation (OQ-95). Observability: WISE-class detection distances computed per mass class; not validated against surveys.")
H2("6 · Computing and horizon channels (items 6–7)")
bl("<b>Erratum E91-SCOPE.</b> E91's floor T_hw ≥ D·T_sky holds for channels that terminate on matter or equilibrium radiation. A channel terminating on a horizon "
   "has floor T_H: a reservoir effect available at N ≈ 1, not time dilation.",
   "Leakage floor for a partial enclosure: T_min = T_CMB(e_eff R²/(27 r_g²))^{1/4}. Static DEC support near a horizon gives D ≤ √5; hovering costs ≈ mc⁵/(4GM).",
   "Cryogenic storage against a horizon sink suppresses Arrhenius degradation strongly; this is again a reservoir, not a dilation, advantage. Prior art likely (unread).")
H2("7 · Transfer operators and identifiability (item 8)")
tb([["Bounce model", "max |det T − 1|", "max ||α|² − |β|² − 1|", "|β|² at lowest k"]] +
   [[n, sci(v["max_det_dev"], 1), sci(v["max_norm_dev"], 1), f"{v['rows'][0]['beta2']:.3g}"] for n, v in At.items()],
   [0.25, 0.25, 0.25, 0.25])
bl("Models: S stiff LQC-like (E92), W wide stiff, R radiation-like, M matter-like, X asymmetric. Transfer is symplectic in every model.",
   "Degeneracy: for random-phase states the output spectrum fixes only (n_in + ½)(1 + 2|β|²); a different pre-bounce spectrum through a different bounce reproduces it "
   f"to {sci(max(v['max_spectrum_mismatch'] for v in dg.values()), 1)}, except where positivity n_in ≥ 0 excludes the alternative "
   f"(degenerate fraction of k: " + ", ".join(f"{k} {v['fraction_k_degenerate']:.2f}" for k, v in dg.items()) + ").",
   "Phase arg(αβ) differs between bounces (median |Δ| from S: " + ", ".join(f"{k} {v:.2f}" for k, v in dph.items()) +
   " rad), so phase-coherent observables can partly discriminate. Vector modes decay as a⁻²; Bianchi-I shear σ²/ρ is inherited unchanged through a classical stiff phase.",
   "<b>Reversibility does not imply observational recoverability.</b> Scalar transfer equals tensor only in model S.")
H2("8 · Parent–child geometry (item 9)")
bl("For f = 1 − 2m(r)/r: <b>NEC ⇔ d(m′/r²)/dr ≤ 0</b> (sympy). Frolov–Markov–Mukhanov matching needs r₀³ = 2Mℓ² and satisfies the NEC; Hayward-type interiors satisfy it smoothly.",
   "These interiors avoid the singularity by an inner (Cauchy) horizon with κ₋ ≈ 1/ℓ (e-folding ≈ ℓ/c): mass inflation makes the linear transfer operator into the "
   "child undefined unless κ₋ = 0 (OQ-96).",
   "Inheritance is limited to (M, J, Q); the core scale ℓ is a model input. No parent–child cosmology is established.")
H2("9 · Status")
bl("Claims: CL-145–CL-153. Errata: E88-LBL, E91-SCOPE. Superseded: CL-137 (κ ≤ 0.570). Updated: OQ-88, OQ-89, OQ-91, OQ-92. Opened: OQ-94–OQ-96.",
   "Literature: arxiv.org remains blocked; FMM, Hayward, Borde, Brady–Louko–Poisson and Friedman–Ipser–Sorkin are cited from memory and unread (MISSING_SOURCES #40–43).",
   "Publication: P01 and P02 remain private. <b>Nothing was submitted; no submission without explicit authorisation.</b>")
bl("Claims: CL-134–CL-144; erratum E85-LAT; failed method CL-138. Closed: OQ-90. Updated: OQ-89 (bounds), OQ-91 (stiff family). Opened: OQ-92 (stable-branch constant), OQ-93 (survey validation).",
   "Publication: standalone proof and private outline (<i>PREPRINTS/P02/P02_outline_PRIVATE.md</i>). Blocked on full-text prior art. <b>No submission without explicit authorisation.</b>")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 20"
SUBT = "Verification of DNUM Principal Research Checkpoint 05 (physical realizability, industrial economics and geometric inheritance) · December 6, 2026 · CLAUDE-DNUM computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP20")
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
            S.append(KeepTogether([Image(fp, width=W, height=W * h / w), P(b[2], cap)]))
    doc.build(S)


def md(t):
    t = re.sub(r"</?b>", "**", t); t = re.sub(r"</?i>", "*", t)
    return t.replace("&lt;", "<").replace("&gt;", ">")


def build_md(path):
    L = [f"# {TITLE}", f"*{SUBT}*", "",
         "> Generated by `REPORTS/build_cp20_pdf.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_20.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP20.md"))
    print("wrote", out)
