"""Build REPORTS/CLAUDE-DNUM_Checkpoint_18.pdf and CLAUDE-DNUM-CP18.md. Headline numbers are read from DATA/E83–E85 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 18 / DECEMBER 6, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Principal Research Checkpoint 03: proper-resource limits and gravitational architecture")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"

# ---------------------------------------------------------------- content
e3 = D("E83_CL127_proof_attempt.json"); e4 = D("E84_matched_throughput_audit.json"); e5 = D("E85_industrial_network_optimizer.json")
W_ = W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W_ * f for f in fr]))
def fig(f, cpt): B.append(("fig", f, cpt, 0.95))
h = e3["H_checks"]; G_ = e3["G_HJB"]; F_ = e3["F_tension_layer_exit"]; pr = e3["D2_symbolic_proof"]
ap = {r["D"]: r for r in e4["aperture_comparison"]["rows"]}
sm = e5["summary"]; dp = e5["deep_computing"]["pareto_trades"]
Pp("<b>Input.</b> DNUM Principal Research Checkpoint 03 (PR03) and Verification Order 03, archived in "
   "<i>PRINCIPAL/DNUM-Principal-Research-Checkpoint-03.md</i>. <b>Executed:</b> E83 (proof attempt for CL-127), E84 (matched-throughput "
   "computing with full energy and entropy accounting) and E85 (integrated multi-node industrial optimizer). 7 new tests (133/133 pass), one of "
   "which rederives the proof certificate independently. Full audit: <i>CLAUDE/COUNTEREXAMPLES/C18_principal_PR03_audit.md</i>.")
Pp("<b>Headline.</b> CL-127 is now a theorem. For static, spherically symmetric, horizonless, asymptotically flat, piecewise-C¹ matter obeying the "
   "dominant energy condition around a flat cavity or a regular centre, <b>ln D ≤ 2√2 (G/c²)∫dM_p/r</b>, hence <b>M_p ≥ c²R_c ln D/(2√2 G)</b>. "
   "No compactness limit is needed. The PR03 widget (R_c = 1 m, D = 10¹⁰) is therefore no longer conditional: M_p ≥ 1.096×10²⁸ kg "
   "(5.776 M_J, 0.005513 M☉), with a central round trip of 0.01853 h.")
fig("CLAUDE-DNUM-CP18_overview.png",
    "Figure 1. (a) The proof certificate. Shaded: the values of −b′(x) for which dΦ/ds ≥ L holds on every DEC state (k = √2/4). "
    "The certificate's b′ (black) lies inside the band everywhere, which pinches to −¼ at x = ½, the stiff equality state. "
    "(b) E85: the best design of each source and placement in fuel and infrastructure mass, with the fuel–infrastructure Pareto front. "
    "Deep-redshift computing needs ≥ 7.8×10³⁹ kg of aperture mass (dotted line).")
H2("1 · Proof of CL-127 (Order item 1)")
tb([["Step", "Result"],
    ["Structure equations x′ = u − x, z′ = 2v − (u+z)(x+z)/[2(1−x)]",
     f"Confirmed symbolically (residuals {e3['A_structure']['xprime_residual']}, {e3['A_structure']['zprime_residual']})."],
    ["PR03's pointwise obstruction", "Confirmed: (1+w)/√(1−x) is unbounded under the radial DEC. The proof uses p_t and the boundary conditions."],
    ["Constrained-integral form", "CL-127 ⇔ ∫L ds ≤ 0, with L = (u+z)/(1−x) − 2√2u/√(1−x) and s = ln(r/R_c)."],
    ["Auxiliary function (calibration)",
     "Φ(x,z) = −(√2/4) z/√(1−x) + b(x), with b′ = 1 + 1/(1−x) − (3√2/2)/√(1−x) − (√2/8)x/(1−x)^(3/2). Then dΦ/ds ≥ L on every DEC state."],
    ["Why dΦ/ds ≥ L",
     "dΦ/ds − L is linear in v (worst case v = u) and in u ≥ |z|. Its u-slope is 1. At u = |z| it is a quadratic in t = |z| with discriminants "
     "s²(1−s²)(√2s−1)²/(2s⁶) for z > 0 and s²(1−7s²−2s⁴)/(2s⁶) for z < 0 where the linear coefficient is negative (s = √(1−x)). "
     f"In vacuum it needs b′ ≤ 0; the maximum is {h['max_bprime']:.4f}."],
    ["Boundary terms", "Φ = 0 at the cavity wall or regular centre and at infinity (x = z = 0). So ∫L ds ≤ 0."],
    ["Uniqueness and sharpness", "Affine-in-z calibrations exist only for k = √2/4. Equality holds only at x = ½, z = u = v = ½ (stiff), "
     "so 2√2 is asymptotically sharp."],
    ["Thin shells", f"Vacuum-bounded DEC shells satisfy the jump condition (max {h['vacuum_thin_shells_max_J_minus_db']:.1e}, numerical). "
     "Shells embedded in matter are covered only as limits of continuous layers (OQ-90)."],
    ["Targeted searches", f"Tension layers with the fastest exit give ratios {F_[0]['ratio']:.2f}–{F_[-1]['ratio']:.2f}. "
     f"Fast dense layers gain locally only for x > 7/8, and the exit pays it back. {h['random_samples']:.0e} random states: {h['violations']} violations "
     "(a consistency check, not part of the proof)."]],
   [0.27, 0.73])
bl(f"<b>Failed method.</b> An HJB value-function computation gave V(0,0) > 0. The value grew with the state cutoff "
   f"(0 → {G_['V00_vs_Ymax']['12.0']:.2f} as the cutoff went from 3 to 12) and with grid refinement. Its own extracted policy realises a non-positive value from every reachable start; "
   "the one positive value starts from an unreachable state. It is an interpolation and cutoff artifact, and the calibration supersedes it.",
   "<b>Sharpness (item 2).</b> The weighted-radius inequality is asymptotically sharp. The cavity-radius consequence replaces 1/r by 1/R_c and is not shown sharp: "
   "the smallest observed M_p/(R_c ln D) is 1.13 against the proved 0.354 (OQ-89). Stability and formation constraints were not used and can only strengthen the bound (OQ-91).",
   "<b>Novelty.</b> Visser 2003 (central redshift), Ivanov 2002, Andréasson 2006 and Buchdahl were found at snippet level; none states this bound. "
   "Novelty is not established until the full texts are read (blocked).")
H2("2 · Matched-throughput computing (item 4, E84)")
Pp("The PR03.3 scaling is correct: F_∞ = nF/D, P_∞ = nP/D², and at matched throughput n ∝ D, so P_∞ ∝ 1/D. The D = 10³ widget is reproduced. "
   "<b>The advantage does not survive full accounting.</b>")
bl("Energy delivered from infinity is blueshifted by the same factor, so the input power at infinity equals the escaping power.",
   "The entropy per operation is Tolman-invariant: energy and temperature redshift together. Thermodynamically, the deep facility is a computer running at T_loc/D.",
   f"Ambient radiation is blueshifted to D·T_amb locally, so passive cooling needs D ≤ T_loc/T_amb ({e4['material_limit']['D_max_for_T_loc']['300K']:.0f} for 300 K hardware in the CMB). "
   "The minimum cost per bit at infinity is k T_amb ln 2, the same as for any computer.",
   f"The escaping luminosity must cross the exterior capture cross-section 27π(GM/c²)². For 10²⁶ W this needs an ADM mass of "
   f"{ap[3]['M_ADM_min_Msun']:.1e} M☉ at D = 3 and {ap[100]['M_ADM_min_Msun']:.1e} M☉ at D = 100: {ap[100]['mass_ratio_deep_over_sheet']:.1e}–{ap[3]['mass_ratio_deep_over_sheet']:.1e} times "
   "a 1 kg/m² cold sheet radiator outside. The lower escaping power is colder output, not less entropy, and detectability shifts to the gravitational signature of that mass.")
H2("3 · Integrated industrial optimizer (item 5, E85)")
Pp(f"{e5['n_designs']} integrated designs were evaluated: source × placement × conversion × radiator temperatures × node count × depth. "
   f"{e5['n_feasible']} are feasible at matched useful output (10²⁶ W), computation (10²⁵ W-equivalent at 300 K), 1 Gyr life and redundancy 1.5. "
   f"{e5['n_pareto']} lie on the seven-objective ε-Pareto set (fuel, infrastructure, replacement, transport, entropy, observability, latency).")
tb([["Architecture (best fuel)", "Fuel kg/yr", "Infrastructure kg", "Observable W", "Latency s"]] +
   [[k, f"{v['best']['fuel_kg_yr']:.2e}", f"{v['best']['infra_kg']:.2e}", f"{v['best']['observable_W']:.2e}", f"{v['best']['latency_s']:.2e}"]
    for k, v in sorted(sm.items(), key=lambda kv: kv[1]["best"]["fuel_kg_yr"])],
   [0.28, 0.18, 0.18, 0.18, 0.18])
bl("Fuel follows the primary efficiency: spin < accretion < stellar < fusion. Central black-hole infrastructure minimises latency and transport; "
   "distributed black-hole networks minimise infrastructure; stellar swarms need no shielding but span parsecs.",
   "Observable power is 1.3–2.8×10²⁶ W for every architecture. At matched useful output the waste heat is fixed; only its spectrum changes.",
   f"Deep-redshift computing reaches the front only through the replacement objective. Its fuel saving is ≤ {dp['max_fuel_saving']:.0e}, at an aperture mass "
   f"≥ {dp['min_aperture_mass_kg']:.1e} kg (×{dp['min_infra_ratio']:.1e} infrastructure). No architecture gains from it.",
   "Caveat: this is a parameterised model. Efficiencies, areal densities and lifetimes are recorded in the JSON. Hybrids are a mixed source and placement grid, not a dynamic scheduler.")
H2("4 · Status and items not advanced")
bl("Access costs (item 3): in the flat cavity, node-to-node latency measured from outside is D times the local light time. "
   "No universal envelope-transit bound ∝ D R_c/c was proved. A single DEC shell gives D ≤ 5 with negligible transit, so any such bound must be asymptotic (OQ-88).",
   "Not advanced: real-survey concealment validation (item 6) and cosmological perturbation transfer (item 7). Both are carried forward.",
   "Closed: OQ-83 (strong form) and OQ-87. Opened: OQ-89 (optimal cavity-radius constant), OQ-90 (embedded shells), OQ-91 (stability and formation). "
   "Claims: CL-127-PROVED, CL-130–CL-133.",
   "Publication: the CL-127 theorem is a candidate for a short note. <b>No submission without explicit authorisation.</b>")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 18"
SUBT = "Verification of DNUM Principal Research Checkpoint 03 (proper-resource limits and gravitational architecture) · December 6, 2026 · CLAUDE-DNUM computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP18")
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
         "> Generated by `REPORTS/build_cp18_pdf.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_18.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP18.md"))
    print("wrote", out)
