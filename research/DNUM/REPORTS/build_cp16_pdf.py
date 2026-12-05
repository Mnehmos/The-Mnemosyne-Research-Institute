"""Build REPORTS/CLAUDE-DNUM_Checkpoint_16.pdf and CLAUDE-DNUM-CP16.md. Headline numbers are read from DATA/E81 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 16 / DECEMBER 5, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Principal Research Checkpoint 01: resource accounting and causal accessibility")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"

# ---------------------------------------------------------------- content
e81 = D("E81_principal_PR01_verification.json")
W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W * f for f in fr]))
def fig(f, c): B.append(("fig", f, c, 0.95))
A = e81["A_constant_C"]; EX = e81["B_example"]; D10 = e81["B_D10_case"]; CE = e81["C_E74_proper_mass"]; RD = e81["D_random_tension_profiles"]; IN = e81["E_industry"]
Pp("<b>Input.</b> DNUM Principal Research Checkpoint 01 (PR01), the first checkpoint of the new principal lineage, archived in "
   "<i>PRINCIPAL/DNUM-Principal-Research-Checkpoint-01.md</i>. PR01 is analytical; its author ran no numerical simulations. "
   "<b>Executed:</b> E81 (numerical verification of every PR01 equation and number, plus the non-constant-compactness challenge "
   "PR01 requested), 6 new tests (119/119 pass), and the C16 audit. One prior-art reclassification: CL-114 → Lemos & Zaslavskii 2020. "
   "Full audit: <i>CLAUDE/COUNTEREXAMPLES/C16_principal_PR01_audit.md</i>.")
fig("CLAUDE-DNUM-CP16_overview.png",
    "Figure 1. (a) Proper-to-ADM mass ratio of the E74 radial-tension configurations against PR01's restricted bound evaluated "
    "with their matter extent. (b) The candidate extent-free inequality ln D ≤ I₁ on random DEC profiles with tension and on E74.")
H2("1 · Verification of PR01")
tb([["PR01 statement", "Verdict", "Result"],
    ["M_proper = ∫dm/√(1−C); constant C gives M_env/√(1−C); 316.2× at C = 0.99999", "Confirmed", "TOV quadrature agrees to 10⁻⁹."],
    ["p_t/ρ = C(1+w)²/[4(1−C)]; k ≤ √(C/(1−C)) under the DEC", "Confirmed", "Matches E74's independent derivation (CL-114)."],
    ["M_p/M_env ≥ √(1+(ln D_env/ln q)²)", "Confirmed (restricted class)", f"Equality at DEC saturation (C = 16/17, k = 4: {A['C=0.941176|w=-0.500000']['Mp_over_Menv']:.4f} on both sides)."],
    ["Signal time formula", "Confirmed", f"Quadrature {EX['t_numeric_s']:.4e} s = formula {EX['t_formula_s']:.4e} s."],
    ["Widget 'clock ratio 10×' (0.000189 s, 4.12×, C = 0.941176, 4.58×10⁻⁹ s)", "Discrepancy (label)",
     f"The numbers correspond to k = 4: envelope clock ratio {EX['envelope_clock_ratio']:.0e} ({EX['total_clock_ratio_vs_infinity']:.2e} vs infinity). "
     f"A true D_env = 10 at q = 10 has C = ½, multiplier 1.414 and t = {D10['t_signal_s']:.2e} s."],
    ["Fuel per year (2×10²⁶ W primary) and radiator", "Confirmed except one row",
     f"ISCO accretion (η = 0.321) gives {IN['fuel_kg_per_yr']['ISCO accretion a=0.998 (0.321)']:.2e} kg/yr, not 2.31e17 (which implies η = 0.304). Radiator {IN['radiator_m2']:.3e} m², {IN['radius_AU']:.2f} AU."],
    ["Prior art: Lemos & Zaslavskii 2020", "Confirmed (snippet)", "Pits with zero ADM mass and maximal mass defects, from string-fluid (p_r = −ρ) stars in the quasiblack-hole limit: the prior art for CL-114."]],
   [0.33, 0.17, 0.5])
H2("2 · The non-constant-compactness challenge")
bl("<b>Cost reappears as proper mass.</b> The E74 configurations that evade any ADM-mass bound (CL-114) have M_p/M_ADM = "
   + ", ".join(f"{v['Mp_over_M']:.1f} (ln D = {v['lnD']:.0f})" for v in CE.values()) + ". This is linear in ln D, as PR01 anticipates.",
   f"<b>Not verbatim.</b> Evaluated with their matter extent (ln q ≈ {CE['w=-0.99']['ln_extent']:.2f}), the same configurations sit at "
   f"×{CE['w=-0.99']['ratio_to_PR01_bound']:.2f} (ln D = 194) and ×{CE['w=-0.995']['ratio_to_PR01_bound']:.2f} (ln D = 401) of the restricted bound. The surface/vacuum "
   "redshift −½ln(1−x) and the ADM mass of the entry and tail layers fall outside its scope (CL-123).",
   f"<b>Extent-free candidate.</b> ln D ≤ I₁ ≡ ∫√(x/(1−x)) d ln m − ½ln(1−x_max). The bulk integrand is PR01's local k_max, so "
   f"DEC-saturated envelopes saturate it. {RD['n']} random DEC profiles with tension plus all E74 configurations: {RD['I1_violations']} "
   "violations. Since √(x/(1−x)) ≤ 1/√(1−x), it implies <b>ln D ≤ ∫dM_proper/m − ½ln(1−x_max)</b>: redshift is bounded by proper "
   "resources weighted by 1/m(r). Not proved (OQ-83).")
H2("3 · Assessment")
bl("PR01's central claim, that extreme redshift costs proper resources even when the ADM mass is bounded, survives the challenge in "
   "scaling. It reconciles CP15's negative result (no ADM bound under the DEC) with a positive programme: bound proper mass and "
   "access cost, not ADM mass.",
   "Novelty: the internal/external mass distinction and string-fluid pits are prior art (Lemos & Zaslavskii; quasiblack holes). "
   "What may be new is a quantitative, extent-free proper-resource bound (OQ-83) and the access-cost functional (OQ-84). Both are "
   "unproved and the literature is unread.",
   "Industrial and concealment framing (fuel ≠ heat; P_primary → P_attributed ledger; resource vector <b>R</b>) adopted. Formation and "
   "assembly cost of deep envelopes is open (OQ-85).",
   "<b>Blocked:</b> paper texts (HTTP 000); Addendum D still not received. <b>No submission without explicit authorisation.</b>")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 16"
SUBT = "Verification of DNUM Principal Research Checkpoint 01 (gravitational resource accounting and causal accessibility) · December 5, 2026 · CLAUDE-DNUM computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP16")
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
         "> Generated by `REPORTS/build_cp16_pdf.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_16.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP16.md"))
    print("wrote", out)
