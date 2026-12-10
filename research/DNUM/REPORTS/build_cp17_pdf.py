"""Build REPORTS/CLAUDE-DNUM_Checkpoint_17.pdf and CLAUDE-DNUM-CP17.md. Headline numbers are read from DATA/E82 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 17 / DECEMBER 6, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Principal Research Checkpoint 02: generalized resource bounds and causal access costs")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"

# ---------------------------------------------------------------- content
e = D("E82_principal_PR02_verification.json")
W_ = W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W_ * f for f in fr]))
def fig(f, cpt): B.append(("fig", f, cpt, 0.95))
F = e["families"]; e74 = {k: v for k, v in F.items() if k.startswith("E74")}
w99, w995, w9 = F["E74 w=-0.99"], F["E74 w=-0.995"], F["E74 w=-0.9"]
adv = e["C_CL127_adversarial"]; sh = e["B_thin_shells"]; n_all = e["C_PR02_Mp_bound"]["n"]
Pp("<b>Input.</b> DNUM Principal Research Checkpoint 02 (PR02) and Verification Order 02, archived in "
   "<i>PRINCIPAL/DNUM-Principal-Research-Checkpoint-02.md</i>. PR02 is analytical. <b>Executed:</b> E82 checks every PR02 equation "
   f"symbolically and on {n_all} static DEC configurations: E74 radial tension, collisionless, positive pressure, stiff, layered with vacuum "
   "gaps, and 300 random profiles. It also covers thin shells, 12 adversarial optimisations, cavity access and both §7 corrections. "
   "7 new tests (126/126 pass). Full audit: <i>CLAUDE/COUNTEREXAMPLES/C17_principal_PR02_audit.md</i>.")
fig("CLAUDE-DNUM-CP17_overview.png",
    "Figure 1. (a) The candidate C_max-free bound CL-127, ln D ≤ 2√2∫dM_p/r, on every tested family. The stiff x = ½ plateau approaches 1; "
    f"the adversarial search reaches {adv['max_ratio']:.3f}. (b) The radial-tension (E74) family: the ADM mass stays bounded, M_p grows linearly "
    "and W grows quadratically in ln D, all above PR02's proved bound on W.")
H2("1 · Verification of PR02")
tb([["PR02 statement", "Verdict", "Result"],
    ["d ln[N/√(1−x)]/dr = 4πr(ρ+p_r)/(1−x); ln D = ∫4πr(ρ+p_r)/(1−x)dr", "Confirmed (exact)",
     f"sympy residual {e['A_symbolic']['identity_residual']}; numerical ≤ {e['A_identity_random']['max']:.0e}. The same identity E74 used; vacuum intervals contribute 0."],
    ["Thin shells", "Confirmed with jump term",
     f"Δln D = ½ln[(1−x_in)/(1−x_out)] (N continuous). One DEC shell: 2M/R ≤ {sh['single_shell_DEC_Xmax']:.4f} = 24/25, D ≤ 5 (prior art). "
     "Separated DEC shells give D = 5ⁿ, paid by geometrically growing ADM mass."],
    ["ln D = ∫(1+w)/(r√(1−x)) dM_p", "Confirmed (exact)", "Algebra from the identity."],
    ["M_p ≥ (c²R_c/2G)√(1−C_max) ln D; widget 4.903×10²⁶ kg", "Confirmed; not sharp",
     f"0 violations, minimum margin ×{e['C_PR02_Mp_bound']['min']:.2f}. It vanishes as C_max → 1 (E74 margin ×{w995['Mp_over_PR02_bound']:.0f})."],
    ["W = ∫dm/(1−x) ≥ (c²R_c/2G) ln D", "Confirmed; weak",
     f"Minimum margin ×{e['D_W_bound']['min']:.2f}. Sharper: ln D ≤ 2∫dm/(r(1−x)), asymptotically sharp ({e['D_2Wt_over_lnD']['min']:.3f}). W ≥ M_p ≥ M."],
    ["Round trip ≥ 2DR_c/c (table 6.67 μs … 211 Myr)", "Confirmed", "Null-ray quadrature; the table matches to within rounding (≤ 0.2 %)."],
    ["Fuel 0.304 (escaping) vs 0.321 (binding)", "Accepted; relabelled", "2.31×10¹⁷ and 2.19×10¹⁷ kg/yr both kept with labels (Thorne ≈ 0.30)."],
    ["CP16 PDF vs message (×10)", "PDF correct",
     f"Independent quadrature: {e['F_signal_time']['t_s']:.3e} s. The CP16 chat message's 1.54×10⁻⁸ s was wrong (erratum CP16-MSG-ERR)."]],
   [0.31, 0.17, 0.52])
H2("2 · What the bounds do and do not establish")
bl(f"<b>W grows faster than PR02 states.</b> In E74, W/R_c = {w9['W']:.0f}, {w99['W']:.2e} and {w995['W']:.2e} at ln D = 21, 194 and 401, about 2.1(ln D)². "
   f"Over the same range M_p/R_c = {w9['Mp']:.0f}, {w99['Mp']:.0f}, {w995['Mp']:.0f} (linear) and M/R_c ≈ {w995['M']:.2f} (bounded). "
   "But W ≥ M_p everywhere, so a lower bound on W is weaker than the same bound on M_p would be: W can grow from the 1/√(1−x) weight alone. "
   "W equals ∫ρ√g_rr dV_proper. I found no established name for it (snippet-level search). It is not a conserved charge or a construction mass.",
   "<b>Proper-mass bound with C_max removed (CL-127, conjecture).</b> ln D ≤ 2√2∫dM_p/r, so M_p ≥ R_c ln D/(2√2). "
   "It comes from the steady-state DEC estimate d ln D/ds ≤ min(2/√(1−x), 2/√x)·d(∫dM_p/r)/ds, which peaks at x = ½. "
   f"No violations were found in {n_all} configurations, nested DEC shells (≤ 0.74) or 12 adversarial optimisations (best {adv['max_ratio']:.3f}). "
   "The stiff x = ½ plateau approaches equality. It is not proved: the ½P′ term in the tangential equation blocks a pointwise proof. "
   "If true, it settles OQ-83 in its strong form: at fixed R_c, proper mass must grow at least linearly with ln D, whatever the ADM mass.")
H2("3 · Causal access beyond the centre")
bl(f"<b>Envelope transit.</b> Crossing the matter adds {w9['Tenv_over_D']:.1f}–{w995['Tenv_over_D']:.1f} D R_c/c in E74 and 15–70 D R_c/c in the stiff and "
   "positive-pressure families. Nodes at the cavity wall do not avoid the penalty in any tested family. No general lower bound is known yet (OQ-88).",
   "<b>Regimes.</b> Latency: ≥ 2D·depth/c plus the envelope. Throughput: local rate B_loc becomes B_loc/D per external second in either direction, "
   "and received power falls as D⁻²; pipelining hides latency but not the 1/D factor. Local proper time slows by a factor D, which is the "
   "preservation benefit. Autonomous operation is unaffected. A centred node that must answer within τ needs D ≤ cτ/(2R_c). "
   "This supports PR02 §6: put preservation, not interactive industry, in slow-clock zones.")
H2("4 · Status")
bl("Prior art: thin-shell DEC bound 24/25 (Andréasson 2006); DEC redshift bounds for anisotropic stars (Ivanov 2002); Thorne 1974 efficiency. "
   "All checked from search snippets only; full texts are blocked (HTTP 000).",
   "Open: OQ-83 and OQ-87 (prove CL-124 or CL-127), OQ-86 (meaning of W and formation cost), OQ-88 (envelope transit).",
   "The parallel programme (industrial network, concealment, stability, cosmology) was not advanced in CP17 beyond the access rules; it is carried "
   "forward. Addendum D still not received. <b>No submission without explicit authorisation.</b>")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 17"
SUBT = "Verification of DNUM Principal Research Checkpoint 02 (generalized resource bounds and causal access costs) · December 6, 2026 · CLAUDE-DNUM computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP17")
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
         "> Generated by `REPORTS/build_cp17_pdf.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_17.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP17.md"))
    print("wrote", out)
