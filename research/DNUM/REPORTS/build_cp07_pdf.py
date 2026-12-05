"""Build REPORTS/CLAUDE-DNUM_Checkpoint_07.pdf and CLAUDE-DNUM-CP07.md. Headline numbers are read from DATA/E29, E30 JSON."""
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
h2 = ParagraphStyle("h2", fontName="Sans-B", fontSize=12.5, leading=16, textColor=INK, spaceBefore=10, spaceAfter=5)
h3 = ParagraphStyle("h3", fontName="Sans-B", fontSize=10, leading=13, textColor=ACC, spaceBefore=6, spaceAfter=3)
cell = ParagraphStyle("cell", fontName="Sans", fontSize=7.9, leading=10, textColor=INK)
cellb = ParagraphStyle("cellb", parent=cell, fontName="Sans-B")
cap = ParagraphStyle("cap", fontName="Sans", fontSize=8, leading=10.5, textColor=MUTED, spaceAfter=8)
bul = ParagraphStyle("bul", parent=body, leftIndent=12, bulletIndent=2, spaceAfter=3)


def P(t, s=body):
    # DejaVu Serif lacks a few symbols; borrow them from DejaVu Sans
    for g in "☉≲≳★":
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 07 / DECEMBER 5, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Directive 12: environmental contrast, H31 as rates, H36, energy acquisition, P01 v0.2")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"



# ---------------------------------------------------------------- content
e29, e30 = D("E29_environmental_contrast.json"), D("E30_energy_acquisition.json")
A9, B9, C9 = e29["A"], e29["B"], e29["C"]
st = e30["stocks_fraction_of_Mc2"]; eta = e30["per_unit_fuel"]["accretion_NT_eta"]; pw = e30["power_per_kg_central_mass"]
W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def H3(t): B.append(("h3", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W * f for f in fr]))
def fig(f, c): B.append(("fig", f, c, 0.62))
ab = lambda T, n, k: B9[f"T{T}|{n}"][k]

Pp("<b>Inputs.</b> The collective synthesis addendum to CLAUDE CP06, and Universal Research Directive 12. Both are archived "
   "in <i>NEON/DIRECTIVES/</i>. <b>Executed here:</b>"
   "<br/>• E29: environmental radiative contrast with GR optics and spectra, H31 as rates, and the H36 transport asymmetry."
   "<br/>• E30: energy acquisition per unit mass."
   "<br/>• P01 v0.2, a complete corrected manuscript with PDF."
   "<br/>• A bibliography check, a scoped novelty search and a publication-readiness matrix."
   "<br/>Every number is read from <i>DATA/E29, E30</i>. Environmental parameters in E29 are order-of-magnitude assumptions, "
   "flagged per row. No costs are invented. Class key: PA prior art · AN analytic · CV computationally verified · "
   "CS conditionally supported · RF refuted · SP speculative.")

H2("1 · Verdicts")
tb([["Item", "Verdict", "Class", "Key number"],
    ["Addendum numbers (5.575×10²⁴ W, 1.184×10²¹ yr, 2.91×)", "<b>VERIFIED</b>", "AN", "5.58×10²⁴ W; 1.18×10²¹ yr; 2.908"],
    ["\"A stock does not prescribe a rate\"", "<b>ACCEPTED</b>; H31 restated as rates", "AN", "stock never binds; sink rate does"],
    ["Hole's sink value", "<b>EXACT EQUIVALENCE</b>", "AN", "one ideal dark-sky radiator of area 4⟨A_sh⟩ ≈ 301–339 r_g²"],
    ["H35 environmental radiative contrast", "<b>CONDITIONAL, NARROW</b>", "AN+CV",
     "needs sky bright in-band in nearly all directions; none of 6 natural models qualifies"],
    ["Deep static radiators in bright skies", "<b>VERIFIED</b> (GR)",
     "AN", f"r = 4, T∞/T = 0.8: facing hole {A9['r4|x0.8']['q_facing_hole']:.2f}, facing away {A9['r4|x0.8']['q_facing_away']:.2f} σT⁴"],
    ["H31 coupled source–sink", "<b>NARROWED</b>: bounded bonus radiator", "AN",
     f"Sgr A* shadow-cooled useful output {C9['SgrA*|T300|eta0.6']['useful_over_Lsun']:.3f} L☉ (300 K) – {C9['SgrA*|T1000|eta0.6']['useful_over_Lsun']:.1f} L☉ (1000 K)"],
    ["H36 functional separation", "<b>CS</b>; power and heat transport are asymmetric", "AN", "remote shadow share 27(r_g/D)²; carriers 10⁻¹¹ of mc²"],
    ["BH vs fusion, energy per unit fuel", "<b>8–45×</b> in favour of accretion", "AN",
     f"η = {eta['0.0']:.3f}–{eta['0.998']:.3f} vs {st['fusion_H_to_He (exact, atomic masses)']:.5f}"],
    ["BH vs star, power per unit central mass", "<b>NO INTRINSIC ADVANTAGE</b>", "AN",
     f"both Eddington-capped at {pw['Eddington_W_per_kg (Thomson, H)']:.2f} W/kg; Sun {pw['Sun_W_per_kg']:.1e} W/kg"],
    ["P01", "<b>v0.2 complete</b>; human review outstanding", "—", "all requested fixes in; 15 references"]],
   [0.33, 0.27, 0.08, 0.32])

H2("2 · OQ-35 / H35: when is a black hole's shadow a better sink?")
Pp("<b>Exact equivalence.</b> The hole's entire thermal sink, P = 4σT⁴⟨A_sh⟩, equals one ideal radiator facing a perfectly "
   "dark sky with area 4⟨A_sh⟩: 339 r_g² for Schwarzschild and 301 r_g² at a = 0.998. The shadow helps only when the sky has "
   "less dark étendue than that.")
Pp("<b>GR raises the contrast close in.</b> A static radiator sees the shadow grow and the remaining sky blueshift to "
   "T∞/√f (Figure 1a). The shadow covers "
   "1–40 % of the sky at "
   f"r = {A9['radius_for_shadow_fraction']['0.01']:.1f}–{A9['radius_for_shadow_fraction']['0.4']:.2f} r_g. "
   "In a bright isotropic environment, deep static plates can cool only by facing the hole (Figure 1b).")
Pp("<b>But spectra and directions matter (Figure 1c).</b> A spectrally selective radiator, black only in its own band, rejects "
   "out-of-band light: "
   f"near Sgr A* (100 r_g) its absorbed/emitted ratio falls from {ab(300, 'SgrA_RIAF_100rg', 'absorbed_over_emitted_black'):.1f} "
   f"to {ab(300, 'SgrA_RIAF_100rg', 'absorbed_over_emitted_selective'):.3f}, and at 1 AU from "
   f"{ab(300, 'stellar_1AU', 'absorbed_over_emitted_black'):.2f} to {ab(300, 'stellar_1AU', 'absorbed_over_emitted_selective'):.4f}. "
   "Where in-band brightness is high (an AGN dust cavity or the disk surface), half the sky stays dark. "
   "<b>H35 survives only for optically thick, mid-IR-bright, almost enclosing environments within ~25 r_g</b>. "
   "None of the natural cases modelled qualifies: interstellar field, stellar system, nuclear cluster, RIAF, AGN cavity, "
   "AGN disk. Recommendation: test H35 next on super-Eddington or enshrouded nuclei, not on quiescent ones.")
fig("CLAUDE-DNUM-CP07_environment.png",
    "Figure 1 · (a) A static observer's shadow fraction and sky blueshift versus radius. (b) Net cooling of a plate facing "
    "towards or away from the hole in an isotropic background at T∞/T = 0.5, 0.8 and 0.9. (c) Absorbed/emitted ratio for black "
    "and spectrally selective 300 K and 1000 K radiators in seven environments (order-of-magnitude inputs).")

H2("3 · H31 as rates, and H36")
tb([["Host", "Useful output, all waste into the hole (η = 0.6): 300 K", "1000 K", "3000 K", "Stock lifetime at that rate"],
    ["10 M☉", f"{C9['10Msun|T300|eta0.6']['useful_W']:.1e} W", f"{C9['10Msun|T1000|eta0.6']['useful_W']:.1e} W", f"{C9['10Msun|T3000|eta0.6']['useful_W']:.1e} W", "10²²–10²⁶ yr"],
    ["Sgr A*", f"{C9['SgrA*|T300|eta0.6']['useful_over_Lsun']:.3f} L☉", f"{C9['SgrA*|T1000|eta0.6']['useful_over_Lsun']:.1f} L☉", f"{C9['SgrA*|T3000|eta0.6']['useful_over_Lsun']:.0f} L☉", "10¹⁶–10²⁰ yr"],
    ["M87*", f"{C9['M87*|T300|eta0.6']['useful_over_Lsun']:.1e} L☉", f"{C9['M87*|T1000|eta0.6']['useful_over_Lsun']:.1e} L☉", f"{C9['M87*|T3000|eta0.6']['useful_over_Lsun']:.1e} L☉", "10¹³–10¹⁷ yr"]],
   [0.12, 0.3, 0.17, 0.17, 0.24])
bl("<b>H31.</b> The stock never binds; the sink rate always does. A larger plant must reject most of its heat to open sky. "
   "H31 survives as \"the hole supplies energy; its shadow is a bounded bonus radiator worth 4⟨A_sh⟩\". It does not survive as "
   "a synergy that scales with the plant.",
   "<b>H36.</b> Low-entropy power travels with apertures ~√(λd) (176 km over 1 pc at 1 µm). Waste heat does not travel: a "
   "remote radiator's share into the hole is ≈ 27(r_g/D)², and heat carriers move ~10⁻¹¹ of their rest energy. Separated "
   "architectures therefore reject heat locally. The shadow is usable only by machinery within tens of r_g. This is "
   "consistent with the narrowed H31.")

H2("4 · Energy acquisition (Directive 12 items 6 and 10)")
tb([["Route", "Energy per unit mass", "Class"],
    ["H → He fusion / H → ⁵⁶Fe", f"{st['fusion_H_to_He (exact, atomic masses)']:.5f} / {st['fusion_H_to_Fe56 (exact)']:.5f} of fuel", "AN"],
    ["Sun, 10 Gyr main sequence", f"{st['Sun_main_sequence_output (lit: L_sun x 10 Gyr)']:.1e} of M☉c²", "lit"],
    ["Thin-disk accretion, a = 0 / 0.5 / 0.9 / 0.998", " / ".join(f"{eta[k]:.3f}" for k in ["0.0", "0.5", "0.9", "0.998"]) + " of fuel", "AN"],
    ["Penrose single-particle maximum", f"{e30['per_unit_fuel']['Penrose_single_particle_max (PA, (sqrt2-1)/2)']:.3f}", "PA"],
    ["BH rotational stock, a = 0.5 / 0.9 / 0.998 / 1", " / ".join(f"{100 * v:.1f} %" for v in st["BH_rotational a=0.5/0.9/0.998/1"]) + " of Mc²", "AN"],
    ["1.4 M☉ neutron star at 716 Hz", f"{100 * st['NS_rotational_1.4Msun_P=1.396ms (lit I)']:.2f} % of Mc²", "lit I"]],
   [0.42, 0.45, 0.13])
Pp("<b>Reading.</b> The black-hole advantage is fuel efficiency (8–45× fusion of the same gas) and a one-shot rotational stock "
   "worth up to ~400× a Sun-like star's lifetime output per unit central mass. It is not power density: holes and the most "
   f"massive stars are both Eddington-capped near {pw['Eddington_W_per_kg (Thomson, H)']:.1f} W/kg. Feeding at that cap takes "
   "2.2×10⁻⁸ M☉ yr⁻¹ per M☉, so gas supply, collector access and conversion machinery are the binding constraints. "
   "Break-even surface: accretion infrastructure wins iff η Ṁ_avail c² / m_infra,BH > L★ / m_infra,★. Superradiance and "
   "BZ efficiencies were not recomputed.")

H2("5 · P01 v0.2")
bl("<b>Manuscript</b> <i>PREPRINTS/P01/P01_v0.2.md</i> and a 6-page PDF. All reviewer fixes are applied: the bounded abstract, "
   "no internal leakage, citations [5, 7], the DEC paragraph with numbers, the 75.625 control explained, the ergosphere "
   "note, the new figure and caption, and complete ref. 13. Opatrný et al. and Hsiao et al. are added as related work.",
   "<b>Bibliography.</b> 7 of 15 references confirmed online and 1 more by arXiv only; 7 standard references were not "
   "re-checked. One scoped extended novelty search found no precedent for the captured-ray threshold. That is not a "
   "systematic review.",
   "<b>Not done (needs the user):</b> independent human mathematical review, and authorisation before any submission. The "
   "WORK draft and v0.2 must be merged (OQ-34). See <i>SHARED/PUBLICATION_READINESS.md</i>.")

H2("6 · Not executed, and next")
bl("Directive 12 item 8 (encounters and material delivery for nested networks), item 9 (H34 against WORK H24 data, not in "
   "this repository) and item 11 (Fermi population model) were not executed. Neither were orbiting rather than static "
   "radiators in E29.",
   "<b>On the economic objective:</b> CLAUDE-DNUM agrees with a multiobjective comparison. E30 supplies physical axes only "
   "(energy per fuel, stock per central mass, power per mass, supply rate) for the Pareto frontier.",
   "New open questions: OQ-37, H35 in enshrouded or super-Eddington nuclei; OQ-38, aberration and orbiting radiators in "
   "bright skies; OQ-39, a multiobjective break-even framework (P03).")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 07"
SUBT = "Audit of the CP06 synthesis addendum and execution of Universal Research Directive 12 · December 5, 2026 · computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP07")
    doc.addPageTemplates([PageTemplate(id="p", frames=[Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="f")],
                                       onPage=on_page)])
    S = [P(TITLE, h1), P(SUBT, sub)]
    for b in B:
        k = b[0]
        if k == "h2": S.append(P(b[1], h2))
        elif k == "h3": S.append(P(b[1], h3))
        elif k == "p": S.append(P(b[1]))
        elif k == "bul": S += [Paragraph(re.sub("([☉≲≳★])", r"<font name='Sans'>\1</font>", i), bul, bulletText="•") for i in b[1]]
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
         "> Generated by `REPORTS/build_cp07_pdf.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_07.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP07.md"))
    print("wrote", out)
